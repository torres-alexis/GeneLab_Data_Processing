#!/usr/bin/env python
"""Select technical replicates by distinct peptide sequences."""

from __future__ import annotations

import argparse
import csv
import math
import re
import shutil
import sys
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from filter_tech_reps import (  # noqa: E402
    _guard_lfq_tech_rep_needs_fraction,
    _lfq_group_key,
    _row_collapse_tech_reps,
    _tmt_group_key,
)
from tech_rep_utils import data_file_name, parse_has_tech_reps, staged_lfq_run_names  # noqa: E402
from decoy_contam import row_is_junk  # noqa: E402


LOG_FIELDS = [
    "group_key", "action", "Sample Name", "data_file", "peptide_count", "reason",
    "row_number", "kept_row_number", "quant_sample", "selection_metric",
    "evidence_type", "evidence_files",
]
SPECTRUM_RE = re.compile(r"^(.+)\.\d+\.\d+\.\d+$")
IDENTIFIED_PEPTIDES = "distinct_identified_peptide_sequences"
DETECTED_PEPTIDES = "distinct_intensity_detected_peptide_sequences"


@contextmanager
def _table(path: Path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        header = handle.readline()
        if not header.strip():
            raise ValueError(f"empty table: {path}")
        dialect = csv.Sniffer().sniff(header, delimiters=",\t")
        handle.seek(0)
        yield csv.DictReader(handle, dialect=dialect, strict=True)


def _check_width(row, path, line):
    if None in row or any(value is None for value in row.values()):
        raise ValueError(f"{path}:{line}: malformed table row (wrong number of fields)")


def _positive(value, column: str, line: int) -> bool:
    if value is not None and value.strip().lower() in ("", "na", "nan"):
        return False
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"invalid measurement in {column!r} at line {line}: {value!r}")
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"invalid measurement in {column!r} at line {line}: {value!r}")
    return number > 0


def _combined_peptide_counts(reader, quant_path, allow_intensity):
    fields = reader.fieldnames or []
    if "Peptide Sequence" not in fields:
        raise ValueError("--quant requires combined_peptide.tsv with Peptide Sequence; "
                         "protein tables do not measure peptide counts")
    if len(fields) != len(set(fields)):
        raise ValueError("duplicate combined-peptide column names are ambiguous")
    cols = [c for c in fields if c.endswith(" Spectral Count")
            and not c.endswith((" Unique Spectral Count", " Total Spectral Count"))
            and c not in ("Combined Spectral Count", "Total Spectral Count", "Unique Spectral Count")]
    suffix = " Spectral Count"
    if not cols and allow_intensity:
        cols = [c for c in fields if c.endswith(" Intensity")
                and not c.endswith(" MaxLFQ Intensity")
                and c not in ("Combined Intensity", "MaxLFQ Intensity", "Total Intensity")]
        suffix = " Intensity"
    if not cols:
        raise ValueError("no per-sample Spectral Count columns; use filtered --psm files. "
                         "Intensity-only ranking requires --allow-intensity-fallback "
                         "and can include MBR detections")
    protein_fields = [c for c in ("Protein", "Protein ID", "Entry Name") if c in fields]
    peptides = {c: set() for c in cols}
    for row in reader:
        line = reader.line_num
        _check_width(row, quant_path, line)
        if protein_fields and row_is_junk(row, columns=protein_fields):
            continue
        sequence = (row.get("Peptide Sequence") or "").strip()
        if not sequence:
            raise ValueError(f"missing Peptide Sequence at line {line}")
        for col in cols:
            if _positive(row.get(col), col, line):
                peptides[col].add(sequence)
    metric = IDENTIFIED_PEPTIDES if suffix == " Spectral Count" else DETECTED_PEPTIDES
    return {col[:-len(suffix)]: len(sequences) for col, sequences in peptides.items()}, metric


def per_sample_peptide_counts(quant_path: Path, allow_intensity=False) -> dict[str, int]:
    with _table(quant_path) as reader:
        counts, _ = _combined_peptide_counts(reader, quant_path, allow_intensity)
    return counts


def per_run_psm_counts(paths: list[Path]) -> dict[str, int]:
    peptides = defaultdict(set)
    sources = {}
    required = ("Spectrum", "Peptide", "Is Decoy", "Is Contaminant")
    for path in paths:
        with _table(path) as reader:
            fields = reader.fieldnames or []
            if any(fields.count(col) != 1 for col in required):
                raise ValueError(f"{path}: expected one of each filtered PSM column: {', '.join(required)}")
            for row in reader:
                line = reader.line_num
                _check_width(row, path, line)
                match = SPECTRUM_RE.fullmatch((row.get("Spectrum") or "").strip())
                sequence = (row.get("Peptide") or "").strip()
                if not match or not sequence:
                    raise ValueError(f"{path}:{line}: missing peptide or invalid Spectrum identifier")
                source = match.group(1)
                run = source.replace("\\", "/").rsplit("/", 1)[-1]
                if not run:
                    raise ValueError(f"{path}:{line}: missing run name in Spectrum identifier")
                if sources.setdefault(run, source) != source:
                    raise ValueError(f"{path}:{line}: multiple Spectrum sources use run name {run!r}")
                flags = [parse_has_tech_reps(row.get(col)) for col in required[2:]]
                if any(flag is None for flag in flags):
                    raise ValueError(f"{path}:{line}: invalid Is Decoy / Is Contaminant flag")
                sequences = peptides[run]
                if not any(flags):
                    sequences.add(sequence)
    return {run: len(sequences) for run, sequences in peptides.items()}


def _row_aliases(row: dict) -> list[str]:
    aliases = [(row.get(key) or "").strip() for key in ("Sample Name", "run")]
    name = data_file_name(row)
    aliases.append(re.sub(r"\.(?:mzml|raw)$", "", name, flags=re.IGNORECASE))
    return list(dict.fromkeys(alias for alias in aliases if alias))


def _staged_run_names(rows, mode):
    if mode == "tmt":
        return [(row.get("run") or "").strip() for row in rows]
    return staged_lfq_run_names(rows)


def select_rows(rows, cols, counts, mode, metric, *, psm=False, check=False):
    if mode not in ("lfq", "tmt"):
        raise ValueError(f"unsupported mode: {mode}")
    row_names = ([[name] if name else [] for name in _staged_run_names(rows, mode)]
                 if psm else [_row_aliases(row) for row in rows])
    aliases = defaultdict(set)
    for i, row in enumerate(rows):
        value = (row.get("Has Tech Reps") or "").strip()
        if value and parse_has_tech_reps(value) is None:
            raise ValueError(f"row {i + 1}: invalid Has Tech Reps value {value!r}")
        for alias in row_names[i]:
            aliases[alias].add(i)
    if mode == "lfq":
        _guard_lfq_tech_rep_needs_fraction(rows, cols)
    groups = defaultdict(list)
    unflagged = defaultdict(list)
    for i, row in enumerate(rows):
        marked = _row_collapse_tech_reps(row, cols)
        if mode == "tmt":
            if marked and any(not (row.get(c) or "").strip() for c in ("plex", "TechRepMixture", "fraction")):
                raise ValueError(f"row {i + 1}: TMT technical runs require plex, TechRepMixture and fraction")
            key = _tmt_group_key(row)
        elif marked or (row.get("Source Name") or "").strip():
            key = _lfq_group_key(row, cols)
        else:
            key = None
        if not marked:
            if check and key is not None:
                unflagged[key].append(i)
            key = ("unflagged", i + 1)
        groups[key].append(i)

    if check:
        for key, indices in unflagged.items():
            if key in groups:
                row_numbers = ", ".join(str(i + 1) for i in sorted(groups[key] + indices))
                print(f"Inconsistent Has Tech Reps flags in rows {row_numbers}. Only TRUE rows are ranked.")
        if any(len(members) > 1 for members in groups.values()):
            return None

    kept, audit = set(), {}
    for key, members in groups.items():
        scores, matched = {}, {}
        reason = "not_technical_replicate" if key[0] == "unflagged" else "only_row"
        winner = members[0]
        if len(members) > 1:
            for i in members:
                matches = [a for a in row_names[i] if a in counts and aliases[a] == {i}]
                if len(matches) != 1:
                    raise ValueError(
                        f"row {i + 1}: expected one unambiguous run-level quant match, found {matches}. "
                        "Missing or shared experiment/bioreplicate counts cannot rank runs; "
                        "supply filtered --psm files for all candidate runs.")
                matched[i] = matches[0]
                scores[i] = counts[matches[0]]
            winner = max(members, key=scores.__getitem__)
            best = scores[winner]
            ties = sum(score == best for score in scores.values())
            reason = "all_zero_keep_first" if best == 0 else "tie_keep_first" if ties > 1 else "most_peptides"
        kept.add(winner)
        for i in members:
            row = rows[i]
            audit[i] = {
                "group_key": "|".join(str(x) for x in key),
                "action": "kept" if i == winner else "dropped",
                "Sample Name": (row.get("Sample Name") or row.get("run") or "").strip(),
                "data_file": (row.get("data_file") or "").strip(),
                "peptide_count": scores.get(i, ""),
                "reason": reason,
                "row_number": i + 1,
                "kept_row_number": winner + 1,
                "quant_sample": matched.get(i, ""),
                "selection_metric": metric if scores else "not_ranked",
            }
    return [row for i, row in enumerate(rows) if i in kept], [audit[i] for i in range(len(rows))]


def _validate_output_paths(output_paths, inputs):
    paths = [path.resolve() for path in (*output_paths, *inputs)]
    for i, output in enumerate(paths[:len(output_paths)]):
        if output.exists() and not output.is_file():
            raise ValueError(f"not a regular output file: {output}")
        for other in paths[i + 1:]:
            if output == other or (output.exists() and other.exists() and output.samefile(other)):
                raise ValueError("output and log must be distinct from each other and all inputs")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("lfq", "tmt"), required=True)
    ap.add_argument("--input", required=True, help="Original CSV runsheet / data sheet (all technical runs)")
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--check", type=Path, metavar="DIR",
                        help="Copy the input to DIR if ranking is needed, otherwise write the selected sheet and log")
    source.add_argument("--quant", help="combined_peptide.tsv with individually resolvable run columns")
    source.add_argument("--psm", nargs="+", help="Filtered FragPipe psm.tsv files from all candidate runs")
    source.add_argument("--psm-dir", type=Path, help="FragPipe output directory containing filtered psm.tsv files")
    ap.add_argument("--allow-intensity-fallback", action="store_true",
                    help="Allow --quant intensity-only detections, which may include MBR; not identified-only ranking")
    ap.add_argument("--output", required=True, help="Selected CSV sheet")
    ap.add_argument("--log", default="tech_reps_selected.tsv", help="Selection audit TSV")
    args = ap.parse_args()
    try:
        if args.psm_dir is not None:
            psm_paths = sorted(path for path in args.psm_dir.rglob("psm.tsv") if path.is_file())
            if not psm_paths:
                raise ValueError(f"no filtered psm.tsv files found in {args.psm_dir}")
        else:
            psm_paths = [Path(p) for p in args.psm or []]
        inputs = [Path(args.input), *psm_paths]
        if args.quant:
            inputs.append(Path(args.quant))
        outputs = [Path(args.output), Path(args.log)]
        candidates = args.check / Path(args.input).name if args.check else None
        _validate_output_paths(outputs + [candidates] if candidates else outputs, inputs)
        if args.allow_intensity_fallback and not args.quant:
            raise ValueError("--allow-intensity-fallback applies only to --quant")
        if args.check:
            counts, metric = {}, "not_ranked"
        elif psm_paths:
            counts = per_run_psm_counts(psm_paths)
            metric = IDENTIFIED_PEPTIDES
        else:
            with _table(inputs[1]) as reader:
                counts, metric = _combined_peptide_counts(reader, inputs[1], args.allow_intensity_fallback)
        with open(args.input, newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, strict=True)
            cols = reader.fieldnames or []
            if not cols or any(not col.strip() for col in cols) or len(cols) != len(set(cols)):
                raise ValueError("input sheet must have nonempty, unique CSV column names")
            required_id = "run" if args.mode == "tmt" else "Sample Name"
            if required_id not in cols or "data_file" not in cols:
                raise ValueError(f"input sheet requires {required_id!r} and 'data_file' columns")
            rows = list(reader)
        if not rows:
            raise ValueError("input sheet has no data rows")
        if any(None in row or any(value is None for value in row.values()) for row in rows):
            raise ValueError("input sheet has a malformed row (wrong number of CSV fields)")
        selection = select_rows(rows, cols, counts, args.mode, metric, psm=bool(psm_paths), check=bool(args.check))
        if selection is None:
            candidates.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(args.input, candidates)
            return
        out_rows, log_rows = selection
        if not args.check:
            evidence_files = ";".join(str(p.resolve()) for p in inputs[1:])
            for entry in log_rows:
                entry["evidence_type"] = "filtered_psm" if psm_paths else "combined_peptide"
                entry["evidence_files"] = evidence_files
        for path in outputs:
            path.parent.mkdir(parents=True, exist_ok=True)
        with open(args.output, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=cols, lineterminator="\n")
            writer.writeheader()
            writer.writerows(out_rows)
        with open(args.log, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=LOG_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(log_rows)
    except (OSError, ValueError, csv.Error) as exc:
        ap.exit(2, f"Error: {exc}\n")
    print(f"select_tech_reps_by_peptides: {len(rows)} -> {len(out_rows)} ({args.mode})", file=sys.stderr)


if __name__ == "__main__":
    main()
