#!/usr/bin/env python

"""
Convert runsheet (LFQ) or data_sheet + sample_sheet (TMT) to downstream metadata tables:
FragPipe manifest, FragPipeAnalystR experiment_annotation, and (TMT) MSstatsTMT annotation.

  --runsheet: LFQ input (one row per mzML). TMT: pass --data_sheet first, then --sample_sheet. Mode: data_sheet→TMT, runsheet→LFQ.
  --sample_sheet: TMT only; required for experiment_annotation (paired with --data_sheet).

Outputs (cwd): manifest[.suffix].tsv, experiment_annotation[.suffix].tsv, and (TMT) MSstatsTMT_annotation[.suffix].csv.
Manifest data_type column: from runsheet/data_sheet `data_type` per row.
LFQ: Experiment from Factor Value columns or "1". Bioreplicate from explicit column, else sequential within each condition (once per Sample Name / run). When the runsheet has Has Tech Reps, assign from Source Name within each condition instead of row order. Has Tech Reps and Source Name: tech-rep collapse in filter_tech_reps.py.
  LFQ fractions: per Sample Name / run that appears on >1 data_file row, that row's manifest/experiment_annotation file name uses the data_file basename (matches staging); other rows stay SampleName.mzML. Bioreplicate stays one ID per Sample Name. Colliding final file names error.
  TMT: Experiment=plex; manifest Bioreplicate=TechRepMixture from data sheet (required). fraction and TechRepMixture must be set on every data sheet row. plex column must match FragPipe folder (plex_Bioreplicate).
  MSstatsTMT annotation only: sample-sheet condition Pool is written as Norm (bridge channel); experiment_annotation keeps Pool for FragPipe/FPAR.
  MSstatsTMT annotation with --fragpipe_workflow TMT10/TMT16: emit every plex channel per run; sample-sheet channels keep condition/biorep, others Condition=Empty (partial plex on TMT10/TMT16).
  If one logical plex spans multiple folders (TechRepMixture / fraction batches), sample/sample_name become <folder>_<Sample Name> (batch prefix). Single folder per plex → no prefix.
"""

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path
from tech_rep_utils import staged_lfq_run_names

DATA_TYPE_CHOICES = ("DDA", "DIA")

# MSstatsTMT / Philosopher msstats.csv channel tags per FragPipe TMT preset
TMT_PLEX_CHANNELS = {
    "TMT10": [
        "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N",
    ],
    # TMTpro-16 ends at 134N; 134C/135N are TMTpro-18 only
    "TMT16": [
        "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N",
        "131C", "132N", "132C", "133N", "133C", "134N",
    ],
}


def _tmt_channel_order(fragpipe_workflow: str) -> list[str] | None:
    """Full plex channel list for MSstatsTMT annotation (unused tags -> Empty)."""
    wf = (fragpipe_workflow or "").strip().upper()
    if wf.startswith("TMT16"):
        return TMT_PLEX_CHANNELS["TMT16"]
    if wf.startswith("TMT10"):
        return TMT_PLEX_CHANNELS["TMT10"]
    return None


def _row_data_type(row: dict) -> str:
    val = (row.get("data_type") or "").strip()
    if not val:
        return "DDA"
    if val not in DATA_TYPE_CHOICES:
        sys.exit(
            f"Error: invalid data_type '{val}' (expected one of {', '.join(DATA_TYPE_CHOICES)})"
        )
    return val


def _make_names_safe(s: str) -> str:
    """R-safe symbol: [^a-zA-Z0-9._] -> ., leading digit -> X prefix."""
    if not s:
        return ""
    out = re.sub(r"[^a-zA-Z0-9._]", ".", s.strip())
    out = re.sub(r"\.+", ".", out).strip(".")
    if not out:
        return ""
    if out[0].isdigit():
        out = "X" + out
    return out


def _condition_name_from_factors(row: dict, factor_columns: list) -> str:
    """Join Factor Values with ' & '."""
    values = [row.get(c, "").strip() for c in factor_columns if row.get(c, "").strip()]
    return " & ".join(values) if values else ""


def _sanitize_for_fragpipe(s: str) -> str:
    """FragPipe Experiment: [^A-Za-z0-9_] -> _."""
    if not s:
        return ""
    return re.sub(r"[^A-Za-z0-9_]", "_", s.strip())


def _condition_from_factors(row: dict, factor_columns: list) -> str:
    """FragPipe sanitize + R-safe."""
    raw = _condition_name_from_factors(row, factor_columns)
    if not raw:
        return ""
    return _make_names_safe(_sanitize_for_fragpipe(raw))


def _msstats_condition(condition: str) -> str:
    """MSstatsTMT bridge/pool channels must use Condition Norm (not in experiment_annotation)."""
    if condition.strip().lower() == "pool":
        return "Norm"
    return condition


def _require_tmt_cell(row: dict, column: str) -> str:
    """Require a non-empty TMT data sheet column value."""
    run = (row.get("run") or "").strip()
    val = (row.get(column) or "").strip()
    if not val:
        sys.exit(f"Error: data_sheet row missing {column} for run {run or row}")
    return val


def _truthy_flag(val) -> bool:
    if val is True:
        return True
    if val is False or val is None:
        return False
    return str(val).strip().lower() in {"1", "true", "yes", "y"}


def _row_has_data(row: dict) -> bool:
    return bool(
        (row.get("data_file") or "").strip()
        or (row.get("Sample Name") or "").strip()
        or (row.get("run") or "").strip()
    )


def _check_require_bioreplicate(rows, fieldnames, enabled: bool, label: str) -> None:
    if not enabled:
        return
    names = fieldnames or []
    missing = []
    for i, row in enumerate(rows, 1):
        if not _row_has_data(row):
            continue
        bio = (row.get("Bioreplicate") or "").strip() if "Bioreplicate" in names else ""
        if not bio:
            missing.append((row.get("Sample Name") or row.get("run") or f"row {i}").strip())
    if missing:
        shown = ", ".join(missing[:8])
        more = f" (+{len(missing) - 8} more)" if len(missing) > 8 else ""
        sys.exit(
            f"Error: {label} rows missing Bioreplicate: {shown}{more}. "
            "Pass --require_bioreplicate false for sequential-fill smoke sheets."
        )


def _check_biorep_source_overlap(rows, factor_columns, fieldnames, label: str) -> None:
    """Same explicit Bioreplicate + condition on different Source Names is an error."""
    if "Bioreplicate" not in (fieldnames or []):
        return
    seen: dict[tuple[str, str], set[str]] = {}
    for row in rows:
        bio = (row.get("Bioreplicate") or "").strip()
        source = (row.get("Source Name") or "").strip()
        if not bio or not source:
            continue
        cond = _condition_from_factors(row, factor_columns) or "__default__"
        seen.setdefault((cond, bio), set()).add(source)
    clashes = {k: v for k, v in seen.items() if len(v) > 1}
    if not clashes:
        return
    parts = []
    for (cond, bio), sources in list(clashes.items())[:5]:
        parts.append(f"Bioreplicate={bio} in {cond}: {sorted(sources)}")
    sys.exit(
        f"Error: {label} reuses Bioreplicate across different Source Names "
        f"(false biological independence): {'; '.join(parts)}"
    )


def _assign_tmt_sample_bioreplicates(
    sample_rows: list, factor_columns: list, fieldnames: list
) -> dict:
    """Map Sample Name -> numeric BioReplicate (MSstatsTMT/FPAR replicate).

    Explicit Bioreplicate column wins. Else assign 1, 2, 3... within each
    condition for each unique Source Name (or Sample Name fallback). Same
    Source Name + condition -> same ID across plexes (e.g. TMT1/TMT2).
    """
    has_bio_col = "Bioreplicate" in (fieldnames or [])
    sample_to_biorep = {}
    per_cond_next = {}
    subject_key_to_bio = {}

    for row in sample_rows:
        sample_name = (row.get("Sample Name") or "").strip()
        if not sample_name:
            continue
        if has_bio_col and (row.get("Bioreplicate") or "").strip():
            sample_to_biorep[sample_name] = str(row.get("Bioreplicate").strip())
            continue

        condition = _condition_from_factors(row, factor_columns) or "__default__"
        source = (row.get("Source Name") or "").strip()
        subject_key = source or sample_name
        pair = (condition, subject_key)
        if pair not in subject_key_to_bio:
            per_cond_next[condition] = per_cond_next.get(condition, 0) + 1
            subject_key_to_bio[pair] = str(per_cond_next[condition])
        sample_to_biorep[sample_name] = subject_key_to_bio[pair]

    if not sample_to_biorep:
        sys.exit("Error: sample_sheet has no Sample Name rows for BioReplicate assignment")
    return sample_to_biorep


def _assign_lfq_bioreplicates(rows, factor_columns, fieldnames) -> dict:
    """Map sample id (run or Sample Name) → numeric Bioreplicate (once per id)."""
    has_bio_col = "Bioreplicate" in (fieldnames or [])
    has_tr_col = "Has Tech Reps" in (fieldnames or [])
    sample_to_biorep = {}
    cond_to_biorep = {}
    subject_key_to_bio = {}

    for row in rows:
        sample_id = _get_sample_id(row)
        if not sample_id or sample_id in sample_to_biorep:
            continue
        if has_bio_col and (row.get("Bioreplicate") or "").strip():
            sample_to_biorep[sample_id] = str(row.get("Bioreplicate").strip())
            continue

        condition = _condition_from_factors(row, factor_columns) or ""
        cond_key = condition or "__default__"

        if has_tr_col:
            source = (row.get("Source Name") or "").strip()
            if source:
                pair = (cond_key, source)
                if pair not in subject_key_to_bio:
                    cond_to_biorep[cond_key] = cond_to_biorep.get(cond_key, 0) + 1
                    subject_key_to_bio[pair] = str(cond_to_biorep[cond_key])
                sample_to_biorep[sample_id] = subject_key_to_bio[pair]
                continue

        cond_to_biorep[cond_key] = cond_to_biorep.get(cond_key, 0) + 1
        sample_to_biorep[sample_id] = str(cond_to_biorep[cond_key])

    return sample_to_biorep


def _get_sample_id(row):
    r = (row.get("run") or "").strip()
    if r:
        return r
    return (row.get("Sample Name") or "").strip()


def _data_file_basename(row) -> str:
    return Path((row.get("data_file") or "").strip()).name


def _lfq_rows_with_data(rows) -> list:
    return [r for r in rows if (r.get("data_file") or "").strip() and _get_sample_id(r)]


def _lfq_repeated_sample_ids(rows) -> set:
    """Sample ids (run or Sample Name) that appear on more than one data_file row."""
    counts = Counter(_get_sample_id(r) for r in _lfq_rows_with_data(rows))
    return {sid for sid, n in counts.items() if n > 1}


def _lfq_stage_key(row):
    return tuple((row.get(col) or "").strip() for col in ("Sample Name", "data_file"))


def _lfq_manifest_filename(row, repeated_ids: set, staged_names=None) -> str:
    """Basename for fraction rows (repeated sample id); else SampleName.mzML."""
    if staged_names is not None:
        key = _lfq_stage_key(row)
        if key not in staged_names:
            sys.exit(f"Error: LFQ row {key!r} was not present in the staging runsheet")
        return staged_names[key]
    sid = _get_sample_id(row)
    if sid in repeated_ids:
        base = _data_file_basename(row)
        if not base:
            sys.exit(f"Error: missing data_file basename for Sample Name={sid!r}")
        return base
    return f"{sid}.mzML"


def _validate_lfq_manifest_filenames(rows, repeated_ids: set, staged_names=None) -> None:
    """Require unique final manifest file names (basename or SampleName.mzML)."""
    names = []
    for row in _lfq_rows_with_data(rows):
        names.append(_lfq_manifest_filename(row, repeated_ids, staged_names))
    dup = [n for n, c in Counter(names).items() if c > 1]
    if dup:
        shown = ", ".join(sorted(dup)[:5])
        more = "..." if len(dup) > 5 else ""
        sys.exit(
            f"Error: LFQ manifest file names must be unique; duplicates: {shown}{more}"
        )


def _write_msstats_tmt_annotation(
    data_rows: list,
    sample_rows: list,
    sample_fieldnames: list,
    sample_to_biorep: dict,
    output_path: str,
    fragpipe_workflow: str = "",
) -> None:
    """MSstatsTMT annotation: Run, Fraction, TechRepMixture, Mixture, Channel, BioReplicate, Condition, condition_name."""
    factor_cols = [c for c in sample_fieldnames if c.startswith("Factor Value[")]

    plex_to_channels: dict[str, dict[str, dict]] = {}
    for row in sample_rows:
        plex = (row.get("plex") or "").strip()
        channel = (row.get("channel") or "").strip()
        if not plex or not channel:
            continue
        sample_name = (row.get("Sample Name") or "").strip()
        biorep = sample_to_biorep.get(sample_name)
        if not biorep:
            sys.exit(f"Error: no BioReplicate for sample {sample_name}")
        cond = _condition_from_factors(row, factor_cols)
        if not cond:
            cond = "Empty" if not sample_name else _make_names_safe(_sanitize_for_fragpipe(sample_name))
        cond_name = _condition_name_from_factors(row, factor_cols) or cond.replace("_", " ")
        plex_to_channels.setdefault(plex, {})[channel] = {
            "bioreplicate": biorep,
            "condition": _msstats_condition(cond),
            "condition_name": cond_name,
        }

    if not plex_to_channels:
        sys.exit("Error: sample_sheet has no plex/channel rows")

    channel_order = _tmt_channel_order(fragpipe_workflow)

    fieldnames = [
        "Run",
        "Fraction",
        "TechRepMixture",
        "Mixture",
        "Channel",
        "BioReplicate",
        "Condition",
        "condition_name",
    ]
    out_rows = []
    for row in data_rows:
        run = (row.get("run") or "").strip()
        if not run:
            sys.exit(f"Error: data_sheet row missing run: {row}")
        plex = (row.get("plex") or "").strip()
        if not plex:
            sys.exit(f"Error: data_sheet row missing plex for run {run}")
        fraction = _require_tmt_cell(row, "fraction")
        tech_rep = _require_tmt_cell(row, "TechRepMixture")
        channel_map = plex_to_channels.get(plex)
        if not channel_map:
            sys.exit(f"Error: no sample_sheet channels for plex {plex} (run {run})")
        emit_order = channel_order if channel_order else list(channel_map.keys())
        for ch_name in emit_order:
            assigned = channel_map.get(ch_name)
            if assigned:
                out_rows.append(
                    {
                        "Run": run,
                        "Fraction": fraction,
                        "TechRepMixture": tech_rep,
                        "Mixture": plex,
                        "Channel": ch_name,
                        "BioReplicate": assigned["bioreplicate"],
                        "Condition": assigned["condition"],
                        "condition_name": assigned["condition_name"],
                    }
                )
            elif channel_order:
                out_rows.append(
                    {
                        "Run": run,
                        "Fraction": fraction,
                        "TechRepMixture": tech_rep,
                        "Mixture": plex,
                        "Channel": ch_name,
                        "BioReplicate": 1,
                        "Condition": "Empty",
                        "condition_name": "Empty",
                    }
                )

    with open(output_path, "w", newline="\n") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"MSstatsTMT annotation written to {output_path} ({len(out_rows)} rows)")


def main():
    parser = argparse.ArgumentParser(
        description="Convert runsheet CSV to FragPipe manifest TSV"
    )
    parser.add_argument("--runsheet", default="", help="LFQ: path to runsheet CSV (one row per mzML)")
    parser.add_argument("--lfq_staged_runsheet", type=Path, help="Original LFQ sheet used to name staged files")
    parser.add_argument("--data_sheet", default="", help="TMT: path to data sheet CSV (one row per mzML). Use --runsheet or --data_sheet.")
    parser.add_argument(
        "--sample_sheet",
        default="",
        help="TMT only: path to sample_sheet CSV (channel-centric). Required for TMT experiment_annotation.",
    )
    parser.add_argument(
        "--assay_suffix",
        default="",
        help="Optional stem suffix for outputs (e.g. _GLProteomics → manifest_GLProteomics.tsv, MSstatsTMT_annotation_GLProteomics.csv). Default: manifest.tsv, experiment_annotation.tsv.",
    )
    parser.add_argument(
        "--fragpipe_workflow",
        default="",
        help="FragPipe workflow preset (e.g. TMT10, TMT16). Fills unused TMT channels with Empty in MSstatsTMT annotation.",
    )
    parser.add_argument(
        "--require_bioreplicate",
        default="true",
        help="Error if a data row has no Bioreplicate (default true). "
        "Set false for sequential-fill smoke sheets.",
    )
    args = parser.parse_args()
    require_bioreplicate = _truthy_flag(args.require_bioreplicate)

    suffix = (args.assay_suffix or "").strip()
    manifest_stem = f"manifest{suffix}" if suffix else "manifest"
    manifest_path = f"{manifest_stem}.tsv"
    exp_anno_path = f"{manifest_stem.replace('manifest', 'experiment_annotation', 1)}.tsv"
    msstats_tmt_anno_path = f"MSstatsTMT_annotation{suffix}.csv" if suffix else "MSstatsTMT_annotation.csv"

    input_file = args.data_sheet or args.runsheet
    if not input_file:
        sys.exit("Error: Provide --runsheet (LFQ) or --data_sheet (TMT)")
    mode = "TMT" if args.data_sheet else "LFQ"

    # Read input
    with open(input_file, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    if not rows:
        sys.exit("Error: Input is empty")

    factor_columns = [
        col for col in reader.fieldnames if col.startswith("Factor Value[")
    ]
    fieldnames = reader.fieldnames or []

    sample_to_experiment = {}
    for row in rows:
        sample_name = _get_sample_id(row)
        if not sample_name:
            continue
        if mode == "LFQ":
            cond_name = _condition_name_from_factors(row, factor_columns)
            if cond_name:
                sample_to_experiment[sample_name] = _sanitize_for_fragpipe(cond_name)
            else:
                sample_to_experiment[sample_name] = "1"

    lfq_repeated_ids = set()
    lfq_staged_names = None
    if mode == "LFQ":
        _check_require_bioreplicate(
            rows, fieldnames, require_bioreplicate, "LFQ runsheet"
        )
        _check_biorep_source_overlap(rows, factor_columns, fieldnames, "LFQ runsheet")
        if args.lfq_staged_runsheet:
            with args.lfq_staged_runsheet.open(newline="", encoding="utf-8-sig") as handle:
                original_rows = list(csv.DictReader(handle))
            lfq_staged_names = {
                _lfq_stage_key(row): f"{name}.mzML"
                for row, name in zip(original_rows, staged_lfq_run_names(original_rows))
                if name
            }
            _validate_lfq_manifest_filenames(rows, lfq_repeated_ids, lfq_staged_names)
        else:
            lfq_repeated_ids = _lfq_repeated_sample_ids(rows)
        if lfq_repeated_ids:
            _validate_lfq_manifest_filenames(rows, lfq_repeated_ids)
            print(
                "LFQ: repeated Sample Name/run detected for "
                f"{len(lfq_repeated_ids)} id(s); those rows use data_file basenames "
                "for manifest/experiment_annotation file names",
                file=sys.stderr,
            )
        sample_to_biorep = _assign_lfq_bioreplicates(rows, factor_columns, fieldnames)
    else:
        sample_to_biorep = {}
        for row in rows:
            sample_name = _get_sample_id(row)
            if not sample_name or not row.get("data_file", "").strip():
                continue
            plex = row.get("plex", "").strip()
            if not plex:
                sys.exit(
                    f"Error: TMT mode requires 'plex' column in data sheet. Missing for: {sample_name}"
                )
            sample_to_biorep[sample_name] = _require_tmt_cell(row, "TechRepMixture")

    with open(manifest_path, "w", newline="\n") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        for row in rows:
            input_file_path = row.get("data_file", "").strip()
            if not input_file_path:
                continue

            sample_name = _get_sample_id(row)
            if not sample_name:
                sys.exit(f"Error: Missing 'run' or 'Sample Name' column in input for row: {row}")

            input_file = (
                _lfq_manifest_filename(row, lfq_repeated_ids, lfq_staged_names)
                if mode == "LFQ"
                else f"{sample_name}.mzML"
            )
            experiment = sample_to_experiment.get(sample_name, "1") if mode == "LFQ" else row.get("plex", "").strip() or ""
            data_type = _row_data_type(row)
            if mode == "TMT":
                bioreplicate = sample_to_biorep.get(sample_name)
                if not bioreplicate:
                    sys.exit(f"Error: missing TechRepMixture for run {sample_name}")
            else:
                bioreplicate = sample_to_biorep.get(sample_name, "1")
            writer.writerow([input_file, experiment or "1", bioreplicate or "1", data_type])

    print(f"Manifest written to {manifest_path}")

    if mode == "LFQ":
        exp_fieldnames = ["file", "sample", "sample_name", "condition", "condition_name", "replicate"]
        sample_to_display_name = {}
        sample_display_from_source = {}
        for row in rows:
            input_file_path = row.get("data_file", "").strip()
            if not input_file_path:
                continue
            sample_id = _get_sample_id(row)
            experiment = sample_to_experiment.get(sample_id, "1")
            bioreplicate = sample_to_biorep.get(sample_id, "1")
            sample = f"{experiment}_{bioreplicate}"
            source_name = (row.get("Source Name") or "").strip()
            display_name = source_name or (row.get("Sample Name") or "").strip() or sample_id
            if sample not in sample_to_display_name or (source_name and not sample_display_from_source.get(sample, False)):
                sample_to_display_name[sample] = display_name
                sample_display_from_source[sample] = bool(source_name)

        exp_rows = []
        for row in rows:
            input_file_path = row.get("data_file", "").strip()
            if not input_file_path:
                continue
            sample_id = _get_sample_id(row)
            experiment = sample_to_experiment.get(sample_id, "1")
            bioreplicate = sample_to_biorep.get(sample_id, "1")
            sample = f"{experiment}_{bioreplicate}"
            sample_name_out = sample_to_display_name.get(sample, sample_id)
            cond_name = _condition_name_from_factors(row, factor_columns) or "Experiment"
            cond_safe = _condition_from_factors(row, factor_columns) or "Experiment"
            exp_rows.append({
                "file": _lfq_manifest_filename(row, lfq_repeated_ids, lfq_staged_names),
                "sample": sample,
                "sample_name": sample_name_out,
                "condition": cond_safe,
                "condition_name": cond_name,
                "replicate": bioreplicate,
            })
        with open(exp_anno_path, "w", newline="\n") as f:
            writer = csv.DictWriter(f, fieldnames=exp_fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(exp_rows)
        print(f"Experiment annotation written to {exp_anno_path}")

    # TMT: write experiment_annotation from data_sheet + sample_sheet (requires --sample_sheet)
    # plex column must match FragPipe folder = Experiment_Bioreplicate (e.g. TMTa_1, TMTa_2 when multiple runs)
    # Per https://fragpipe.nesvilab.org/docs/tutorial_fragpipe.html: one annotation.txt per plex folder
    if mode == "TMT" and args.sample_sheet:
        with open(args.sample_sheet, "r") as f:
            sample_reader = csv.DictReader(f)
            sample_rows = list(sample_reader)
            sample_fieldnames = sample_reader.fieldnames or []
        if not sample_rows:
            sys.exit("Error: Sample sheet is empty")
        factor_cols = [c for c in sample_fieldnames if c.startswith("Factor Value[")]
        _check_require_bioreplicate(
            sample_rows, sample_fieldnames, require_bioreplicate, "TMT sample sheet"
        )
        _check_biorep_source_overlap(
            sample_rows, factor_cols, sample_fieldnames, "TMT sample sheet"
        )
        tmt_sample_to_biorep = _assign_tmt_sample_bioreplicates(
            sample_rows, factor_cols, sample_fieldnames
        )

        folders_seen = set()
        folder_to_plex_base = {}  # folder -> plex base for sample_sheet lookup
        for row in rows:
            plex = row.get("plex", "").strip()
            if not plex:
                continue
            biorep = sample_to_biorep.get(_get_sample_id(row), "1")
            folder = f"{plex}_{biorep}"
            if folder not in folders_seen:
                folders_seen.add(folder)
                folder_to_plex_base[folder] = plex

        # One logical plex in multiple folders → duplicate sample strings across folders; prefix all channels with folder_ for that plex.
        plex_needs_folder_prefix = {pb for pb, n in Counter(folder_to_plex_base.values()).items() if n > 1}

        plex_base_to_channels = {}
        for row in sample_rows:
            plex = row.get("plex", "").strip()
            if not plex:
                continue
            if plex not in plex_base_to_channels:
                plex_base_to_channels[plex] = []
            plex_base_to_channels[plex].append(row)

        exp_fieldnames = ["plex", "channel", "sample", "sample_name", "condition", "condition_name", "replicate"]
        exp_rows = []
        for folder, plex_base in folder_to_plex_base.items():
            channel_rows = plex_base_to_channels.get(plex_base, [])
            for row in channel_rows:
                sample_name = row.get("Sample Name", "").strip()
                if not sample_name:
                    continue
                channel = row.get("channel", "").strip()
                replicate = tmt_sample_to_biorep.get(sample_name, "1")
                cond_name = _condition_name_from_factors(row, factor_cols)
                cond_safe = _condition_from_factors(row, factor_cols) if cond_name else _sanitize_for_fragpipe(sample_name)
                sample_base = _sanitize_for_fragpipe(sample_name) or sample_name
                if plex_base in plex_needs_folder_prefix:
                    sample_fp = _sanitize_for_fragpipe(f"{folder}_{sample_name}")
                else:
                    sample_fp = sample_base
                exp_rows.append({
                    "plex": folder,
                    "channel": channel,
                    "sample": sample_fp,
                    "sample_name": sample_fp,
                    "condition": cond_safe,
                    "condition_name": cond_name,
                    "replicate": replicate,
                })
        with open(exp_anno_path, "w", newline="\n") as f:
            writer = csv.DictWriter(f, fieldnames=exp_fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(exp_rows)
        print(f"Experiment annotation written to {exp_anno_path}")

        data_rows = [r for r in rows if (r.get("data_file") or "").strip()]
        _write_msstats_tmt_annotation(
            data_rows,
            sample_rows,
            sample_fieldnames,
            tmt_sample_to_biorep,
            msstats_tmt_anno_path,
            fragpipe_workflow=args.fragpipe_workflow,
        )


if __name__ == "__main__":
    main()
