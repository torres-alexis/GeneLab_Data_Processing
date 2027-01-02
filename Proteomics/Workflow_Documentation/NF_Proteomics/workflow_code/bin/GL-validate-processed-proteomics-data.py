#!/usr/bin/env python

"""
Validate GeneLab Proteomics processed datasets.
"""

import argparse
import fnmatch
import glob
import os
import re
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from decoy_contam import scan_table
from package_processing_info import RECORD_STEMS


def fail(message, log):
    log.write(f"FAIL: {message}\n")
    sys.stderr.write(f"Validation failed: {message}\n")
    sys.exit(1)


def warn(message, log):
    log.write(f"WARN: {message}\n")


def check_dir(path, log, required=True):
    if not os.path.isdir(path):
        if required:
            fail(f"missing directory: {path}", log)
        warn(f"missing directory: {path}", log)
        return False
    log.write(f"OK: directory found: {path}\n")
    return True


def check_nonempty_file(path, log, required=True):
    if not os.path.isfile(path):
        if required:
            fail(f"missing file: {path}", log)
        warn(f"missing file: {path}", log)
        return False
    if os.path.getsize(path) == 0:
        if required:
            fail(f"empty file: {path}", log)
        warn(f"empty file: {path}", log)
        return False
    log.write(f"OK: file found: {path}\n")
    return True


def check_processing_records(source, archive, suffix):
    plain = all((source / f"{stem}.txt").is_file() for stem in RECORD_STEMS)
    for stem in RECORD_STEMS:
        name = f"{stem}{suffix}.txt"
        record = source / (f"{stem}.txt" if plain else name)
        records = list(source.glob(f"{stem}*.txt"))
        if records != [record]:
            raise ValueError(f"Expected only {record.name}, found: {', '.join(p.name for p in records) or 'none'}")
        if not record.is_file() or not record.stat().st_size:
            raise ValueError(f"missing or empty file: {record}")

        member = f"processing_info/{name}"
        matches = fnmatch.filter(archive.namelist(), f"processing_info/{stem}*.txt")
        if matches != [member]:
            raise ValueError(f"Expected only {member}, found: {', '.join(matches) or 'none'}")
        if not archive.getinfo(member).file_size:
            raise ValueError(f"empty archive member: {member}")


def check_md5_manifest(path, log):
    check_nonempty_file(path, log)
    try:
        with open(path) as manifest:
            for number, line in enumerate(manifest, 1):
                name, _, digest = line.rstrip("\n").partition("\t")
                if not name.strip() or not re.fullmatch(r"[0-9a-fA-F]{32}", digest):
                    fail(f"invalid MD5 entry in {path} at line {number}", log)
    except (OSError, UnicodeError) as exc:
        fail(f"cannot read MD5 manifest {path}: {exc}", log)


def check_nonempty_glob(directory, pattern, log, required=True):
    matches = sorted(glob.glob(os.path.join(glob.escape(directory), pattern), recursive=True))
    if not matches:
        path_pattern = os.path.join(directory, pattern)
        if required:
            fail(f"missing file matching: {path_pattern}", log)
        warn(f"missing file matching: {path_pattern}", log)
        return []
    for path in matches:
        check_nonempty_file(path, log, required=required)
    return matches


def check_decoy_free(paths, log, decoy_prefix="rev_", contam_prefix="contam_"):
    for path in paths:
        hits = scan_table(
            Path(path),
            decoy_prefix=decoy_prefix,
            contam_prefix=contam_prefix,
        )
        if hits:
            fail(
                f"{len(hits)} decoy/contam row(s) remain in {path} "
                f"(first: line {hits[0]['line']} {hits[0]['ids']})",
                log,
            )
        log.write(f"OK: no decoy/contam rows in {path}\n")


def main():
    parser = argparse.ArgumentParser(description="Validate NF_Proteomics processed outputs.")
    parser.add_argument("--outdir", required=True, help="Completed workflow output root")
    parser.add_argument("--assay_suffix", default="", help="e.g. _GLProteomics")
    parser.add_argument("--staged", action="store_true", help="Check the staged ZIP and MD5 files in the working directory")
    parser.add_argument("--output", default=None, help="Validation log filename")
    parser.add_argument(
        "--require-post-processing",
        default="true",
        help="Require GeneLab/ md5s + processing_info (default true for NF post-processing).",
    )
    parser.add_argument(
        "--check-decoys",
        default="true",
        help="Fail if published DE / MSstats tables still contain decoys or cRAP.",
    )
    parser.add_argument(
        "--decoy-prefix",
        default="rev_",
        help="Decoy identifier prefix.",
    )
    parser.add_argument(
        "--contam-prefix",
        default="contam_",
        help="Contaminant identifier prefix.",
    )
    args = parser.parse_args()

    require_pp = str(args.require_post_processing).strip().lower() in {"1", "true", "yes"}
    check_decoys = str(args.check_decoys).strip().lower() in {"1", "true", "yes"}

    outdir = os.path.abspath(args.outdir)
    output = args.output or f"validate_processed_proteomics{args.assay_suffix}.log"
    suffix = args.assay_suffix
    suffix_pattern = glob.escape(suffix)

    with open(output, "w") as log:
        log.write("NF_Proteomics processed output validation\n")
        log.write(f"outdir: {outdir}\n")
        log.write(f"assay_suffix: {suffix}\n\n")

        check_dir(outdir, log)
        for dirname in ("RawData", "RawBeans", "Metadata", "FragPipe"):
            check_dir(os.path.join(outdir, dirname), log, required=False)

        fragpipe = os.path.join(outdir, "FragPipe")
        if os.path.isdir(fragpipe):
            fp_zip = glob.glob(os.path.join(glob.escape(fragpipe), f"fragpipe{suffix_pattern}.zip"))
            tables = []
            for pat in (
                "combined_protein.tsv",
                "combined_peptide.tsv",
                "abundance_protein*.tsv",
                "msstats.csv",
            ):
                tables.extend(glob.glob(os.path.join(glob.escape(fragpipe), pat)))
            if not fp_zip and not tables:
                fail("FragPipe/ exists but no fragpipe zip or combined/tmt/msstats tables", log)
            for path in fp_zip + tables:
                check_nonempty_file(path, log)

        # pmultiqc / MultiQC if search ran
        for qc_dir in ("pmultiqc", "MultiQC"):
            d = os.path.join(outdir, qc_dir)
            if os.path.isdir(d):
                check_nonempty_glob(d, f"multiqc*{suffix_pattern}*", log, required=False)

        # MSstats / MSstatsTMT
        comparison_files = []
        for dirname, pat in (
            ("MSstats", f"msstats_comparison{suffix_pattern}.csv"),
            ("MSstatsTMT", f"msstatstmt_comparison{suffix_pattern}.csv"),
        ):
            d = os.path.join(outdir, dirname)
            if os.path.isdir(d):
                comparison_files.extend(check_nonempty_glob(d, pat, log, required=True))

        for dirname, pattern in (
            ("MSstatsTMTPTM", f"msstatstmtptm_*comparison*{suffix_pattern}.csv"),
            ("processing_info", f"FragPipeAnalystR_*{suffix_pattern}.RData"),
        ):
            for path in sorted(glob.glob(os.path.join(glob.escape(outdir), dirname, pattern))):
                check_nonempty_file(path, log)

        fpar = os.path.join(outdir, "FragPipeAnalystR")
        de_files = []
        if os.path.isdir(fpar):
            for path in sorted(glob.glob(os.path.join(glob.escape(fpar), "**", "*"), recursive=True)):
                if os.path.isdir(path):
                    continue
                relative = Path(path).relative_to(fpar)
                if len(relative.parts) <= 2 and not relative.stem.endswith(suffix):
                    continue
                check_nonempty_file(path, log)
                if fnmatch.fnmatch(relative.name, f"DE_results_*{suffix_pattern}.csv"):
                    de_files.append(path)
            if not de_files:
                fail(f"FragPipeAnalystR/ exists but no DE_results_*{suffix}.csv", log)

        if check_decoys:
            check_decoy_free(
                comparison_files + de_files,
                log,
                decoy_prefix=args.decoy_prefix,
                contam_prefix=args.contam_prefix,
            )

        if require_pp:
            for dirname in ("GeneLab", "processing_info"):
                check_dir(os.path.join(outdir, dirname), log, required=True)

            post_dir = "." if args.staged else os.path.join(outdir, "GeneLab")
            post_suffix = "" if args.staged else suffix
            archive_path = os.path.join(post_dir, f"processing_info{post_suffix}.zip")
            check_nonempty_file(archive_path, log)
            try:
                with zipfile.ZipFile(archive_path) as archive:
                    check_processing_records(Path(outdir) / "processing_info", archive, suffix)
            except (OSError, ValueError, zipfile.BadZipFile) as exc:
                fail(str(exc), log)

            check_md5_manifest(os.path.join(post_dir, f"raw_md5sum{post_suffix}.tsv"), log)
            check_md5_manifest(os.path.join(post_dir, f"processed_md5sum{post_suffix}.tsv"), log)

        log.write("\nValidation completed successfully.\n")

    print(f"Validation log written: {output}")


if __name__ == "__main__":
    main()
