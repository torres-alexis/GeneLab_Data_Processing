#!/usr/bin/env python3
"""MD5 manifests for NF_Proteomics post-processing.

- raw: files under <outdir>/RawData/.
- processed: selected published outputs under <outdir>.
"""

import os
import sys
import hashlib
import argparse
import fnmatch


def calculate_md5(filepath):
    md5_hash = hashlib.md5()
    actual_path = os.path.realpath(filepath) if os.path.islink(filepath) else filepath
    try:
        with open(actual_path, "rb") as f:
            for chunk in iter(lambda: f.read(4096), b""):
                md5_hash.update(chunk)
        return md5_hash.hexdigest()
    except OSError as e:
        sys.stderr.write(f"Error calculating MD5 for {filepath}: {e}\n")
        return "ERROR"


def walk_files(directory):
    def raise_walk_error(error):
        raise error

    ancestors = {}
    for root, _, files in os.walk(directory, followlinks=True, onerror=raise_walk_error):
        real_root = os.path.realpath(root)
        parents = ancestors.get(os.path.dirname(root), ())
        if real_root in parents:
            raise OSError(f"Directory symlink cycle: {root}")
        ancestors[root] = parents + (real_root,)
        yield root, files


def collect_raw_files(outdir):
    """Published staging outputs: all regular files under RawData/."""
    raw_dir = os.path.join(outdir, "RawData")
    if not os.path.isdir(raw_dir):
        return []
    out = []
    for root, files in walk_files(raw_dir):
        for fn in files:
            fp = os.path.join(root, fn)
            if os.path.isfile(fp):
                out.append(fp)
    return sorted(out, key=lambda p: os.path.relpath(p, raw_dir).lower())


def collect_matches(base_dir, patterns):
    if not os.path.isdir(base_dir):
        return []
    out = []
    for root, files in walk_files(base_dir):
        for fn in files:
            if any(fnmatch.fnmatch(fn, pattern) for pattern in patterns):
                fp = os.path.join(root, fn)
                if os.path.isfile(fp):
                    out.append(fp)
    return sorted(out, key=lambda p: os.path.relpath(p, base_dir).lower())


def collect_first_match(base_dir, pattern):
    matches = collect_matches(base_dir, [pattern])
    return matches[:1]


def collect_processed_files(outdir, assay_suffix, processing_info=None):
    out = []
    out.extend(collect_matches(os.path.join(outdir, "RawBeans"), [f"rawbeans_report{assay_suffix}.zip"]))
    out.extend(collect_matches(os.path.join(outdir, "Metadata"), [
        "*runsheet*.csv",
        "manifest*.tsv",
        "experiment_annotation*.tsv",
        "tech_reps_dropped.tsv",
    ]))
    out.extend(collect_matches(os.path.join(outdir, "Proteome"), ["*.fa*"]))
    out.extend(collect_matches(os.path.join(outdir, "pmultiqc"), [
        "multiqc*.html",
        "multiqc*_data.zip",
    ]))
    out.extend(collect_matches(os.path.join(outdir, "MSstats"), [
        "msstats_comparison*.csv",
        "msstats_contrasts*.csv",
    ]))
    out.extend(collect_matches(os.path.join(outdir, "MSstatsTMT"), [
        "msstatstmt_comparison*.csv",
        "msstatstmt_contrasts*.csv",
    ]))
    out.extend(collect_matches(os.path.join(outdir, "MSstatsTMTPTM"), [
        "msstatstmtptm_comparison*.csv",
        "msstatstmtptm_ptm_comparison*.csv",
        "msstatstmtptm_adjusted_comparison*.csv",
        "msstatstmtptm_protein_comparison*.csv",
        "msstatstmtptm_contrasts*.csv",
    ]))
    out.extend(collect_matches(os.path.join(outdir, "FragPipe"), [
        "combined_*.tsv",
        "msstats.csv",
        "msstats_ptm.csv",
        "abundance_*.tsv",
        "ratio_*.tsv",
        f"fragpipe{assay_suffix}.zip",
    ]))

    fpa_dir = os.path.join(outdir, "FragPipeAnalystR")
    out.extend(collect_matches(fpa_dir, [
        f"FragPipeAnalystR_parameters_*{assay_suffix}.txt",
        f"*matrix_*{assay_suffix}.csv",
        f"QC_plots_*{assay_suffix}.zip",
        f"comparison_plots_*{assay_suffix}.zip",
        f"pathway_analysis_plots_*{assay_suffix}.zip",
        f"DE_plots_*{assay_suffix}.zip",
        f"DE_results_*{assay_suffix}.csv",
    ]))
    out.extend(collect_first_match(fpa_dir, f"SampleTable{assay_suffix}.csv"))
    out.extend(collect_first_match(fpa_dir, f"contrasts{assay_suffix}.csv"))

    genelab = os.path.join(outdir, "GeneLab")
    out.extend(collect_matches(genelab, [
        f"software_versions{assay_suffix}.md",
        f"processed_data_protocol{assay_suffix}.txt",
    ]))
    if processing_info:
        out.append(processing_info)
    else:
        out.extend(collect_matches(genelab, [f"processing_info{assay_suffix}.zip"]))

    def published_path(path):
        if path == processing_info:
            return os.path.join("GeneLab", os.path.basename(path)).lower()
        return os.path.relpath(path, outdir).lower()

    seen = set()
    unique = []
    for fp in sorted(out, key=published_path):
        key = os.path.abspath(fp)
        if key in seen:
            continue
        seen.add(key)
        unique.append(fp)
    return unique


def dedup_by_basename(filename):
    seen = set()
    lines = []
    try:
        with open(filename, "r") as f:
            for line in f:
                if not line.strip():
                    continue
                key = line.split("\t", 1)[0]
                if key not in seen:
                    seen.add(key)
                    lines.append(line)
    except FileNotFoundError:
        return
    with open(filename, "w") as f:
        f.writelines(lines)


def main():
    parser = argparse.ArgumentParser(description="Generate MD5 TSVs for GeneLab proteomics outputs.")
    parser.add_argument("--outdir", required=True, help="Completed workflow output root (contains RawData/, etc.)")
    parser.add_argument("--assay_suffix", default="", help="e.g. _GLProteomics")
    parser.add_argument("--processing-info", help="Staged processing_info ZIP for the processed manifest")
    parser.add_argument("--output-suffix", help="MD5 file suffix (defaults to the assay suffix)")
    parser.add_argument("--raw", action="store_true")
    parser.add_argument("--processed", action="store_true")
    args = parser.parse_args()

    do_raw = args.raw or not (args.raw or args.processed)
    do_processed = args.processed or not (args.raw or args.processed)

    outdir = os.path.abspath(args.outdir)
    output_suffix = args.assay_suffix if args.output_suffix is None else args.output_suffix
    raw_md5_file = f"raw_md5sum{output_suffix}.tsv"
    processed_md5_file = f"processed_md5sum{output_suffix}.tsv"

    if do_raw:
        raw_paths = collect_raw_files(outdir)
        raw_count = 0
        with open(raw_md5_file, "w") as f:
            for filepath in raw_paths:
                md5sum = calculate_md5(filepath)
                f.write(f"{os.path.basename(filepath)}\t{md5sum}\n")
                raw_count += 1
        print(f"Raw (RawData/*): {raw_count} rows -> {raw_md5_file}")
        dedup_by_basename(raw_md5_file)

    if do_processed:
        print(f"Scanning (processed): {outdir}")
        processed_paths = collect_processed_files(outdir, args.assay_suffix, args.processing_info)
        processed_lines = []
        for filepath in processed_paths:
            md5sum = calculate_md5(filepath)
            name = f"processing_info{args.assay_suffix}.zip" if filepath == args.processing_info else os.path.basename(filepath)
            processed_lines.append(f"{name}\t{md5sum}\n")
        processed_count = len(processed_lines)
        with open(processed_md5_file, "w") as f:
            f.writelines(processed_lines)
        print(f"Processed: {processed_count} rows -> {processed_md5_file}")
        dedup_by_basename(processed_md5_file)


if __name__ == "__main__":
    main()
