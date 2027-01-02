#!/usr/bin/env python3
"""Rename FragPipe table sample columns for published outputs."""

import argparse
import csv
import sys
from pathlib import Path


LFQ_MEASUREMENTS = (
    "MaxLFQ Intensity",
    "iBAQ Intensity",
    "Intensity",
    "Unique Spectral Count",
    "Total Spectral Count",
    "Spectral Count",
    "Match Type",
    "Localization",
    "Localization Probability",
    "Apex Retention Time",
    "Apex Scan Number",
    "Retention Time Start",
    "Retention Time End",
    "Retention Time FWHM",
    "Traced Scans",
    "Apex Ion Mobility",
    "Ion Mobility Start",
    "Ion Mobility End",
    "Ion Mobility FWHM",
)
LFQ_SUFFIXES = tuple(
    suffix
    for field in LFQ_MEASUREMENTS
    for suffix in (" " + field, "." + field.replace(" ", "."))
)
LFQ_SUMMARY_COLUMNS = {
    "Combined Spectral Count",
    "Combined Unique Spectral Count",
    "Combined Total Spectral Count",
    "Best Localization Probability",
}


def read_sample_display_map(experiment_annotation: Path) -> dict[str, str]:
    with experiment_annotation.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "sample" not in (reader.fieldnames or []) or "sample_name" not in (reader.fieldnames or []):
            raise SystemExit("experiment_annotation must contain 'sample' and 'sample_name' columns")

        sample_display_map = {}
        for row in reader:
            sample = (row.get("sample") or "").strip()
            sample_name = (row.get("sample_name") or "").strip() or sample
            if sample and sample not in sample_display_map:
                sample_display_map[sample] = sample_name
        return sample_display_map


def build_column_map(sample_display_map: dict[str, str], table_type: str) -> dict[str, str]:
    column_map = sample_display_map.copy()
    if table_type == "LFQ":
        for sample, display in sample_display_map.items():
            for suffix in LFQ_SUFFIXES:
                column = sample + suffix
                column_map[column] = column if column in column_map else display + suffix
        for column in LFQ_SUMMARY_COLUMNS:
            column_map.pop(column, None)
            column_map.pop(column.replace(" ", "."), None)
    return column_map


def clean_table(input_table: Path, output_dir: Path, column_map: dict[str, str]) -> Path:
    with input_table.open(newline="", encoding="utf-8") as in_handle:
        reader = csv.reader(in_handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            print(f"WARNING: {input_table} is empty; skipping cleaned table", file=sys.stderr)
            return None

        output_dir.mkdir(parents=True, exist_ok=True)
        output_table = output_dir / input_table.name
        with output_table.open("w", newline="", encoding="utf-8") as out_handle:
            writer = csv.writer(out_handle, delimiter="\t", lineterminator="\n")
            writer.writerow([column_map.get(column, column) for column in header])
            writer.writerows(reader)

    return output_table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--experiment_annotation", required=True, type=Path)
    parser.add_argument("--output_dir", default=".", type=Path)
    parser.add_argument("--type", required=True, choices=("LFQ", "TMT"))
    parser.add_argument("tables", nargs="+", type=Path)
    args = parser.parse_args()

    sample_display_map = read_sample_display_map(args.experiment_annotation)
    column_map = build_column_map(sample_display_map, args.type)
    for table in args.tables:
        clean_table(table, args.output_dir, column_map)


if __name__ == "__main__":
    main()
