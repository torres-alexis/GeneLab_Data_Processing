#!/usr/bin/env python3
"""Package processing records without changing the source directory."""

import argparse
import zipfile
from pathlib import Path

from clean_paths import scrub_nextflow_log_text, scrub_parameter_text
from generate_md5sums import walk_files


def archive_name(relative, suffix):
    if relative.parent == Path(".") and relative.match("nextflow*.txt"):
        if not relative.name.endswith(f"{suffix}.txt"):
            relative = relative.with_name(f"{relative.stem}{suffix}.txt")
    return Path("processing_info") / relative


def check_processing_records(source, archive, suffix):
    for pattern in ("nextflow_processing_info*.txt", "nextflow_run_command*.txt"):
        records = sorted(source.glob(pattern))
        if not records:
            raise ValueError(f"missing file matching: {source / pattern}")
        for record in records:
            if not record.is_file() or not record.stat().st_size:
                raise ValueError(f"missing or empty file: {record}")
            member = archive_name(record.relative_to(source), suffix).as_posix()
            if member not in archive.namelist() or not archive.getinfo(member).file_size:
                raise ValueError(f"missing or empty archive member: {member}")


def package_processing_info(source, suffix, clean_paths):
    output = Path("processing_info.zip")
    with zipfile.ZipFile(output, "x", compression=zipfile.ZIP_DEFLATED, strict_timestamps=False) as archive:
        for root, names in walk_files(source):
            directory = Path(root)
            archive.write(directory, Path("processing_info") / directory.relative_to(source))
            for name in sorted(names):
                path = directory / name
                member = archive_name(path.relative_to(source), suffix)
                if name != member.name and (directory / member.name).exists():
                    raise ValueError(f"Both {name} and {member.name} would be archived as {member}")

                scrub = None
                if directory == source and path.match("nextflow*.txt"):
                    scrub = scrub_nextflow_log_text
                elif path.match(f"FragPipeAnalystR_parameters_*{suffix}.txt"):
                    scrub = scrub_parameter_text
                if clean_paths and scrub:
                    text = path.read_text(encoding="utf-8", errors="replace")
                    cleaned = scrub(text)
                    if cleaned != text:
                        info = zipfile.ZipInfo.from_file(path, member, strict_timestamps=False)
                        archive.writestr(info, cleaned, compress_type=zipfile.ZIP_DEFLATED)
                        continue
                archive.write(path, member)
        check_processing_records(source, archive, suffix)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("processing_info", type=Path)
    parser.add_argument("--assay-suffix", required=True)
    parser.add_argument("--clean-paths", action="store_true")
    args = parser.parse_args()
    try:
        package_processing_info(args.processing_info, args.assay_suffix, args.clean_paths)
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc))
