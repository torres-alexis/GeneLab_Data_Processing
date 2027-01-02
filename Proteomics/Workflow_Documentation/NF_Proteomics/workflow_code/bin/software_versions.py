#!/usr/bin/env python
"""Consolidate process-emitted software versions into a markdown table and YAML.

Input: YAML file with format:
  "TaskName":
      "SoftwareName": version

Output: Markdown and YAML summaries and a JSON record of task versions.
"""
from __future__ import annotations
import json
import re
from pathlib import Path

import yaml


CONFIG = {
    "proteomics": [
        ["NF_Proteomics", "https://github.com/nasa/GeneLab_Data_Processing/tree/master/Proteomics"],
        ["dp_tools", "https://github.com/J-81/dp_tools"],
        ["RawBeans", "https://bitbucket.org/incpm/prot-qc/src/master/protqc/"],
        ["Philosopher", "https://philosopher.nesvilab.org/"],
        ["FragPipe", "https://fragpipe.nesvilab.org/"],
        ["MultiQC", "https://multiqc.info/"],
        ["pmultiqc", "https://github.com/bigbio/pmultiqc"],
        ["R", "https://www.r-project.org/"],
        ["MSstats", "https://msstats.org/"],
        ["MSstatsTMT", "https://msstats.org/"],
        ["MSstatsPTM", "https://msstats.org/"],
        ["FragPipeAnalystR", "https://github.com/Nesvilab/FragPipeAnalystR"],
    ]
}

# Skip these when processing (infra, not assay-specific)
SKIP_SOFTWARE = {"file", "wget", "python", "nextflow"}

# FragPipe-internal (bundled): exclude from software table
SKIP_FRAGPIPE_INTERNAL = {"batmass", "msfragger", "msbooster", "diann", "percolator", "ionquant"}


def _represent_str_always_quoted(dumper, data: str):
    return dumper.represent_scalar("tag:yaml.org,2002:str", data, style='"')


class QuotedStringDumper(yaml.SafeDumper):
    """YAML dumper that always quotes strings to avoid downstream numeric coercion."""


QuotedStringDumper.add_representer(str, _represent_str_always_quoted)


def normalize_name(name: str, known_names: list) -> str:
    """Match software name against known names, ignoring case and special chars."""
    name_clean = re.sub(r"[^a-zA-Z0-9]", "", name.lower())
    for known, _ in known_names:
        if re.sub(r"[^a-zA-Z0-9]", "", known.lower()) == name_clean:
            return known
    print(f"Warning: Unknown software detected: {name}")
    return name


def task_versions(versions_path, known_names):
    with versions_path.open() as stream:
        document = yaml.compose(stream, Loader=yaml.SafeLoader)
    if not isinstance(document, yaml.MappingNode):
        raise ValueError("Expected task-to-software version mappings")

    records = set()
    for task, packages in document.value:
        if packages.tag == "tag:yaml.org,2002:null":
            continue
        if not isinstance(packages, yaml.MappingNode):
            raise ValueError(f"Expected software versions for {task.value}")
        for software, value in packages.value:
            if not isinstance(value, yaml.ScalarNode):
                raise ValueError(f"Invalid version for {software.value} in {task.value}")
            name = normalize_name(software.value, known_names)
            ver = "" if value.tag == "tag:yaml.org,2002:null" else value.value.strip()
            records.add((task.value, name, ver or "unknown"))
    return sorted(records)


def main(
    versions_path: Path,
    output_path: Path,
    assay: str = "proteomics",
    workflow: str = None,
    workflow_version: str = None,
):
    software_urls = {name: url for name, url in CONFIG[assay]}
    records = task_versions(versions_path, CONFIG[assay])
    provenance = [
        {"task": task, "program": name, "version": ver}
        for task, name, ver in records
    ]
    output_path.with_suffix(".json").write_text(json.dumps(provenance, indent=2) + "\n")

    observed = {}
    if workflow and workflow_version:
        observed[workflow] = {workflow_version}
    for _, name, ver in records:
        if name.lower() not in SKIP_SOFTWARE:
            observed.setdefault(name, set()).add(ver)

    processed_versions = {
        name: "; ".join(sorted(versions - {"unknown"})) or "unknown"
        for name, versions in observed.items()
    }
    if not processed_versions:
        print("No software versions found to process")
        return

    config_order = [name for name, _ in CONFIG[assay]]
    known_software = [x for x in config_order if x in processed_versions]
    unknown_software = sorted(
        [
            x
            for x in processed_versions
            if x not in config_order
            and re.sub(r"[^a-zA-Z0-9]", "", x.lower()) not in SKIP_FRAGPIPE_INTERNAL
        ]
    )
    ordered_programs = known_software + unknown_software

    # Build markdown table (no tabulate dependency)
    lines = ["| Program | Version | Relevant Links |", "| --- | --- | --- |"]
    for program in ordered_programs:
        ver = processed_versions[program]
        url = software_urls.get(program, "")
        lines.append(f"| {program} | {ver} | {url} |")
    output_path.write_text("\n".join(lines) + "\n")

    versions_dict = {p: processed_versions[p] for p in ordered_programs}
    yaml_output = output_path.with_suffix(".yaml")
    with yaml_output.open("w") as f:
        yaml.dump(versions_dict, f, sort_keys=False, default_flow_style=False, Dumper=QuotedStringDumper)
    print(f"Wrote {output_path} and {yaml_output}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Consolidate software versions into markdown table")
    parser.add_argument("input", type=Path, help="Path to combined versions YAML file")
    parser.add_argument("output", type=Path, help="Output markdown file path")
    parser.add_argument("--assay", choices=["proteomics"], default="proteomics")
    parser.add_argument("--workflow", type=str, help="Workflow name (e.g. NF_Proteomics)")
    parser.add_argument("--workflow_version", type=str, help="Workflow version")
    args = parser.parse_args()
    main(args.input, args.output, args.assay, args.workflow, args.workflow_version)
