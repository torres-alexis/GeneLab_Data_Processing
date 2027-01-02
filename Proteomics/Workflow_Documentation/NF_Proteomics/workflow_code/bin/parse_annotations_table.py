#!/usr/bin/env python3
import csv
import shlex
import sys
from pathlib import Path

table, organism_sci, require_row = sys.argv[1:]
key = (organism_sci[:1].upper() + organism_sci[1:]).replace("_", " ")

with open(table, newline="", encoding="utf-8") as handle:
    organisms = {row[1]: row for row in csv.reader(handle) if len(row) > 1}

row = organisms.get(key)
if row is None:
    if require_row == "true":
        sys.exit(f"Organism '{key}' is not in the reference annotations table. Specify --uniprot_id or --reference_proteome.")
    print(f"WARNING: Organism '{key}' not in reference annotations table.")
else:
    print(f"Reference table match for '{key}':")

with Path("parsed.env").open("w", encoding="utf-8") as out:
    for name, index in (("gene_annotations_url", 10), ("uniprot_id", 12), ("proteome_source", 13)):
        value = row[index] if row and len(row) > index else ""
        if row:
            print(f"  {name}: {value or '(empty)'}")
        out.write(f"{name}={shlex.quote(value)}\n")
