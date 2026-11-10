"""Shared helpers for Has Tech Reps / Source Name technical-replicate handling."""

from __future__ import annotations

import re
from collections import Counter
from pathlib import Path
from urllib.parse import unquote, urlsplit


def data_file_name(row: dict) -> str:
    data_file = (row.get("data_file") or "").strip()
    if data_file.startswith(("https://", "http://", "s3://")):
        data_file = unquote(urlsplit(data_file).path)
    return Path(data_file).name


def staged_lfq_run_names(rows: list[dict]) -> list[str]:
    sample_names = [(row.get("Sample Name") or "").strip() for row in rows]
    counts = Counter(sample_names)
    # Match remapLfqFractionIds in workflows/proteomics.nf.
    return [
        re.sub(r"\.mzml$", "", data_file_name(row), flags=re.IGNORECASE)
        if name and counts[name] > 1 else name
        for row, name in zip(rows, sample_names)
    ]


def parse_has_tech_reps(val) -> bool | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s:
        return None
    u = s.upper()
    if u in ("TRUE", "T", "1", "YES"):
        return True
    if u in ("FALSE", "F", "0", "NO"):
        return False
    return None


def fragpipe_biorep_label(label: str) -> str:
    """Sanitize a label for FragPipe / FragPipeAnalystR analysis script sample strings. TMT BioReplicate uses numeric IDs via runsheet_to_metadata."""
    if not label or not str(label).strip():
        return "1"
    return re.sub(r"[^A-Za-z0-9_]", "_", str(label).strip()) or "1"


def numeric_biorep_for_subject(subject_key: str, subject_to_id: dict, counter: list) -> str:
    """Assign stable numeric Bioreplicate IDs for FragPipe manifest (must be integer-like)."""
    key = (subject_key or "").strip()
    if not key:
        key = "__default__"
    if key not in subject_to_id:
        subject_to_id[key] = str(counter[0])
        counter[0] += 1
    return subject_to_id[key]
