"""Atomic publication and history for live MNP-Flex classifications."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import tempfile
import time
from typing import Any

from robin.analysis.mnpflex_history import HISTORY_FILENAME, history_record

WORKFLOW_MARKER = "mnpflex_workflow.json"


def write_json_atomic(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2)
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def workflow_manages_mnpflex(sample_dir: Path, workflow_steps=()) -> bool:
    return (
        any(str(step).split(":")[-1] == "mnpflex" for step in (workflow_steps or ()))
        or (sample_dir / WORKFLOW_MARKER).is_file()
    )


def record_result(summary_path: Path, sample_dir: Path, *, run_mode: str) -> None:
    """Called under the sample run lock, once per successful classification."""
    payload = json.loads(summary_path.read_text())
    now = time.time()
    payload.update(run_mode=run_mode, classified_at=now)
    if run_mode == "realtime":
        payload["research_use_only"] = True
    row: dict[str, Any] = {"timestamp": now * 1000}
    for score in payload.get("classifier_summary", {}).get("scores", []):
        ref = score.get("reference_group") or {}
        label = ref.get("molecular_subclass") or ref.get("name")
        if label and score.get("score") is not None:
            row[label] = score["score"]
    history = sample_dir / "mnpflex_scores.csv"
    rows = []
    fields = ["timestamp"]
    if history.is_file():
        with history.open(newline="") as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames or fields)
            rows = list(reader)
    fields.extend(key for key in row if key not in fields)
    rows.append(row)
    fd, name = tempfile.mkstemp(prefix=".mnpflex-scores-", dir=sample_dir)
    try:
        with os.fdopen(fd, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        os.replace(name, history)
    finally:
        Path(name).unlink(missing_ok=True)
    record = history_record(payload, timestamp_ms=now * 1000, run_mode=run_mode)
    with (sample_dir / HISTORY_FILENAME).open("a+b") as handle:
        if handle.tell():
            handle.seek(-1, os.SEEK_END)
            last = handle.read(1)
            if last != b"\n":
                handle.write(b"\n")
        handle.write((json.dumps(record, allow_nan=False) + "\n").encode("utf-8"))
    write_json_atomic(summary_path, payload)
