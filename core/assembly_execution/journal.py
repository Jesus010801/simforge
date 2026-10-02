"""Append-only JSONL execution journal (``.simforge/assembly/journal.jsonl``).

History and fallback lineage evidence — never the molecular source of truth.
Lines are only ever appended (and fsync'ed); a truncated last line from a
crash is tolerated by readers.  Every operation event carries the run id, a
per-run operation sequence number and the semantic state fingerprint.
"""
from __future__ import annotations

import json
import os
from enum import Enum
from pathlib import Path
from typing import Any

from core.assembly_execution.workspace import now

JOURNAL_SCHEMA = "simforge-assembly-journal/0.1"


class Event(str, Enum):
    RUN_STARTED = "RUN_STARTED"
    OBSERVED = "OBSERVED"
    PLAN_STALE = "PLAN_STALE"
    OPERATION_STARTED = "OPERATION_STARTED"
    OPERATION_FINISHED = "OPERATION_FINISHED"
    EFFECT_CHECK = "EFFECT_CHECK"
    ATTESTED = "ATTESTED"
    DECISION_RECORDED = "DECISION_RECORDED"
    DECISION_REQUIRED = "DECISION_REQUIRED"
    RUN_STOPPED = "RUN_STOPPED"
    RUN_COMPLETED = "RUN_COMPLETED"


def make_event(event: Event, run_id: str, **fields: Any) -> dict[str, Any]:
    return {"schema": JOURNAL_SCHEMA, "event": event.value, "run_id": run_id, "at": now(), **fields}


def append(path: Path, events: list[dict[str, Any]]) -> None:
    if not events:
        return
    with open(path, "a", encoding="utf-8") as fh:
        for ev in events:
            fh.write(json.dumps(ev, sort_keys=True, default=str) + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def read_events(path: Path) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    if not Path(path).is_file():
        return out
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            ev = json.loads(line)
        except ValueError:
            continue                            # truncated tail of an interrupted append
        if isinstance(ev, dict):
            out.append(ev)
    return out


def interrupted_operations(events: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """OPERATION_STARTED records without a matching OPERATION_FINISHED (diagnostic only:
    resume is decided by the physical state, never by these records)."""
    finished = {(e.get("run_id"), e.get("op_seq")) for e in events if e.get("event") == Event.OPERATION_FINISHED.value}
    return [{"run_id": e.get("run_id"), "op_seq": e.get("op_seq"), "operation": e.get("operation"),
             "started_at": e.get("at"), "intended_outputs": e.get("outputs")}
            for e in events if e.get("event") == Event.OPERATION_STARTED.value
            and (e.get("run_id"), e.get("op_seq")) not in finished]
