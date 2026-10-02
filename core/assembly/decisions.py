"""Persisted decision answers (``.simforge/assembly/assembly_decisions.yaml``) — reader.

Every answer is bound to the content fingerprints of the artifacts the
question was about (the candidate artifacts named by its options and their
evidence) at the moment it was answered.  When the current question binds a
different set of fingerprints — a candidate changed, disappeared or a new one
appeared — the answer is *stale* and is never silently reused.

Only ``simforge assemble --execute`` writes this file
(``core.assembly_execution.decisions``); ``--dry-run`` reads it and may apply
``--decide`` answers ephemerally, without persisting anything.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from pydantic import BaseModel, Field

from core.assembly.fingerprint import full_sha
from core.assembly.models import Decision
from core.assembly.workspace import WorkspaceLayout

DECISIONS_SCHEMA = "simforge-assembly-decisions/0.1"


class PersistedAnswer(BaseModel):
    decision_id: str
    key: str
    bound: dict[str, str] = Field(default_factory=dict)     # artifact id -> full sha256
    question: str = ""
    answered_at: str = ""
    run_id: Optional[str] = None
    source: str = "cli"


class DecisionsFile(BaseModel):
    schema_version: str = DECISIONS_SCHEMA
    answers: list[PersistedAnswer] = Field(default_factory=list)   # append-only history


class AnswerVerdict(BaseModel):
    decision_id: str
    key: str
    status: str                                 # applied | stale | inactive | overridden
    reason: str = ""


def read_answers(layout: WorkspaceLayout) -> tuple[DecisionsFile, list[str]]:
    p = layout.decisions
    if not p.is_file():
        return DecisionsFile(), []
    import yaml
    try:
        data = yaml.safe_load(p.read_text()) or {}
        doc = DecisionsFile.model_validate(data)
    except Exception as exc:                    # unreadable answers are ignored, never guessed
        return DecisionsFile(), [f"unreadable {layout.rel(p)}: {exc}"]
    if doc.schema_version != DECISIONS_SCHEMA:
        return DecisionsFile(), [f"{layout.rel(p)}: unsupported schema {doc.schema_version}"]
    return doc, []


def latest(doc: DecisionsFile) -> dict[str, PersistedAnswer]:
    out: dict[str, PersistedAnswer] = {}
    for a in doc.answers:                       # later answers supersede earlier ones
        out[a.decision_id] = a
    return out


def decision_binding(decision: Decision, res) -> dict[str, str]:
    """Artifact ids the decision is about -> their current full content digests."""
    known = {a.record.id: a for a in res.discovery.artifacts}
    ids: set[str] = set()
    for o in decision.options:
        for token in (o.key, o.key.rsplit("@", 1)[-1] if "@" in o.key else ""):
            if token in known:
                ids.add(token)
        for e in o.evidence:
            ids.update(s for s in e.sources if s in known)
    return {i: full_sha(known[i].record, known[i].abspath) for i in sorted(ids)}
