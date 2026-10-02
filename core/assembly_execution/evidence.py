"""Writers for persisted evidence: attestations and decision answers."""
from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

from core.assembly.attestations import Attestation, BoundFingerprint
from core.assembly.decisions import DecisionsFile, PersistedAnswer, decision_binding, read_answers
from core.assembly.models import Decision, FacetStatus
from core.assembly_execution.workspace import SnapshotExists, Workspace, now

FRONTIER_ROLES = ("coordinates", "topology", "topology_closure")


def frontier_bindings(frontier: dict[str, Optional[str]]) -> list[BoundFingerprint]:
    out = []
    for role in FRONTIER_ROLES:
        sha = frontier.get(role)
        if sha:
            out.append(BoundFingerprint(role=role, sha256=sha, path=frontier.get(f"{role}_path")))
    return out


def make_attestation(frontier: dict[str, Optional[str]], facet: str, status: FacetStatus, *,
                     validator: str, validator_version: str = "", request: Optional[dict[str, Any]] = None,
                     summary: Optional[dict[str, Any]] = None, extra: Optional[list[BoundFingerprint]] = None,
                     run_id: Optional[str] = None) -> Attestation:
    return Attestation(facet=facet, status=status, inputs=frontier_bindings(frontier) + list(extra or []),
                       validator=validator, validator_version=validator_version, request=request or {},
                       summary=summary or {}, created_at=now(), run_id=run_id)


def derive_attestation(source: Attestation, *, via_operation: str, output_frontier: dict[str, Optional[str]],
                       run_id: Optional[str]) -> Attestation:
    """Explicit derived evidence across a verified lineage edge — never a copy that
    pretends the validator ran on the new artifact."""
    carried = [b for b in source.inputs if b.role not in FRONTIER_ROLES]
    src = source.bound("coordinates")
    return Attestation(facet=source.facet, status=source.status,
                       inputs=frontier_bindings(output_frontier) + carried,
                       validator=source.validator, validator_version=source.validator_version,
                       request=source.request, summary=source.summary, created_at=now(), run_id=run_id,
                       derived_from=source.id, via_operation=via_operation,
                       source_input_hash=src.sha256 if src else None,
                       target_output_hash=output_frontier.get("coordinates"))


def write_attestation(ws: Workspace, att: Attestation) -> tuple[Path, bool]:
    """``(path, created)``; an identical finding (same id) is never rewritten."""
    path = ws.attestations / f"{att.facet}-{att.id[:16]}.json"
    if path.exists():
        return path, False
    try:
        ws.write_once(path, att.model_dump_json(indent=2) + "\n")
    except SnapshotExists:
        return path, False
    return path, True


def persist_answer(ws: Workspace, decision: Decision, key: str, res, run_id: str) -> PersistedAnswer:
    """Append a fingerprint-bound answer (the file keeps the full history)."""
    import yaml
    doc, problems = read_answers(ws)
    if problems:                                # never replace a history we cannot read
        raise RuntimeError("; ".join(problems))
    ans =PersistedAnswer(decision_id=decision.id, key=key, bound=decision_binding(decision, res),
                          question=decision.question, answered_at=now(), run_id=run_id)
    doc = DecisionsFile(answers=list(doc.answers) + [ans])
    tmp = ws.decisions.with_name(ws.decisions.name + ".tmp")
    tmp.write_text(yaml.safe_dump(doc.model_dump(mode="json"), sort_keys=False))
    tmp.replace(ws.decisions)
    return ans
