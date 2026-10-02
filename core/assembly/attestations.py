"""Attestations: persisted evidence about exact artifact fingerprints.

An attestation records that a validator (identity + request) examined the
artifacts with the given content fingerprints and found ``facet`` in
``status``.  It is *evidence*, not molecular truth:

* it is valid only while every bound fingerprint still matches the current
  frontier (``coordinates``, ``topology``, ``topology_closure``) or, for any
  other role, the current content of the recorded file;
* it may only resolve a facet the physical files leave ``UNKNOWN`` — it never
  overrides a status the files themselves establish (no contradiction can be
  papered over);
* a stale attestation is kept on disk as history and simply not applied.

Derived attestations (propagated across a verified lineage edge by an
operation that does not invalidate the facet) say so explicitly:
``derived_from`` / ``via_operation`` / ``source_input_hash`` /
``target_output_hash``.  They are never presented as if the validator had run
on the new artifact.

This module only *reads*; ``core.assembly_execution`` writes.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Optional

from pydantic import BaseModel, Field

from core.assembly.models import Evidence, FacetStatus, MolecularState, Strength
from core.assembly.workspace import WorkspaceLayout
from core.provenance import sha256_file

ATTESTATION_SCHEMA = "simforge-attestation/0.1"
FRONTIER_ROLES = ("coordinates", "topology", "topology_closure")
#: statuses an attestation may assert (UNKNOWN / NOT_APPLICABLE are not findings)
ATTESTABLE = (FacetStatus.SATISFIED, FacetStatus.INCONSISTENT, FacetStatus.ABSENT)


class BoundFingerprint(BaseModel):
    role: str                                   # coordinates | topology | topology_closure | mdp | ...
    sha256: str
    path: Optional[str] = None                  # root-relative; required for non-frontier roles


class Attestation(BaseModel):
    schema_version: str = ATTESTATION_SCHEMA
    facet: str
    status: FacetStatus
    inputs: list[BoundFingerprint]
    validator: str                              # algorithm identity, e.g. "core.membrane_ops.classify/core_exterior-2.0"
    validator_version: str = ""
    request: dict[str, Any] = Field(default_factory=dict)
    summary: dict[str, Any] = Field(default_factory=dict)
    created_at: str = ""
    run_id: Optional[str] = None
    derived_from: Optional[str] = None          # id of the source attestation
    via_operation: Optional[str] = None
    source_input_hash: Optional[str] = None
    target_output_hash: Optional[str] = None

    @property
    def id(self) -> str:
        """Content id: everything except creation time / run id (same finding -> same id)."""
        doc = self.model_dump(mode="json", exclude={"created_at", "run_id"})
        return hashlib.sha256(json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()).hexdigest()

    def bound(self, role: str) -> Optional[BoundFingerprint]:
        for b in self.inputs:
            if b.role == role:
                return b
        return None


class AttestationVerdict(BaseModel):
    id: str
    facet: str
    status: str
    file: str
    applied: bool = False
    valid: bool = False
    reason: str = ""


def read_attestations(layout: WorkspaceLayout) -> tuple[list[tuple[Attestation, Path]], list[str]]:
    out: list[tuple[Attestation, Path]] = []
    warnings: list[str] = []
    d = layout.attestations
    if not d.is_dir():
        return out, warnings
    for p in sorted(d.glob("*.json")):
        try:
            att = Attestation.model_validate_json(p.read_text())
        except (OSError, ValueError) as exc:
            warnings.append(f"unreadable attestation {layout.rel(p)}: {exc}")
            continue
        if att.schema_version != ATTESTATION_SCHEMA:
            warnings.append(f"attestation {layout.rel(p)}: unsupported schema {att.schema_version}")
            continue
        out.append((att, p))
    return out, warnings


def validity(att: Attestation, frontier: dict[str, Optional[str]], root: Path, target=None,
             environment: Optional[dict] = None) -> tuple[bool, str]:
    """Is ``att`` evidence about the *current* frontier (and the current target)?"""
    if att.status not in ATTESTABLE:
        return False, f"status {att.status.value} is not an attestable finding"
    if not att.bound("coordinates"):
        return False, "not bound to frontier coordinates"
    for b in att.inputs:
        if b.role in FRONTIER_ROLES:
            cur = frontier.get(b.role)
            if cur is None:
                return False, f"frontier has no {b.role}"
            if cur != b.sha256:
                return False, f"stale: {b.role} changed"
        else:
            if not b.path:
                return False, f"{b.role}: no recorded path"
            cur = sha256_file(Path(root) / b.path)
            if cur != b.sha256:
                return False, f"stale: {b.role} {b.path} " + ("missing" if cur is None else "changed")
    tool = att.request.get("gromacs_version")
    if tool is not None:
        current = (environment or {}).get("gromacs_version")
        if current is None:
            return False, "attested with GROMACS; the current GROMACS version is unknown"
        if current != tool:
            return False, f"stale: attested with GROMACS {tool}, current {current}"
    if target is not None:
        for k, v in target.attestation_requirements(att.facet).items():
            if att.request.get(k) != v:
                return False, f"request.{k} does not match the assembly target"
        if att.facet == "preflight" and target.preflight.mdp:
            m = att.bound("mdp")
            want = sha256_file(Path(root) / target.preflight.mdp)
            if m is None or want is None or m.sha256 != want:
                return False, "preflight was not attested with the target MDP"
    return True, ""


def apply_attestations(state: MolecularState, frontier: dict[str, Optional[str]], root: Path,
                       attestations: list[tuple[Attestation, Path]], target=None,
                       layout: Optional[WorkspaceLayout] = None,
                       environment: Optional[dict] = None) -> list[AttestationVerdict]:
    """Resolve UNKNOWN facets from valid attestations.  Physical status always wins.

    Several valid attestations of one facet that disagree are not resolved (the
    facet stays UNKNOWN, with the conflict reported)."""
    verdicts: list[AttestationVerdict] = []
    by_facet: dict[str, list[tuple[Attestation, AttestationVerdict]]] = {}
    for att, path in attestations:
        ok, why = validity(att, frontier, root, target, environment)
        v = AttestationVerdict(id=att.id, facet=att.facet, status=att.status.value,
                               file=layout.rel(path) if layout else str(path), valid=ok, reason=why)
        verdicts.append(v)
        if ok:
            by_facet.setdefault(att.facet, []).append((att, v))
    for facet, items in sorted(by_facet.items()):
        f = state.facets.get(facet)
        if f is None:
            for _, v in items:
                v.reason = "facet not part of this state"
            continue
        if f.status != FacetStatus.UNKNOWN:
            for _, v in items:
                v.reason = (f"not applied: physical evidence already establishes {f.status.value} "
                            "(attestations never override files)")
            continue
        statuses = {a.status for a, _ in items}
        if len(statuses) > 1:
            for _, v in items:
                v.reason = f"not applied: valid attestations disagree ({sorted(s.value for s in statuses)})"
            state.warnings.append(f"conflicting attestations for {facet}: {sorted(s.value for s in statuses)}")
            continue
        att, _ = sorted(items, key=lambda t: (t[0].derived_from is not None, t[1].id))[0]
        for a, v in items:
            v.applied = True
            v.reason = "applied"
        kind = "derived_attestation" if att.derived_from else "attestation"
        detail = (f"{att.validator}: {att.status.value}"
                  + (f" (derived from {att.derived_from[:12]} via {att.via_operation})" if att.derived_from else ""))
        f.status = att.status
        f.detail = f"attested — {detail}" + (f"; {f.detail}" if f.detail else "")
        f.evidence.append(Evidence(kind=kind, detail=detail,
                                   strength=Strength.STRONG if att.derived_from else Strength.DECISIVE,
                                   sources=[att.id[:12]], value=att.summary or None))
    return verdicts
