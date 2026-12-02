"""Content fingerprints of the active frontier and the semantic state fingerprint.

The state fingerprint identifies *what the system is*, never *when or where it
was observed*: it hashes content digests, facet statuses, valid attestation ids,
resolved decisions and the target hash — never paths, timestamps, mtimes,
journal offsets or presentation text.  The same physical/semantic state always
produces the same fingerprint.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Optional

from core.assembly.models import MolecularState
from core.provenance import sha256_file

STATE_FP_SCHEMA = "simforge-assembly-state/0.1"


def full_sha(record, abspath: Path) -> str:
    """Full-content sha256 (discovery uses a fast, mtime-bound digest for files > 64 MiB)."""
    if record.fingerprint_mode == "strong":
        return record.sha256
    return sha256_file(abspath) or ""


def closure_digest(files_read: list[str]) -> Optional[str]:
    """Ordered content digest of a topology and every file it includes."""
    h = hashlib.sha256()
    for f in files_read:
        s = sha256_file(f)
        if s is None:
            return None
        h.update(s.encode() + b"\n")
    return h.hexdigest()


def frontier_fingerprints(res) -> dict[str, Optional[str]]:
    """``coordinates`` / ``topology`` content digests and the topology ``closure`` digest."""
    out: dict[str, Optional[str]] = {"coordinates": None, "coordinates_path": None, "topology": None,
                                     "topology_path": None, "topology_closure": None}
    fr = res.frontier
    if fr.coordinates:
        a = res.discovery.by_id(fr.coordinates)
        out["coordinates"], out["coordinates_path"] = full_sha(a.record, a.abspath), a.record.path
    if fr.topology:
        a = res.discovery.by_id(fr.topology)
        out["topology"], out["topology_path"] = full_sha(a.record, a.abspath), a.record.path
        topo = res.frontier_topology
        if topo is not None and not topo.missing_includes:
            out["topology_closure"] = closure_digest(topo.files_read)
    return out


def state_fingerprint(state: MolecularState, frontier: dict[str, Optional[str]], *,
                      attestations: list[str], decisions: dict[str, str], target_hash: str,
                      relationships: Optional[list[str]] = None,
                      pending_decisions: Optional[list[str]] = None) -> tuple[str, dict[str, Any]]:
    payload = {
        "schema": STATE_FP_SCHEMA,
        "progress": state.progress.value,
        "facets": {k: f.status.value for k, f in sorted(state.facets.items())},
        "frontier": {k: frontier.get(k) for k in ("coordinates", "topology", "topology_closure")},
        "ligands": sorted([l.component_id, l.pose_kind, l.topology_covered, l.parameterization,
                           l.parameterization_molecule] for l in state.ligands),
        "relationships": sorted(relationships or []),
        "attestations": sorted(attestations),
        "decisions": dict(sorted(decisions.items())),
        "pending_decisions": sorted(pending_decisions or []),
        "target": target_hash,
    }
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode()).hexdigest(), payload
