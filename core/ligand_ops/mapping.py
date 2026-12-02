"""Build and verify the S1 -> S3 mapping contract.

``mapping_from_manifest`` turns an S1 ``ligand_pose_parameterization``
relationship into a ``LigandMapping`` bound to the exact source fingerprints.
``stale_bindings`` re-fingerprints the sources with the same function S1 used;
any difference means the mapping no longer describes the files and S3 refuses.
"""
from __future__ import annotations

from pathlib import Path

from analysis.campaign.fingerprint import fingerprint_file
from core.assembly.models import AssemblyManifest, Tier, tier_rank
from core.ligand_ops.models import ArtifactBinding, LigandMapping


class MappingError(ValueError):
    pass


def _binding(manifest: AssemblyManifest, artifact_id: str) -> ArtifactBinding:
    for a in manifest.artifacts:
        if a.id == artifact_id:
            return ArtifactBinding(path=str(Path(manifest.root) / a.path), digest=a.sha256, mode=a.fingerprint_mode)
    raise MappingError(f"artifact {artifact_id} not in manifest")


def mapping_from_manifest(manifest: AssemblyManifest, relationship_id: str) -> LigandMapping:
    rel = next((r for r in manifest.relationships if r.id == relationship_id), None)
    if rel is None or rel.kind != "ligand_pose_parameterization":
        raise MappingError(f"no ligand_pose_parameterization relationship {relationship_id!r}")
    d = rel.details
    geo = d["parameterization"].get("geometry_artifact")
    if not geo:
        raise MappingError("the relationship has no parameterized geometry artifact")
    decision = None
    for dec in manifest.decisions:
        if dec.resolved_key == relationship_id:
            decision = dec.id
    return LigandMapping(
        pose=_binding(manifest, d["pose"]["coordinates"]),
        pose_resname=d["pose"]["resname"], pose_resnum=d["pose"]["resnum"],
        pose_atom_range=tuple(d["pose"]["atom_range"]),
        parameterization_topology=_binding(manifest, d["parameterization"]["artifact"]),
        parameterization_geometry=_binding(manifest, geo),
        moleculetype=d["parameterization"]["moleculetype"],
        reference_to_pose={int(k) - 1: int(v) - 1 for k, v in d["mapping_reference_to_pose"].items()},
        method=d["method"], confidence=rel.classification.tier.value, decision=decision)


def stale_bindings(mapping: LigandMapping, *, pose: Path, topology: Path, geometry: Path) -> list[str]:
    out = []
    for role, binding, path in (("pose", mapping.pose, pose),
                                ("parameterization_topology", mapping.parameterization_topology, topology),
                                ("parameterization_geometry", mapping.parameterization_geometry, geometry)):
        p = Path(path)
        if not p.is_file():
            out.append(f"{role}: {p} not found")
            continue
        fp = fingerprint_file(p, strong=binding.mode == "strong")
        if fp.digest != binding.digest:
            out.append(f"{role}: {p.name} changed since the mapping was resolved (stale mapping)")
    return out


def confidence_ok(mapping: LigandMapping) -> bool:
    """HIGH/CERTAIN, or a lower tier explicitly resolved by a user decision."""
    try:
        tier = Tier(mapping.confidence)
    except ValueError:
        return False
    return tier_rank(tier) >= tier_rank(Tier.HIGH) or mapping.decision is not None
