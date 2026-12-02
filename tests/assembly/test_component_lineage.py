"""Component-source lineage (S5c, policy B): an identity-preserving verified descendant
supersedes its ancestor parameterization; anything less keeps the Decision.

Uses the toy toluene ligand (moleculetype ``TOL``) — nothing here is specific to MEUG/MUG.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from core.assembly.models import ArtifactStatus, FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.ligand_ops.parameterization import prepare_ligand_parameterization
from tests.assembly import _toy

S, U = FacetStatus.SATISFIED, FacetStatus.UNKNOWN


def _prepare(root: Path) -> tuple[Path, Path]:
    art = root / ".simforge/assembly/artifacts"
    art.mkdir(parents=True, exist_ok=True)
    itp, at = art / "tol-prepared.itp", art / "tol-prepared.atomtypes.itp"
    r = prepare_ligand_parameterization(root / "TOLitp", itp, at, forcefield_dir=root / "toyff.ff",
                                        reference_topologies=[root / "topol_Protein_chain_A.itp", root / "topol_DPP.itp"])
    assert r.status.value == "succeeded", (r.preconditions, r.checks)
    return itp, at


def observe(root):
    return reason(root, AssembleOptions(mode="execute"))


@pytest.fixture
def prepared(tmp_path):
    root = tmp_path / "p"
    _toy.build(root, ligand="pose")
    itp, at = _prepare(root)
    return root, itp, at


def _decision(o):
    return [d for d in o.manifest.decisions if d.id.startswith("ligand_parameterization:")]


def test_verified_identity_preserving_descendant_supersedes_its_ancestor(prepared):
    root, itp, at = prepared
    o = observe(root)
    assert not _decision(o) and o.plan.status == "ready"
    (lr,) = o.resolution.ligands
    assert o.resolution.record(lr.accepted_artifact).path.endswith("tol-prepared.itp")
    by = {a.path: a for a in o.manifest.artifacts}
    assert by["TOLitp"].status == ArtifactStatus.SUPERSEDED
    assert "identity-preserving" in by["TOLitp"].status_reason and "prepare_ligand_parameterization" in \
        by["TOLitp"].status_reason
    f = o.state.facets
    assert f["ligand_parameterization"].status == S and f["ligand_topology_normalized"].status == S
    assert f["atomtype_namespace"].status == S                       # judged WITH the companion's types
    assert "RESOLVE_ATOMTYPE_NAMESPACE" not in [x.operation for x in o.plan.operations]


def test_companion_is_resolved_through_provenance_not_by_name(prepared):
    root, itp, at = prepared
    # a same-named decoy in the root (different content; an identical copy would simply be
    # the same artifact by content and deduplicated)
    (root / "tol-prepared.atomtypes.itp").write_text(at.read_text() + "; decoy\n")
    o = observe(root)
    res = o.resolution
    (lr,) = res.ligands
    comp = res.companions[lr.accepted_artifact]
    assert res.record(comp).path == ".simforge/assembly/artifacts/tol-prepared.atomtypes.itp"
    by = {a.path: a for a in o.manifest.artifacts}
    assert "companion of" in by[".simforge/assembly/artifacts/tol-prepared.atomtypes.itp"].status_reason


def test_without_lineage_the_decision_remains(tmp_path):
    root = tmp_path / "p"
    _toy.build(root, ligand="pose")
    itp, at = _prepare(root)
    shutil.copy(itp, root / "tol-manual.itp")                         # same content, no provenance
    shutil.copy(at, root / "tol-manual.atomtypes.itp")
    shutil.rmtree(root / ".simforge")
    o = observe(root)
    assert _decision(o) and o.plan.status == "decision_required"


def test_an_edited_descendant_loses_lineage_and_the_decision_remains(prepared):
    root, itp, at = prepared
    itp.write_text(itp.read_text() + "; hand edit\n")
    o = observe(root)
    assert _decision(o)
    assert not [e for e in o.lineage.edges if e.verified and e.operation == "prepare_ligand_parameterization"]


def test_an_unrelated_third_candidate_keeps_the_decision(prepared):
    root, itp, at = prepared
    _toy.ligand_itp(root / "TOL_v2.itp", charge_shift=0.05)           # different charges, no lineage
    o = observe(root)
    (d,) = _decision(o)
    # condition 5 fails: no substitution at all -> raw, namespaced, v2 and "none" are all offered
    assert len(d.options) == 4 and not o.resolution.superseded_components
    assert {a.path: a for a in o.manifest.artifacts}["TOLitp"].status != ArtifactStatus.SUPERSEDED


@pytest.mark.parametrize("tamper", ["operation", "failed_check", "missing_check"])
def test_only_declared_identity_preserving_edges_with_passed_postchecks_supersede(prepared, tamper):
    root, itp, at = prepared
    sidecar = Path(str(itp) + ".provenance.json")
    doc = json.loads(sidecar.read_text())
    if tamper == "operation":
        doc["operation"] = "some_other_transformation"
    elif tamper == "failed_check":
        next(c for c in doc["checks"] if c["name"] == "charges_unchanged")["passed"] = False
    else:
        doc["checks"] = [c for c in doc["checks"] if c["name"] != "other_lines_byte_identical"]
    sidecar.write_text(json.dumps(doc))
    o = observe(root)
    assert _decision(o) and o.plan.status == "decision_required"


def test_superseded_raw_parameterization_is_not_a_frontier_or_component_choice(prepared):
    root, itp, at = prepared
    o = observe(root)
    assert o.resolution.superseded_components and all(
        o.resolution.record(a).path == "TOLitp" for a in o.resolution.superseded_components)


# ── parameterized-geometry recognition: exact accepted atom correspondence only ──

def _with_ligand(root: Path, seg) -> None:
    segs = _toy.protein_segs() + _toy.lipid_segs() + [seg]
    _toy.write_gro(root / "system.gro", segs, box=(6.0, 6.0, 12.0))


def test_complete_accepted_geometry_is_recognized(tmp_path):
    root = tmp_path / "full"
    _toy.build(root, ligand="pose", master=True)                     # master covers all but the ligand
    _with_ligand(root, _toy.ligand_full_seg(name="TOL"))              # all 15 atoms, itp order
    o = observe(root)
    assert o.state.facets["ligand_pose_geometry"].status == S
    assert o.state.ligands[0].pose_kind == "parameterized_geometry" and not o.state.ligands[0].topology_covered


@pytest.mark.parametrize("variant", ["partial", "reordered"])
def test_partial_or_reordered_geometry_is_not_complete(tmp_path, variant):
    root = tmp_path / variant
    _toy.build(root, ligand="pose", master=True)
    seg = _toy.ligand_full_seg(name="TOL")
    if variant == "partial":                                           # 3 hydrogens missing
        seg = _toy.Seg(seg.resname, seg.atoms[:-3], seg.xyz[:-3])
    else:                                                              # same atoms, different order
        order = list(range(len(seg.atoms)))
        order[0], order[1] = order[1], order[0]
        seg = _toy.Seg(seg.resname, [seg.atoms[i] for i in order], seg.xyz[order])
    _with_ligand(root, seg)
    o = observe(root)
    assert o.state.facets["ligand_pose_geometry"].status != S
    assert o.state.ligands[0].pose_kind == "coordinates_only"
