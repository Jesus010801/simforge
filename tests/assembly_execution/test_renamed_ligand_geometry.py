"""A generic LigParGen component (UNK) renamed by NORMALIZE keeps its parameterized geometry.

The geometry file still says UNK; the association must follow the verified identity-preserving
lineage of the normalized topology, never a guess."""
from __future__ import annotations

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly_execution.models import StopReason
from tests.assembly import _toy
from tests.assembly_execution.conftest import user_files
from tests.assembly_execution.test_ligand_bindings import TARGET, ops, results, run, started

NAMED = {**TARGET, "ligand": {"moleculetype_name": "TOLU"}}


@pytest.fixture
def unk(tmp_path):
    root = tmp_path / "unk"
    _toy.build(root, ligand="pose")                    # TOLU pose, rotated
    _toy.ligand_itp(root / "TOLitp", name="UNK")
    _toy.ligand_param_gro(root / "TOL_ligpargen.gro", name="UNK")
    return root


def observe(root, **kw):
    return reason(root, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate(NAMED), **kw))


def _other_geometry(root, name, shift=1.0, resname="UNK"):
    names, _, xyz, _ = _toy.toluene_geometry()
    _toy.write_gro(root / name, [_toy.Seg(resname, names, xyz @ _toy.rotation(3).T + 3.0 + shift)], box=(6.0, 6.0, 6.0))


def test_pose_transfer_succeeds_after_unk_is_renamed(unk):
    before = user_files(unk)
    pose = read_gro(unk / "system.gro")
    r = run(unk, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert ops(r)[:3] == ["NORMALIZE_LIGAND_PARAMETERIZATION", "TRANSFER_LIGAND_POSE", "ASSEMBLE_TOPOLOGY"]
    pl = results(r)["TRANSFER_LIGAND_POSE"]
    assert pl["transfer"]["decision"] == "rigid_transfer" and pl["transfer"]["heavy_atoms_mapped"] == 7
    assert (pl["ligand_atoms_before"], pl["ligand_atoms_after"], pl["hydrogens_transferred"]) == (7, 15, 8)
    assert not r.decisions and user_files(unk) == before
    (placed,) = (unk / ".simforge/assembly/artifacts").glob("place-ligand-*.gro")
    out = read_gro(placed)
    lig = [i for i, n in enumerate(out.resname) if n == "TOLU"]
    old = pose.coords[[i for i, n in enumerate(pose.resname) if n == "TOLU"]]
    d = np.linalg.norm(out.coords[lig][:, None] - old[None], axis=-1).min(0)
    assert len(lig) == 15 and d.max() <= 0.002                      # every pose heavy atom reproduced


def test_association_names_the_lineage_it_follows(unk):
    run(unk, t=NAMED, max_operations=1)
    o = observe(unk)
    (lr,) = o.resolution.ligands
    assert lr.accepted_moleculetype.name == "TOLU"
    rel = next(r for r in o.manifest.relationships if r.id == lr.accepted)
    geo = rel.details["parameterization"]["geometry_artifact"]
    assert o.resolution.record(geo).path == "TOL_ligpargen.gro"
    ev = [r for r in o.manifest.relationships if r.kind == "parameterization_geometry" and r.object.startswith("TOLU ")]
    assert "'UNK'" in ev[0].classification.evidence[0].detail and "identity-preserving" in \
        ev[0].classification.evidence[0].detail
    assert o.plan.status == "ready"


def test_modified_descendant_loses_the_association(unk):
    run(unk, t=NAMED, max_operations=1)
    (itp,) = [p for p in (unk / ".simforge/assembly/artifacts").glob("ligand-parameterization-*.itp")
              if "atomtypes" not in p.name]
    itp.write_text(itp.read_text() + "; edited\n")
    (unk / "TOLitp").unlink()                           # only the unverifiable TOLU definition is left
    o = observe(unk)
    assert o.plan.status == "blocked" and any("no usable coordinate file carries" in b for b in o.plan.blocking_reasons)


def test_atom_correspondence_is_still_checked(unk):
    geo = unk / "TOL_ligpargen.gro"
    lines = geo.read_text().splitlines()
    lines[2], lines[3] = lines[2][:10] + lines[3][10:15] + lines[2][15:], lines[3][:10] + lines[2][10:15] + lines[3][15:]
    geo.write_text("\n".join(lines) + "\n")             # atom order no longer the topology's
    r = run(unk, t=NAMED)
    assert r.stop_reason == StopReason.BLOCKED and "no usable coordinate file carries" in r.message
    assert r.operations_executed == 0


@pytest.mark.parametrize("resname", ["UNK", "TOLU"])
def test_several_geometries_are_a_decision_before_and_after_renaming(unk, resname):
    if resname == "UNK":
        _other_geometry(unk, "second.gro")
        r = run(unk, t=NAMED)
        assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed == 0
    else:                                               # appears after normalization
        run(unk, t=NAMED, max_operations=1)
        _other_geometry(unk, "second.gro", resname="TOLU")
        r = run(unk, t=NAMED)
        assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed == 0
    (d,) = [d for d in r.decisions if d["id"].startswith("ligand_geometry:")]
    assert {o["label"] for o in d["options"]} == {"TOL_ligpargen.gro", "second.gro"}
    assert not started(unk, "TRANSFER_LIGAND_POSE")
    key = next(o["key"] for o in d["options"] if o["label"] == "TOL_ligpargen.gro")
    r2 = run(unk, t=NAMED, decide={d["id"]: key})
    assert r2.stop_reason == StopReason.CONVERGED, (r2.message, r2.failure)


def test_equal_copies_of_one_geometry_are_not_ambiguous(unk):
    geo = (unk / "TOL_ligpargen.gro").read_text().splitlines()
    (unk / "copy.gro").write_text("\n".join(["same coordinates, other title"] + geo[1:]) + "\n")
    assert observe(unk).plan.status == "ready"


# ── the geometry belongs to the selected topology, not to a name ────────────

def _same_names_other_molecule(root, name, resname="UNK"):
    """Identical residue/atom names and heavy atoms, hydrogens on other atoms."""
    names, el, xyz, _ = _toy.toluene_geometry()
    h = [i for i, e in enumerate(el) if e == "H"]
    xyz = xyz.copy()
    xyz[h] = xyz[h[::-1]]
    _toy.write_gro(root / name, [_toy.Seg(resname, names, xyz + 3.0)], box=(6.0, 6.0, 6.0))


def test_geometry_of_another_unk_is_never_bound(unk):
    _same_names_other_molecule(unk, "TOL_ligpargen.gro")
    r = run(unk, t=NAMED)
    assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed == 0
    (d,) = r.decisions
    assert d["id"].startswith("ligand_parameterization:") and "do not exist in its coordinates" in d["context"]
    key = next(o["key"] for o in d["options"] if o["key"] != "none")
    r2 = run(unk, t=NAMED, decide={d["id"]: key})         # accepting the topology does not accept that geometry
    assert r2.stop_reason == StopReason.BLOCKED and "no usable coordinate file" in r2.message
    assert not started(unk, "TRANSFER_LIGAND_POSE")


@pytest.mark.parametrize("other", ["a_other.gro", "z_other.gro"])
def test_bonds_select_the_geometry_of_the_selected_topology(unk, other):
    _same_names_other_molecule(unk, other)
    r = run(unk, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    (lr,) = [x for x in r.iterations if x.operation == "TRANSFER_LIGAND_POSE"]
    assert "TOL_ligpargen.gro" in str(lr.outcome.result["inputs"])


def test_two_unk_topologies_keep_their_own_geometries(unk):
    from tests.assembly_execution import test_requested_small_ligand as small
    small.parameters(unk, name="UNK")                    # lig.itp / lig.gro: another UNK (1-propanol)
    r = run(unk, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert "TOL_ligpargen.gro" in str(results(r)["TRANSFER_LIGAND_POSE"]["inputs"])


def test_place_ligand_itself_refuses_a_geometry_that_lacks_the_bonds(unk):
    from core.ligand_ops.mapping import mapping_from_manifest
    from core.ligand_ops.pose import place_ligand
    from analysis.campaign.fingerprint import fingerprint_file
    o = observe(unk)
    (lr,) = o.resolution.ligands
    m = mapping_from_manifest(o.manifest, lr.accepted)
    _same_names_other_molecule(unk, "wrong.gro")
    wrong = m.parameterization_geometry.model_copy(update={"path": str(unk / "wrong.gro"),
                                                           "digest": fingerprint_file(unk / "wrong.gro").digest})
    r = place_ligand(unk / "system.gro", unk / "wrong.gro", unk / "TOLitp",
                     m.model_copy(update={"parameterization_geometry": wrong}), unk / "out.gro")
    assert r.status.value == "precondition_failed" and "do not exist" in r.preconditions[0].message
    assert not (unk / "out.gro").exists()


# ── when ligand_geometry is asked, and what the answer does ─────────────────

@pytest.mark.parametrize("pick", ["TOL_ligpargen.gro", "conformer.gro"])
def test_the_answer_selects_the_geometry_that_is_placed(unk, pick):
    names, el, xyz, _ = _toy.toluene_geometry()
    conf = xyz.copy()                                    # methyl rotated by 30 degrees about C00-C06 (x axis)
    a, c6 = np.radians(30), xyz[6]
    R = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
    conf[-3:] = (conf[-3:] - c6) @ R.T + c6
    _toy.write_gro(unk / "conformer.gro", [_toy.Seg("UNK", names, conf + 3.0)], box=(6.0, 6.0, 6.0))
    r = run(unk, t=NAMED)
    (d,) = r.decisions
    assert d["id"] == "ligand_geometry:TOLU17"
    r = run(unk, t=NAMED, decide={d["id"]: next(o["key"] for o in d["options"] if o["label"] == pick)})
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    (placed,) = (unk / ".simforge/assembly/artifacts").glob("place-ligand-*.gro")
    out = read_gro(placed)
    lig = out.coords[[i for i, n in enumerate(out.resname) if n == "TOLU"]]
    ref = {"TOL_ligpargen.gro": xyz, "conformer.gro": conf}

    def internal(x):
        return np.linalg.norm(x[:, None] - x[None], axis=-1)
    err = {k: np.abs(internal(lig) - internal(v)).max() for k, v in ref.items()}
    assert err[pick] < 0.003 < 0.02 < max(err.values())


def test_no_geometry_question_while_the_parameterization_is_undecided_or_rejected(tmp_path):
    root = tmp_path / "w"
    _toy.build(root, ligand="wrong")
    _other_geometry(root, "second.gro", resname="TOL")
    t = AssemblyTarget.model_validate(TARGET)
    for decisions in ({}, {"ligand_parameterization:HEPT17": "none"}):
        o = reason(root, AssembleOptions(target=t, decisions=decisions))
        assert [d.id for d in o.manifest.decisions] == ["ligand_parameterization:HEPT17"]


@pytest.mark.parametrize("kind", ["integrated", "complete"])
def test_no_geometry_question_when_no_geometry_is_needed(tmp_path, kind):
    root = tmp_path / kind
    _toy.build(root, ligand="integrated", master=kind == "integrated")
    _toy.ligand_param_gro(root / "one.gro")
    _other_geometry(root, "two.gro", resname="TOL")
    o = reason(root, AssembleOptions(target=AssemblyTarget.model_validate(TARGET)))
    assert not [d for d in o.manifest.decisions if d.id.startswith("ligand_geometry")]
    assert o.plan.status == "ready", o.plan.blocking_reasons
