"""AssemblyTarget: predicate values, no invented protocol defaults, conditional readiness."""
from __future__ import annotations

import pytest
from pydantic import ValidationError

from core.assembly.models import FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget, BoxTarget, IonTarget, PreflightTarget, SolventTarget
from core.assembly_execution.evidence import make_attestation, write_attestation
from core.assembly_execution.workspace import Workspace
from core.assembly.attestations import BoundFingerprint
from core.provenance import sha256_file
from tests.assembly import _toy

S, A, I, U, NA = (FacetStatus.SATISFIED, FacetStatus.ABSENT, FacetStatus.INCONSISTENT,
                  FacetStatus.UNKNOWN, FacetStatus.NOT_APPLICABLE)


def facets(root, target=None):
    return reason(root, AssembleOptions(mode="execute", target=target)).state.facets


def test_defaults_invent_no_protocol_values():
    t = AssemblyTarget()
    assert t.box.mode == "preserve" and t.box.padding_nm is None and t.box.vectors_nm is None
    assert t.box.cutoff_nm is None
    assert t.ions.concentration_M is None and t.ions.seed is None and t.ions.cation is None and t.ions.anion is None
    assert t.solvent.water_model is None and t.preflight.mdp is None and t.forcefield is None


def test_target_is_not_a_workflow(tmp_path):
    p = tmp_path / "t.yaml"
    p.write_text("steps:\n  - solvate\n")
    with pytest.raises(ValidationError):
        AssemblyTarget.from_file(p)
    with pytest.raises(ValidationError):
        BoxTarget(mode="fixed")
    p.write_text("box: {mode: fixed, vectors_nm: [19.2, 19.2, 10.0]}\nions: {concentration_M: 0.15, seed: 7}\n")
    t = AssemblyTarget.from_file(p)
    assert t.box.vectors_nm == (19.2, 19.2, 10.0) and t.target_hash() == AssemblyTarget.from_file(p).target_hash()


def test_neutral_system_without_salt_is_ionically_ready_only_when_explicit(tmp_path):
    root = tmp_path / "neutral"
    _toy.build(root, ligand=None, ligand_param=False, protein="gro_itp", membrane=True, water=20, master=True)
    top = root / "topol_Protein_chain_A.itp"                        # make the toy protein neutral
    top.write_text(top.read_text().replace("    1.0000 ", "    0.0000 "))
    assert facets(root)["ions"].status == A                          # concentration unspecified
    assert facets(root, AssemblyTarget(ions=IonTarget(concentration_M=0.0)))["ions"].status == S


def test_membrane_box_does_not_assume_lateral_padding(tmp_path):
    root = tmp_path / "memb"
    _toy.build(root, ligand="integrated", water=0, master=True)
    f = facets(root, AssemblyTarget(box=BoxTarget(mode="padding", padding_nm=1.0)))
    assert f["box_valid"].status == S and "membrane normal axis" in f["box_valid"].detail


def test_fixed_target_box(tmp_path):
    root = tmp_path / "box"
    _toy.build(root, ligand="integrated", water=20, master=True, membrane=False)
    assert facets(root, AssemblyTarget(box=BoxTarget(mode="fixed", vectors_nm=(6.0, 6.0, 12.0))))["box_valid"].status == S
    f = facets(root, AssemblyTarget(box=BoxTarget(mode="fixed", vectors_nm=(19.2, 19.2, 12.0))))
    assert f["box_valid"].status == I and "differs from the target box" in f["box_valid"].detail


def test_no_explicit_solvent_makes_solvent_predicates_not_applicable(tmp_path):
    root = tmp_path / "vac"
    _toy.build(root, ligand="integrated", water=0, master=True)
    f = facets(root, AssemblyTarget(solvent=SolventTarget(mode="none")))
    assert f["solvent"].status == NA and f["ions"].status == NA and f["membrane_core_water"].status == NA
    assert facets(root)["solvent"].status == A


def test_membrane_and_ligand_predicates_are_conditional(tmp_path):
    root = tmp_path / "plain"
    _toy.build(root, ligand=None, ligand_param=False, membrane=False, water=20, master=True)
    f = facets(root)
    assert f["membrane_topology"].status == NA and f["membrane_core_water"].status == NA
    assert all(f[k].status == NA for k in ("ligand_parameterization", "ligand_topology_normalized",
                                           "ligand_parameterized_pose", "ligand_pose_geometry"))


def test_preflight_is_tied_to_the_target_mdp(tmp_path):
    root = tmp_path / "pre"
    _toy.build(root, ligand="integrated", water=20, ions=(0, 1), master=True, membrane=False)
    (root / "em.mdp").write_text("integrator = steep\n")
    (root / "other.mdp").write_text("integrator = md\n")
    o = reason(root, AssembleOptions(mode="execute"))
    ws = Workspace(root)
    ws.create()
    mdp = BoundFingerprint(role="mdp", sha256=sha256_file(root / "em.mdp"), path="em.mdp")
    write_attestation(ws, make_attestation(o.frontier, "preflight", S, validator="grompp/fake", extra=[mdp]))
    assert facets(root, AssemblyTarget(preflight=PreflightTarget(mdp="em.mdp")))["preflight"].status == S
    assert facets(root, AssemblyTarget(preflight=PreflightTarget(mdp="other.mdp")))["preflight"].status == U
    (root / "em.mdp").write_text("integrator = steep\nnsteps = 10\n")    # the attested MDP changed
    assert facets(root)["preflight"].status == U


# ── legacy planning defaults are labelled, never presented as a choice ──────

def test_dry_run_labels_legacy_planning_defaults(tmp_path):
    root = tmp_path / "legacy"
    _toy.build(root, ligand="integrated", water=0, master=True, membrane=False)
    m = reason(root, AssembleOptions()).manifest
    p = m.desired_state["parameters"]
    assert m.target_source == "legacy_planning_defaults" and m.target is None
    assert p["ion_concentration_M"] == 0.15
    assert set(p["parameter_sources"].values()) == {"legacy_planning_default"}
    m = reason(root, AssembleOptions(cutoff_nm=1.0)).manifest
    assert m.desired_state["parameters"]["parameter_sources"]["cutoff_nm"] == "explicit_flag"
    assert m.desired_state["parameters"]["parameter_sources"]["ion_concentration_M"] == "legacy_planning_default"
    m = reason(root, AssembleOptions(target=AssemblyTarget())).manifest
    assert m.target_source == "assembly_target" and m.desired_state["parameters"]["ion_concentration_M"] is None
    m = reason(root, AssembleOptions(mode="execute")).manifest
    assert m.target_source == "execute_unspecified"
    assert m.desired_state["parameters"]["ion_concentration_M"] is None
    assert m.target["ions"]["concentration_M"] is None


def test_dry_run_rendering_marks_legacy_defaults(tmp_path):
    from typer.testing import CliRunner
    from cli import cli
    root = tmp_path / "legacy"
    _toy.build(root, ligand="integrated", water=0, master=True, membrane=False)
    out = CliRunner().invoke(cli, ["assemble", str(root), "--dry-run"]).output
    assert "legacy planning default" in out and "not a user choice" in out
    out = CliRunner().invoke(cli, ["assemble", str(root), "--dry-run", "--ion-concentration", "0.1"]).output
    assert "ion_concentration_M = 0.1 (explicit flag)" in out
