"""End-to-end reasoning on synthetic projects: discovery -> state -> plan.

Plans are checked semantically (which operations, which order relations),
never by a hard-coded operation count.
"""
from __future__ import annotations

import shutil

import pytest

from core.assembly.models import ArtifactStatus, FacetStatus, Progress, Tier
from core.assembly.pipeline import AssembleOptions, reason
from tests.assembly import _toy

S, A, U, NA = FacetStatus.SATISFIED, FacetStatus.ABSENT, FacetStatus.UNKNOWN, FacetStatus.NOT_APPLICABLE


def run(root, **opts):
    return reason(root, AssembleOptions(**opts)).manifest


def ops(m):
    return [o.operation for o in m.plan.operations]


def before(seq, a, b):
    return seq.index(a) < seq.index(b)


# ── partially assembled: protein + membrane + coordinate-only ligand ────────

def test_pose_plus_external_parameterization(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    m = run(tmp_path)
    st = m.initial_state
    assert st.progress == Progress.PARTIALLY_ASSEMBLED
    assert st.facets["protein_topology"].status == S
    assert st.facets["membrane_topology"].status == S
    lig = st.ligands[0]
    assert (lig.residue_name, lig.heavy_atoms, lig.hydrogens, lig.pose_kind) == ("TOLU", 7, 0, "coordinates_only")
    rel = [r for r in m.relationships if r.kind == "ligand_pose_parameterization"]
    assert len(rel) == 1
    assert rel[0].classification.tier in (Tier.HIGH, Tier.CERTAIN)
    assert rel[0].details["method"] == "graph_isomorphism"
    assert rel[0].details["pose_heavy_atoms"] == rel[0].details["reference_heavy_atoms"] == 7
    # extension-less LigParGen ITP was found by content
    itp = [a for a in m.artifacts if a.path == "TOLitp"][0]
    assert itp.format == "itp" and itp.role.label == "small_molecule_parameterization"
    # collisions with the force field are detected
    assert st.facets["atomtype_namespace"].status == A
    assert "opls_800" in st.facets["atomtype_namespace"].detail

    seq = ops(m)
    assert m.plan.status == "ready"
    for required in ("NORMALIZE_LIGAND_PARAMETERIZATION", "TRANSFER_LIGAND_POSE", "REPLACE_LIGAND_COORDINATES",
                     "RESOLVE_ATOMTYPE_NAMESPACE", "ASSEMBLE_TOPOLOGY", "VALIDATE_TOPOLOGY", "SOLVATE",
                     "CLEAN_MEMBRANE_CORE_WATER", "SYNCHRONIZE_TOPOLOGY", "ADD_IONS", "GROMPP_PREFLIGHT"):
        assert required in seq, required
    assert "GENERATE_PROTEIN_TOPOLOGY" not in seq and "PARAMETERIZE_LIGAND" not in seq
    assert before(seq, "TRANSFER_LIGAND_POSE", "REPLACE_LIGAND_COORDINATES")
    assert before(seq, "ASSEMBLE_TOPOLOGY", "VALIDATE_TOPOLOGY")
    assert before(seq, "SOLVATE", "CLEAN_MEMBRANE_CORE_WATER")
    assert before(seq, "CLEAN_MEMBRANE_CORE_WATER", "SYNCHRONIZE_TOPOLOGY")
    assert before(seq, "SYNCHRONIZE_TOPOLOGY", "ADD_IONS")
    assert seq[-1] == "GROMPP_PREFLIGHT"
    skipped = {s.operation: s.reason for s in m.plan.skipped}
    assert skipped["GENERATE_PROTEIN_TOPOLOGY"].startswith("already satisfied")


def test_no_membrane_means_no_core_water_operations(tmp_path):
    _toy.build(tmp_path, ligand="pose", membrane=False)
    m = run(tmp_path)
    assert m.initial_state.facets["membrane_core_water"].status == NA
    seq = ops(m)
    assert "CLEAN_MEMBRANE_CORE_WATER" not in seq and "SYNCHRONIZE_TOPOLOGY" not in seq
    assert "SOLVATE" in seq and "ADD_IONS" in seq


def test_missing_parameterization_needs_external_step(tmp_path):
    _toy.build(tmp_path, ligand="pose", ligand_param=False)
    m = run(tmp_path)
    assert m.initial_state.facets["ligand_parameterization"].status == A
    assert "PARAMETERIZE_LIGAND" in ops(m)
    assert m.plan.status == "blocked"
    assert any("external" in r for r in m.plan.blocking_reasons)


# ── PDB-only / mixed formats ────────────────────────────────────────────────

def test_pdb_only_protein(tmp_path):
    _toy.build(tmp_path, protein="pdb", membrane=False, ligand=None, ligand_param=False)
    m = run(tmp_path)
    st = m.initial_state
    assert st.progress == Progress.INPUTS
    assert st.facets["protein_topology"].status == A
    assert st.facets["box_valid"].status == A          # no CRYST1
    seq = ops(m)
    assert seq[0] == "GENERATE_PROTEIN_TOPOLOGY" or before(seq, "GENERATE_PROTEIN_TOPOLOGY", "ASSEMBLE_TOPOLOGY")
    assert "NORMALIZE_BOX" in seq and "SOLVATE" in seq
    assert "CLEAN_MEMBRANE_CORE_WATER" not in seq


def test_mixed_formats_pdb_protein_and_gro_ligand(tmp_path):
    _toy.build(tmp_path, protein="pdb", membrane=False, ligand=None, ligand_param=True)
    m = run(tmp_path)
    fr = m.initial_state.frontier
    paths = {a.id: a.path for a in m.artifacts}
    assert paths[fr.coordinates] == "protein.pdb"         # scaffold, not the small molecule
    lig_gro = [a for a in m.artifacts if a.path == "TOL_ligpargen.gro"][0]
    assert lig_gro.status == ArtifactStatus.COMPONENT_SOURCE


# ── already solvated / ionized / started ────────────────────────────────────

def test_already_solvated_membrane_system(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, master=True)
    m = run(tmp_path)
    st = m.initial_state
    assert st.progress == Progress.SOLVATED
    assert st.facets["topology_synchronized"].status == S
    assert st.facets["membrane_core_water"].status == U        # unknown, not absent
    seq = ops(m)
    assert "SOLVATE" not in seq
    assert "VALIDATE_MEMBRANE_CORE_WATER" in seq and "CLEAN_MEMBRANE_CORE_WATER" not in seq
    assert "ADD_IONS" in seq


def test_already_ionized_needs_only_validation(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, ions=(0, 1), master=True, membrane=False)
    m = run(tmp_path)
    st = m.initial_state
    assert st.progress == Progress.IONIZED
    assert abs(st.net_charge) < 1e-3 and st.net_charge != 0      # rounded charges reported, not altered
    assert m.plan.assembly_operations == []
    assert [o.operation for o in m.plan.validation_operations] == ["GROMPP_PREFLIGHT"]


def test_ionized_but_charged_is_a_decision_not_a_rebuild(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, ions=(1, 0), master=True, membrane=False)
    m = run(tmp_path)
    assert m.initial_state.facets["ions"].status == FacetStatus.INCONSISTENT
    assert "ADD_IONS" not in ops(m)
    assert m.plan.status == "blocked"


def test_stale_solvent_count_is_repaired_by_sync(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, master=True, membrane=False)
    top = tmp_path / "topol.top"
    top.write_text(top.read_text().replace("SOL             20", "SOL             25"))
    m = run(tmp_path)
    assert m.initial_state.facets["topology_synchronized"].status == FacetStatus.INCONSISTENT
    seq = ops(m)
    assert "SYNCHRONIZE_TOPOLOGY" in seq and "SOLVATE" not in seq and "ASSEMBLE_TOPOLOGY" not in seq


def test_simulation_started_means_zero_operations(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, ions=(0, 1), master=True, simulation=True)
    m = run(tmp_path)
    st = m.initial_state
    assert st.progress == Progress.SIMULATION_STARTED
    assert m.plan.operations == [] and m.plan.status == "nothing_to_do"
    paths = {a.path: a for a in m.artifacts}
    assert paths["md.gro"].status == ArtifactStatus.SIMULATION_PRODUCT
    assert paths["system.gro"].status == ArtifactStatus.ACTIVE
    assert any(e.kind == "mdrun_log" for e in st.progress_evidence)


def test_frontier_prefers_most_advanced_and_records_history(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, ions=(0, 1), master=True, coord_name="ionized.gro")
    shutil.copy(tmp_path / "ionized.gro", tmp_path / "keep.gro")
    _toy.build(tmp_path / "x", ligand="pose")
    shutil.copy(tmp_path / "x" / "system.gro", tmp_path / "early_pose.gro")
    shutil.rmtree(tmp_path / "x")
    m = run(tmp_path)
    by = {a.path: a for a in m.artifacts}
    assert m.initial_state.progress == Progress.IONIZED
    assert by["early_pose.gro"].status == ArtifactStatus.SUPERSEDED
    assert "level" in by["early_pose.gro"].status_reason
    dup = [by["ionized.gro"], by["keep.gro"]]
    assert {d.status for d in dup} == {ArtifactStatus.ACTIVE, ArtifactStatus.DUPLICATE}


# ── ambiguity ───────────────────────────────────────────────────────────────

def test_two_nonequivalent_parameterizations_require_a_decision(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    _toy.ligand_itp(tmp_path / "TOL_v2.itp", charge_shift=0.05)
    m = run(tmp_path)
    assert m.plan.status == "decision_required"
    d = [x for x in m.decisions if x.id.startswith("ligand_parameterization:")][0]
    assert d.resolved_key is None and len(d.options) == 3          # 2 candidates + "none"
    assert m.initial_state.facets["ligand_parameterization"].status == U
    key = d.options[0].key
    m2 = run(tmp_path, decisions={d.id: key})
    assert m2.plan.status == "ready"
    assert m2.initial_state.facets["ligand_parameterization"].status == S


def test_identical_duplicate_parameterizations_do_not_ask(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    _toy.ligand_itp(tmp_path / "TOL_copy.itp", ligpargen_header=False)    # same parameters, other bytes
    m = run(tmp_path)
    assert not [d for d in m.decisions if d.id.startswith("ligand_parameterization:")]
    assert m.plan.status == "ready"


def test_equally_advanced_distinct_frontiers_require_a_decision(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    text = (tmp_path / "system.gro").read_text().splitlines()
    text[2] = text[2][:20] + f"{float(text[2][20:28]) + 0.1:8.3f}" + text[2][28:]
    (tmp_path / "system_b.gro").write_text("\n".join(text) + "\n")
    m = run(tmp_path)
    assert any(d.id == "frontier_coordinates" for d in m.decisions)
    assert m.plan.status == "decision_required"
