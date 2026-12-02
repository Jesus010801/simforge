"""The dry-run plan reports the S5c one-relationship boundary that execution reaches (1U72 R1).

1U72 (DHFR + methotrexate + NADPH): a PDB with the protein and both ligands at their
parameterized geometry, each ligand ITP with inline [ atomtypes ], no master.  Coverage of the
ligands is inferred from their own definitions, so the dry-run reported normalization as already
satisfied; execution generated the protein topology (the new system master), after which both
ligands needed normalization and the binding stopped with unsupported_operation.  The plan now
predicts that boundary from the same rule and message.  No GROMACS needed.
"""
from __future__ import annotations

from pathlib import Path

from core.assembly.operations import multi_ligand_message
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from tests.assembly import _toy

TARGET = {"solvent": {"water_include": "toyff.ff/water.itp"}, "ions": {"include": "toyff.ff/ions.itp"}}


def project(root: Path, ligands: list[tuple[str, str]], *, inline_atomtypes: bool = True) -> Path:
    """Protein (PDB, no topology) + fully parameterized ligands ``(name, atomtype prefix)``."""
    root.mkdir(parents=True)
    _toy.ff_dir(root)
    segs = _toy.protein_segs()
    for k, (name, prefix) in enumerate(ligands):
        segs.append(_toy.ligand_full_seg(name, center=(2.0 + 1.5 * k, 4.0, 4.0)))
        _toy.ligand_itp(root / f"{name}_GMX.itp", name=name, prefix=prefix, inline_atomtypes=inline_atomtypes)
    _toy.write_pdb(root / "complex.pdb", segs)
    return root


def plan_of(root: Path):
    m = reason(root, AssembleOptions(target=AssemblyTarget.model_validate(TARGET))).manifest
    return m.initial_state, m.plan


def test_two_integrated_ligands_report_the_boundary_generation_will_reach(tmp_path):
    st, plan = plan_of(project(tmp_path / "p", [("TOL", ""), ("TOM", "M_")]))
    assert {lg.residue_name: lg.topology_coverage for lg in st.ligands} == {"TOL": "inferred", "TOM": "inferred"}
    assert all(lg.preparation_required for lg in st.ligands)
    assert "GENERATE_PROTEIN_TOPOLOGY" in [o.operation for o in plan.operations]
    names = [f"{lg.residue_name} {lg.residue_number}" for lg in st.ligands]
    assert plan.status == "unsupported"
    assert plan.unsupported == [multi_ligand_message("NORMALIZE_LIGAND_PARAMETERIZATION", names)]


def test_one_integrated_ligand_has_no_boundary(tmp_path):
    st, plan = plan_of(project(tmp_path / "p", [("TOL", "")]))
    assert st.ligands[0].topology_coverage == "inferred" and plan.unsupported == []
    assert plan.status != "unsupported"


def test_no_master_creating_step_keeps_inferred_coverage(tmp_path):
    """Protein covered by its own ITP (no generation planned): the ligands are composed together
    with it; no relationship-scoped operation, no boundary."""
    root = project(tmp_path / "p", [("TOL", ""), ("TOM", "M_")])
    _toy.protein_itp(root / "topol_Protein_chain_A.itp")
    (root / "posre_Protein_chain_A.itp").write_text(
        "[ position_restraints ]\n" + "".join(f"{i} 1 1000 1000 1000\n" for i in range(1, 33)))
    _toy.write_gro(root / "system.gro", _toy.protein_segs() + [
        _toy.ligand_full_seg("TOL", center=(2.0, 4.0, 4.0)), _toy.ligand_full_seg("TOM", center=(3.5, 4.0, 4.0))],
        box=(6.0, 6.0, 9.0))
    (root / "complex.pdb").unlink()
    st, plan = plan_of(root)
    ops = [o.operation for o in plan.operations]
    assert "GENERATE_PROTEIN_TOPOLOGY" not in ops and "NORMALIZE_LIGAND_PARAMETERIZATION" not in ops
    assert plan.unsupported == []
