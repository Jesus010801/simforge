"""GENERATE_PROTEIN_TOPOLOGY binding (S6a): decisions, force-field resolution, fixed point."""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from core.assembly.models import Facet, FacetStatus, MolecularState, Progress
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.planner import plan_assembly
from core.assembly.state import FACET_ORDER
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from tests.assembly import _toy
from tests.assembly_execution.conftest import journal, tree_hash, user_files
from tests.gromacs._helpers import requires_gmx
from tests.gromacs._protein import SMALL, atoms, oplsaa, with_altloc, with_ter, write

OPLS = oplsaa()
needs_opls = pytest.mark.skipif(OPLS is None, reason="GROMACS oplsaa.ff not installed")
EM_MDP = ("integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
          "rvdw = 1.0\npbc = xyz\n")
SOLVENT = {"solvent": {"water_include": "oplsaa.ff/spce.itp", "water_moleculetype": "SOL"},
           "ions": {"include": "oplsaa.ff/ions.itp"}}
FULL = {"forcefield": "oplsaa", "termini": "charged", "histidines": "hbond_network", "titratable": "standard",
        "posre": True}


def project(tmp_path, fixture="single_his.pdb", name="p") -> Path:
    root = tmp_path / name
    root.mkdir()
    shutil.copy(SMALL / fixture, root / "protein.pdb")
    return root


def target(protein=None, **kw) -> AssemblyTarget:
    doc = {**SOLVENT, "protein_topology": dict(protein or {})}
    doc.update(kw)
    return AssemblyTarget.model_validate(doc)


def run(root, t=None, **kw):
    return execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), **kw))


def decision_ids(r) -> set[str]:
    return {d["id"] for d in (r.decisions or [])}


def ops(r):
    return [it.operation for it in r.iterations if it.outcome is not None]


# ═══════════════════════════════════════════════════════════════════════════════
# decisions (prepare is read-only: zero writes)
# ═══════════════════════════════════════════════════════════════════════════════

@needs_opls
def test_no_forcefield_is_ever_chosen_implicitly(tmp_path):
    root = project(tmp_path)
    before = tree_hash(root)
    r = run(root, target())
    assert r.stop_reason == StopReason.DECISION_REQUIRED and "GENERATE_PROTEIN_TOPOLOGY" in r.message
    assert decision_ids(r) == {"target.protein_topology.forcefield"}
    (d,) = r.decisions
    assert "never picks" in d["question"] and any(o["key"] == "oplsaa" for o in d["options"])
    assert r.operations_executed == 0 and tree_hash(root) == before and not (root / ".simforge").exists()


@needs_opls
def test_only_applicable_choices_are_asked(tmp_path):
    """single_his: HIS + titratable present, no CYS pair, no altloc, no hydrogens."""
    root = project(tmp_path)
    r = run(root, AssemblyTarget.model_validate({"protein_topology": {"forcefield": "oplsaa"}}))
    assert decision_ids(r) == {f"target.protein_topology.{f}" for f in ("termini", "histidines", "titratable",
                                                                       "posre")} | {
        "target.solvent.water_include", "target.ions.include"}
    assert not (root / ".simforge").exists()
    ss = project(tmp_path, "disulfide.pdb", "ss")
    r = run(ss, target({"forcefield": "oplsaa"}))
    ids = decision_ids(r)
    assert "target.protein_topology.disulfides" in ids and "target.protein_topology.histidines" not in ids
    assert "A:328" in next(d["question"] for d in r.decisions if d["id"].endswith("disulfides"))


@needs_opls
def test_altloc_requires_a_policy(tmp_path):
    root = tmp_path / "alt"
    root.mkdir()
    write(root / "protein.pdb", with_ter(with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.5, 0.5)))
    r = run(root, target({**FULL}))
    assert decision_ids(r) == {"target.protein_topology.altloc"}
    r = run(root, target({**FULL, "altloc": "highest_occupancy"}))      # a tie is never broken
    assert decision_ids(r) == {"target.protein_topology.altloc"} and "tie" in r.decisions[0]["question"]
    assert not (root / ".simforge").exists()


@needs_opls
def test_invalid_explicit_choice_is_a_decision(tmp_path):
    root = project(tmp_path)
    r = run(root, target({**FULL, "histidines": "explicit", "histidine_states": {"A:25": "HISX"}}))
    assert r.stop_reason == StopReason.DECISION_REQUIRED
    assert "target.protein_topology.histidine_states" in decision_ids(r) and not (root / ".simforge").exists()


def test_gro_frontier_is_unsupported_and_never_inferred(tmp_path):
    root = tmp_path / "gro"
    _toy.build(root, protein="gro_itp", ligand=None, membrane=False)
    (root / "topol_Protein_chain_A.itp").unlink()          # protein coordinates without a topology
    before = user_files(root)
    r = run(root, target({**FULL}))
    assert r.stop_reason == StopReason.UNSUPPORTED_OPERATION and "PDB only" in r.message
    assert r.operations_executed == 0 and user_files(root) == before and not (root / ".simforge").exists()


def test_existing_protein_topology_is_never_regenerated(tmp_path):
    root = tmp_path / "done"
    _toy.build(root, protein="gro_itp", ligand=None, membrane=False, master=True)
    o = reason(root, AssembleOptions(mode="execute"))
    assert o.state.facets["protein_topology"].status == FacetStatus.SATISFIED
    assert "GENERATE_PROTEIN_TOPOLOGY" not in [p.operation for p in o.plan.operations]


@pytest.mark.parametrize("status", [FacetStatus.INCONSISTENT, FacetStatus.UNKNOWN])
def test_partial_or_unknown_protein_topology_is_not_regenerated(status):
    facets = {p: Facet(name=p, status=FacetStatus.SATISFIED, detail="") for p in FACET_ORDER}
    facets["protein_topology"] = Facet(name="protein_topology", status=status, detail="partial")
    plan = plan_assembly(MolecularState(root="/x", progress=Progress.SOLVATED, facets=facets))
    assert "GENERATE_PROTEIN_TOPOLOGY" not in [o.operation for o in plan.operations]


# ═══════════════════════════════════════════════════════════════════════════════
# force-field inheritance
# ═══════════════════════════════════════════════════════════════════════════════

def _context_top(path: Path, ff: str) -> None:
    path.write_text(f'#include "{ff}/forcefield.itp"\n\n[ system ]\ncontext\n\n[ molecules ]\n')


@needs_opls
def test_two_demonstrated_forcefields_are_a_decision(tmp_path):
    root = project(tmp_path)
    _context_top(root / "a.top", "oplsaa.ff")
    _context_top(root / "b.top", "amber99sb-ildn.ff")
    r = run(root, target({k: v for k, v in FULL.items() if k != "forcefield"}))
    assert decision_ids(r) == {"target.protein_topology.forcefield"}
    assert "several force fields" in r.decisions[0]["question"]
    assert {o["key"] for o in r.decisions[0]["options"]} == {"oplsaa", "amber99sb-ildn"}


@requires_gmx
@needs_opls
def test_single_demonstrated_forcefield_is_inherited(tmp_path):
    root = project(tmp_path)
    _context_top(root / "context.top", "oplsaa.ff")
    r = run(root, target({k: v for k, v in FULL.items() if k != "forcefield"}), max_operations=1)
    (it,) = [it for it in r.iterations if it.outcome is not None]
    assert it.operation == "GENERATE_PROTEIN_TOPOLOGY" and it.outcome.status.value == "succeeded"
    assert "inherited" in it.outcome.message and it.outcome.result["forcefield"] == "oplsaa"


# ═══════════════════════════════════════════════════════════════════════════════
# fixed point (real GROMACS)
# ═══════════════════════════════════════════════════════════════════════════════

@requires_gmx
@needs_opls
def test_generate_then_replan_and_second_run_does_nothing_new(tmp_path):
    root = project(tmp_path)
    t = target({**FULL})
    r = run(root, t, max_operations=1)
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY"] and r.stop_reason == StopReason.OPERATION_LIMIT
    it = r.iterations[0]
    assert it.effect["observed"] == {"protein_topology": "satisfied"} and not it.effect["missing"]
    o = reason(root, AssembleOptions(mode="execute", target=t))
    assert o.resolution.record(o.state.frontier.coordinates).path.startswith(
        ".simforge/assembly/artifacts/generate-protein-topology-")
    pdb = next(s for s in o.state.frontier.superseded if s["path"] == "protein.pdb")
    assert "verified lineage ancestor" in pdb["reason"] and "generate_protein_topology" in pdb["reason"]
    assert "GENERATE_PROTEIN_TOPOLOGY" not in [p.operation for p in o.plan.operations]
    again = run(root, t, max_operations=1)
    assert "GENERATE_PROTEIN_TOPOLOGY" not in ops(again)
    started = [e.get("operation") for e in journal(root) if e["event"] == "OPERATION_STARTED"]
    assert started.count("GENERATE_PROTEIN_TOPOLOGY") == 1


@requires_gmx
@needs_opls
def test_pdb_to_simulation_ready(tmp_path):
    """Two chains from a PDB to a preflighted system; a second run executes nothing."""
    root = project(tmp_path, "two_chains.pdb")
    (root / "em.mdp").write_text(EM_MDP)
    t = AssemblyTarget.model_validate({
        "protein_topology": {"forcefield": "oplsaa", "termini": "charged", "titratable": "standard", "posre": True},
        "box": {"mode": "padding", "padding_nm": 1.0, "recenter": "geometric"},
        "solvent": SOLVENT["solvent"],
        "ions": {**SOLVENT["ions"], "neutralize": True, "concentration_M": 0.15, "concentration_basis": "box_volume",
                 "cation": "NA", "anion": "CL", "seed": 7, "mdp": "SIMFORGE_DEFAULT_IONIZATION"},
        "preflight": {"mdp": "em.mdp"}})
    r = run(root, t)
    assert r.stop_reason == StopReason.CONVERGED, r.message
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY", "NORMALIZE_BOX", "SOLVATE", "ADD_IONS", "VALIDATE_ION_STATE",
                      "GROMPP_PREFLIGHT"]
    gen = r.iterations[0].outcome.result
    assert gen["molecules"] == [["Protein_chain_A", 1], ["Protein_chain_B", 1]]
    second = run(root, t)
    assert second.stop_reason == StopReason.NOTHING_TO_DO and second.operations_executed == 0


# ═══════════════════════════════════════════════════════════════════════════════
# existing system masters (cases A-D)
# ═══════════════════════════════════════════════════════════════════════════════

def _lipid_lines() -> list[str]:
    out, n = [], 5000
    for r, seg in enumerate(_toy.lipid_segs(), 1):
        for name, (x, y, z) in zip(seg.atoms, seg.xyz * 10):
            n += 1
            out.append(f"ATOM  {n:5d} {name:<4s} DPP M{r:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          "
                       f"{name[0]:>2s}")
    return out


LIG_ITP = """[ moleculetype ]
LIG  3

[ atoms ]
     1   opls_135    1   LIG   C1     1    0.0000  12.0110
     2   opls_236    1   LIG   O1     1    0.0000  15.9994

[ bonds ]
1 2 1
"""


def _master(path: Path, includes: list[str], molecules: list[tuple[str, int]]) -> None:
    lines = ['#include "oplsaa.ff/forcefield.itp"'] + [f'#include "{i}"' for i in includes]
    lines += ["", "[ system ]", "existing", "", "[ molecules ]"] + [f"{n:<16s}{c}" for n, c in molecules]
    path.write_text("\n".join(lines) + "\n")


def membrane_project(tmp_path) -> Path:
    """Protein (no topology) + membrane described by an existing coherent master."""
    root = tmp_path / "mem"
    root.mkdir()
    write(root / "protein.pdb", with_ter(atoms("single_his.pdb")) + _lipid_lines())
    _toy.membrane_itp(root / "topol_DPP.itp")
    _master(root / "topol.top", ["topol_DPP.itp"], [("DPP", 1)])
    return root


def ligand_project(tmp_path) -> Path:
    from tests.gromacs._protein import ligand_lines
    root = tmp_path / "lig"
    root.mkdir()
    write(root / "protein.pdb", with_ter(atoms("single_his.pdb")) + ligand_lines())
    (root / "lig.itp").write_text(LIG_ITP)
    _master(root / "topol.top", ["lig.itp"], [("LIG", 1)])
    return root


@requires_gmx
@needs_opls
@pytest.mark.parametrize("build", [membrane_project, ligand_project], ids=["membrane_only", "ligand_only"])
def test_partial_master_keeps_its_role_and_protein_is_generated_beside_it(tmp_path, build):
    root = build(tmp_path)
    master_before = (root / "topol.top").read_bytes()
    t = target({**FULL})
    o = reason(root, AssembleOptions(mode="execute", target=t))
    assert o.resolution.record(o.state.frontier.topology).path == "topol.top"
    assert o.state.facets["protein_topology"].status == FacetStatus.ABSENT
    r = run(root, t, max_operations=1)
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY"], r.message
    it = r.iterations[0]
    assert it.outcome.status.value == "succeeded" and "left unmodified" in it.outcome.message
    assert it.outcome.result["request"]["system_master"] is False
    roles = sorted(o_["role"] for o_ in it.outcome.outputs)
    assert roles == ["chain_topology:A", "output_coordinates", "position_restraints:A"]   # no protein master
    assert it.effect["observed"] == {"protein_topology": "satisfied"}
    assert (root / "topol.top").read_bytes() == master_before                       # never edited
    o = reason(root, AssembleOptions(mode="execute", target=t))
    assert o.resolution.record(o.state.frontier.topology).path == "topol.top"       # still the system master
    assert o.resolution.record(o.state.frontier.coordinates).path.startswith(".simforge/assembly/artifacts/")
    assert o.state.facets["protein_topology"].status == FacetStatus.SATISFIED
    assert o.state.facets["master_topology"].status == FacetStatus.ABSENT
    planned = [p.operation for p in o.plan.operations]
    assert planned[0] == "ASSEMBLE_TOPOLOGY" and "GENERATE_PROTEIN_TOPOLOGY" not in planned
    masters = [a for a, tp in o.resolution.topologies.items() if tp.is_master]
    assert [o.resolution.record(a).path for a in masters] == ["topol.top"]          # nothing competes
    nxt = run(root, t)                  # integration into an existing master: explicit, typed stop
    assert ops(nxt) == [] and nxt.stop_reason == StopReason.UNSUPPORTED_OPERATION
    assert "ASSEMBLE_TOPOLOGY" in nxt.message and "not implemented" in nxt.message
    assert (root / "topol.top").read_bytes() == master_before


@needs_opls
def test_master_claiming_the_protein_is_never_regenerated_over(tmp_path):
    """A master declares a protein moleculetype that does not reproduce this protein."""
    root = project(tmp_path)
    (root / "other_chain.itp").write_text(
        "[ moleculetype ]\nProtein_chain_A 3\n\n[ atoms ]\n"
        "     1   opls_287    1   GLY   N     1   -0.3000  14.0067\n"
        "     2   opls_224B   1   GLY   CA    1    0.0800  12.0110\n")
    _master(root / "topol.top", ["other_chain.itp"], [("Protein_chain_A", 1)])
    before = tree_hash(root)
    o = reason(root, AssembleOptions(mode="execute", target=target({**FULL})))
    f = o.state.facets["protein_topology"]
    assert f.status == FacetStatus.INCONSISTENT and "claims the protein" in f.detail
    assert "GENERATE_PROTEIN_TOPOLOGY" not in [p.operation for p in o.plan.operations]
    r = run(root, target({**FULL}))
    assert r.operations_executed == 0 and tree_hash(root) == before


@needs_opls
def test_competing_partial_masters_are_a_decision(tmp_path):
    root = membrane_project(tmp_path)
    (root / "lig.itp").write_text(LIG_ITP)
    _master(root / "other.top", ["topol_DPP.itp"], [("DPP", 1)])                    # equivalent: no decision
    o = reason(root, AssembleOptions(mode="execute"))
    assert not [d for d in o.resolution.decisions if d.id == "frontier_topology"]
    (root / "other.top").unlink()
    from tests.gromacs._protein import ligand_lines
    write(root / "protein.pdb", with_ter(atoms("single_his.pdb")) + _lipid_lines() + ligand_lines())
    _master(root / "lig_only.top", ["lig.itp"], [("LIG", 1)])                       # a different subset
    o = reason(root, AssembleOptions(mode="execute"))
    (dec,) = [d for d in o.resolution.decisions if d.id == "frontier_topology"]
    assert {opt.label for opt in dec.options} == {"topol.top", "lig_only.top"} and dec.resolved_key is None
    before = tree_hash(root)
    r = run(root, target({**FULL}))
    assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed == 0
    assert tree_hash(root) == before
