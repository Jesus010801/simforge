"""Regressions for the blockers the 3PTB external validation exposed (AMBER route, structural Ca2+).

One test (or group) per reproducer of the 3PTB evidence archive (07_reproducers):

* R1  a structural ion whose residue name is an AMBER amino-acid building block (CA) after a TER
      record with the chain id of the protein was taken as protein ("chain identity ambiguous");
      planning must also catch a structural ion no definition covers before reporting ready
* R2  AMBER's termini databases are empty: termini are the .r2b terminal building blocks, with no
      prompt and no echo (charged -> StopIteration; explicit "None" -> prompt mismatch before)
* R3  library force field + ligand with inline atomtypes + no master: atomtype namespace unknown
* R4  [ atoms ] residue numbers carrying an insertion code ("184A") were dropped by the parser
* R5  extending an existing master ignored the target's water / ion includes
* R6  a structural Ca2+ counted as bulk ions after solvation, so ADD_IONS never ran; outside the
      3PTB layout a role is never inferred from atom order (bulk ions listed before the water) nor
      from one retained crystallographic water lying far from the solute

The inputs are synthetic (a tracked 11-residue fragment, a Ca2+ placed on its Asp carboxylate and
two waters coordinating it), built here so no untracked fixture is needed.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import clear_cache, parse_topology
from core.assembly.classify import compose
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.gromacs import pdb_inspect as PI
from core.gromacs import protein_topology as PT
from core.gromacs.models import ProteinTopologyRequest
from core.provenance import gromacs_data_prefix
from core.transaction.models import OpStatus
from tests.gromacs._helpers import requires_gmx
from tests.gromacs._protein import SMALL, atoms, with_ter

DATA = gromacs_data_prefix()
AMBER = None if DATA is None else Path(DATA) / "amber99sb-ildn.ff"
needs_amber = pytest.mark.skipif(AMBER is None or not (AMBER / "forcefield.itp").is_file(),
                                 reason="GROMACS amber99sb-ildn.ff not installed")
pytestmark = [needs_amber]
ART = ".simforge/assembly/artifacts"

EM_MDP = ("integrator = steep\nemtol = 1000\nemstep = 0.01\nnsteps = 500\ncutoff-scheme = Verlet\n"
          "coulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\npbc = xyz\n")
IONS_MDP = ("integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
            "rvdw = 1.0\npbc = xyz\n")


# ═══════════════════════════════════════════════════════════════════════════════
# synthetic inputs
# ═══════════════════════════════════════════════════════════════════════════════

def _xyz(line: str) -> np.ndarray:
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])


def _het(serial: int, name: str, resname: str, chain: str, resnum: int, xyz, element: str) -> str:
    return (f"HETATM{serial:5d} {name:<4s} {resname:>3s} {chain}{resnum:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 10.00          {element:>2s}")


def site_lines(waters: int = 2) -> tuple[list[str], dict]:
    """A Ca2+ 2.4 A from ASP 22 OD1 (along CG->OD1) and ``waters`` water oxygens 2.4 A from it."""
    prot = atoms("single_his.pdb")
    cg = next(_xyz(l) for l in prot if l[17:20] == "ASP" and int(l[22:26]) == 22 and l[12:16].strip() == "CG")
    od = next(_xyz(l) for l in prot if l[17:20] == "ASP" and int(l[22:26]) == 22 and l[12:16].strip() == "OD1")
    u = (od - cg) / np.linalg.norm(od - cg)
    ca = od + 2.4 * u
    v = np.cross(u, [0.0, 0.0, 1.0])
    v /= np.linalg.norm(v)
    w = np.cross(u, v)
    out = [_het(9001, "CA", "CA", "A", 480, ca, "CA")]
    for k, d in enumerate([v, -v, w][:waters]):
        out.append(_het(9002 + k, "O", "HOH", "A", 711 + k, ca + 2.4 * d, "O"))
    return out, {"ca": ca}


def complex_pdb(path: Path, waters: int = 2) -> Path:
    """Protein chain A + TER + CA A 480 (+ HOH A 711..) — the wwPDB layout of 3PTB."""
    het, _ = site_lines(waters)
    path.write_text("\n".join(with_ter(atoms("single_his.pdb")) + het + ["END"]) + "\n")
    return path


def target(**kw) -> AssemblyTarget:
    doc = {"forcefield": "amber99sb-ildn",
           "protein_topology": {"forcefield": "amber99sb-ildn", "hydrogens": "rebuild", "termini": "charged",
                                "histidines": "explicit", "histidine_states": {"A:25": "HIE"},
                                "titratable": "standard", "disulfides": "none", "posre": True},
           "box": {"mode": "padding", "padding_nm": 1.0, "recenter": "geometric", "cutoff_nm": 1.0},
           "solvent": {"mode": "explicit", "water_model": "tip3p", "water_include": "amber99sb-ildn.ff/tip3p.itp",
                       "water_coordinates": "spc216.gro"},
           "ions": {"neutralize": True, "concentration_M": 0.15, "concentration_basis": "box_volume",
                    "cation": "NA", "anion": "CL", "seed": 2026, "mdp": "ions.mdp",
                    "include": "amber99sb-ildn.ff/ions.itp"},
           "preflight": {"mdp": "em.mdp", "expected_warnings": []}}
    for k, v in kw.items():
        if v is None:
            doc.pop(k, None)
        elif isinstance(v, dict) and isinstance(doc.get(k), dict):
            doc[k] = {**doc[k], **v}
        else:
            doc[k] = v
    return AssemblyTarget.model_validate(doc)


def project(tmp_path: Path, waters: int = 2) -> Path:
    root = tmp_path / "proj"
    root.mkdir()
    complex_pdb(root / "complex.pdb", waters)
    (root / "em.mdp").write_text(EM_MDP)
    (root / "ions.mdp").write_text(IONS_MDP)
    return root


def amber_request(**kw) -> ProteinTopologyRequest:
    base = dict(forcefield="amber99sb-ildn", forcefield_dir=str(AMBER), hydrogens="rebuild", termini="charged",
                histidines="explicit", histidine_states={"A:25": "HIE"}, titratable="standard",
                disulfides="not_applicable", posre=True,
                extra_includes=["amber99sb-ildn.ff/tip3p.itp", "amber99sb-ildn.ff/ions.itp"])
    base.update(kw)
    return ProteinTopologyRequest(**base)


# ═══════════════════════════════════════════════════════════════════════════════
# R1 — a structural ion is never protein; planning catches an uncovered one
# ═══════════════════════════════════════════════════════════════════════════════

def test_r1_amber_ion_building_block_after_ter_is_not_protein(tmp_path):
    pdb = complex_pdb(tmp_path / "c.pdb", waters=2)
    ff = PI.load_forcefield(AMBER, DATA)
    assert "CA" in ff.protein_blocks                          # the trap: AMBER's aminoacids.rtp defines CA
    plan = PT.plan_protein(pdb, AMBER)
    st = plan.structure
    assert [c.label for c in plan.chains] == ["A"]            # no "A2" ion chain
    assert [st.residues[k].resname for k in plan.layout.remainder] == ["CA"]
    assert [st.residues[k].resname for k in plan.layout.waters] == ["HOH", "HOH"]
    assert not [d for d in plan.diagnostics if d["kind"] == "unsupported"], plan.diagnostics


def test_r1_planning_blocks_an_uncovered_structural_ion(tmp_path):
    root = project(tmp_path, waters=0)
    t = target(ions={"include": None})
    m = reason(root, AssembleOptions(target=t)).manifest
    f = m.initial_state.facets["structural_topology"]
    assert f.status.value == "absent" and "CA 480" in f.detail
    assert m.plan.status == "blocked"
    assert any("structural_topology" in b for b in m.plan.blocking_reasons)
    comps = {c.kind for c in m.initial_state.components}
    assert "structural_ion" in comps and "ions" not in comps   # never bulk electrolyte

    ready = reason(root, AssembleOptions(target=target())).manifest
    f = ready.initial_state.facets["structural_topology"]
    assert f.status.value == "satisfied" and "ions.itp" in f.detail
    assert not any("structural_topology" in b for b in ready.plan.blocking_reasons)


# ═══════════════════════════════════════════════════════════════════════════════
# R2 — AMBER termini are terminal building blocks
# ═══════════════════════════════════════════════════════════════════════════════

def test_r2_terminal_block_forcefield_is_recognised():
    ff = PI.load_forcefield(AMBER, DATA)
    assert ff.terminal_blocks and not ff.n_termini and not ff.c_termini
    assert ff.terminal_block("TYR", "start") == "NTYR" and ff.terminal_block("PHE", "end") == "CPHE"
    assert ff.terminal_block("HIE", "start") == "NHIE"
    assert ff.terminal_charge_delta("TYR", "start") == 1.0 and ff.terminal_charge_delta("PHE", "end") == -1.0


def test_r2_terminal_block_requests_are_checked_not_prompted(tmp_path):
    pdb = complex_pdb(tmp_path / "c.pdb", waters=0)
    plan = PT.plan_protein(pdb, AMBER)
    assert PT.request_violations(plan, amber_request()) == []
    neutral = PT.request_violations(plan, amber_request(termini="neutral"))
    assert {v.field for v in neutral} == {"termini"} and len(neutral) == 2
    none = PT.request_violations(plan, amber_request(termini="explicit", terminus_choices={"A": ("None", "None")}))
    assert {v.field for v in none} == {"terminus_choices"} and len(none) == 2
    assert PT.request_violations(plan, amber_request(termini="explicit",
                                                     terminus_choices={"A": ("NTYR", "CPHE")})) == []
    answers, prompts, expected = PT._dialogue(plan, amber_request(), [])
    assert answers == [] and prompts == []                    # pdb2gmx asks nothing
    assert expected == [("A", "start", "NTYR"), ("A", "end", "CPHE")]


@requires_gmx
def test_r2_amber_generation_uses_terminal_blocks(tmp_path):
    """No terminus prompt, no -ter, no echo: the chain ends carry the .r2b terminal blocks; the
    structural Ca2+ (an AMBER amino-acid building block name) is the remainder, not protein."""
    pdb = complex_pdb(tmp_path / "c.pdb", waters=0)
    out = tmp_path / "o"
    out.mkdir()
    res = PT.generate_protein_topology(pdb, amber_request(), out, "p")
    assert res.status == OpStatus.SUCCEEDED, ([v.message for v in res.preconditions], res.warnings,
                                               [c for c in res.checks if not c.passed])
    checks = {c.name: c.passed for c in res.checks}
    assert checks["terminal_blocks_realised"] and checks["no_terminus_echo"]
    argv = res.invocations[0].argv
    assert "-ter" not in argv and argv[argv.index("-water") + 1] == "none"
    assert res.termini_source == "terminal_blocks"
    assert (res.chains[0].start_terminus, res.chains[0].end_terminus) == ("NTYR", "CPHE")
    assert res.molecules == [["Protein_chain_A", 1]] and res.remainder_atoms == 1
    assert read_gro(out / "p.gro").resname[-1] == "CA"


@requires_gmx
def test_r2_amber_generation_with_structural_ion_and_waters(tmp_path):
    pdb = complex_pdb(tmp_path / "c.pdb", waters=2)
    out = tmp_path / "o"
    out.mkdir()
    res = PT.generate_protein_topology(pdb, amber_request(structural_water_model="tip3p"), out, "p")
    assert res.status == OpStatus.SUCCEEDED, ([v.message for v in res.preconditions], res.warnings,
                                               [c for c in res.checks if not c.passed])
    checks = {c.name: c.passed for c in res.checks}
    assert checks["terminal_blocks_realised"] and checks["no_terminus_echo"] and checks["structural_waters_preserved"]
    assert "-ter" not in res.invocations[0].argv
    assert res.invocations[0].argv[res.invocations[0].argv.index("-water") + 1] == "tip3p"
    assert res.termini_source == "terminal_blocks"
    assert (res.chains[0].start_terminus, res.chains[0].end_terminus) == ("NTYR", "CPHE")
    assert res.molecules == [["Protein_chain_A", 1], ["SOL", 2]] and res.remainder_atoms == 1
    assert res.structural_waters == {"A:711": 711, "A:712": 712}
    gro = read_gro(out / "p.gro")
    assert gro.resname[-7:] == ["SOL"] * 6 + ["CA"] and gro.atomname[-1] == "CA"
    top = (out / "p.top").read_text()
    for inc in ("amber99sb-ildn.ff/tip3p.itp", "amber99sb-ildn.ff/ions.itp"):
        assert top.count(f'#include "{inc}"') == 1            # pdb2gmx's own include is not repeated
    itp = (out / "p_Protein_chain_A.itp").read_text()
    assert "tip3p.itp" not in itp and "ions.itp" not in itp   # the chain ITP stops before the water model


# ═══════════════════════════════════════════════════════════════════════════════
# R3 — ligand atomtypes resolve against the installed force field the target names
# ═══════════════════════════════════════════════════════════════════════════════

BEN_ITP = """[ atomtypes ]
 nv  nv  0.00000  0.00000  A  3.36813e-01  4.68608e-01
 ce  ce  0.00000  0.00000  A  3.31521e-01  4.13379e-01
 ca  ca  0.00000  0.00000  A  3.31521e-01  4.13379e-01
 hn  hn  0.00000  0.00000  A  1.10650e-01  4.18400e-02
 ha  ha  0.00000  0.00000  A  2.62548e-01  6.73624e-02

[ moleculetype ]
 BEN  3

[ atoms ]
  1 nv 1 BEN N1   1 -0.469100 14.01000
  2 ce 1 BEN C2   2  0.523400 12.01000
  3 nv 1 BEN N3   3 -0.453200 14.01000
  4 ca 1 BEN C4   4 -0.261900 12.01000
  5 ca 1 BEN C5   5 -0.082000 12.01000
  6 ca 1 BEN C6   6 -0.116000 12.01000
  7 ca 1 BEN C7   7 -0.058000 12.01000
  8 ca 1 BEN C8   8 -0.116000 12.01000
  9 ca 1 BEN C9   9 -0.082000 12.01000
 10 hn 1 BEN H10 10  0.326700  1.00800
 11 hn 1 BEN H11 11  0.326700  1.00800
 12 hn 1 BEN H12 12  0.326700  1.00800
 13 hn 1 BEN H13 13  0.326700  1.00800
 14 ha 1 BEN H14 14  0.149000  1.00800
 15 ha 1 BEN H15 15  0.170000  1.00800
 16 ha 1 BEN H16 16  0.170000  1.00800
 17 ha 1 BEN H17 17  0.170000  1.00800
 18 ha 1 BEN H18 18  0.149000  1.00800

[ bonds ]
 1 2 1
 1 10 1
 1 11 1
 2 3 1
 2 4 1
 3 12 1
 3 13 1
 4 5 1
 4 9 1
 5 6 1
 5 14 1
 6 7 1
 6 15 1
 7 8 1
 7 16 1
 8 9 1
 8 17 1
 9 18 1
"""
#: the benzamidine heavy atoms of 3PTB (crystal pose, hydrogen-free), shifted away from the fragment
BEN_POSE = [("C1", (-1.853, 14.311, 16.658)), ("C2", (-2.107, 15.653, 16.758)), ("C3", (-1.774, 16.341, 17.932)),
            ("C4", (-1.175, 15.662, 19.005)), ("C5", (-0.914, 14.295, 18.885)), ("C6", (-1.257, 13.634, 17.708)),
            ("C", (-2.193, 13.627, 15.496)), ("N1", (-2.797, 14.235, 14.491)), ("N2", (-1.762, 12.391, 15.309))]


def test_r3_ligand_atomtypes_resolve_with_the_installed_forcefield(tmp_path):
    root = tmp_path / "r3"
    root.mkdir()
    shift = np.array([30.0, 30.0, 30.0])
    het = [_het(9100 + k, n, "BEN", "B", 1, np.array(x) + shift, n[0]) for k, (n, x) in enumerate(BEN_POSE)]
    (root / "complex.pdb").write_text("\n".join(with_ter(atoms("single_his.pdb")) + het + ["END"]) + "\n")
    (root / "BEN_GMX.itp").write_text(BEN_ITP)
    (root / "em.mdp").write_text(EM_MDP)
    (root / "ions.mdp").write_text(IONS_MDP)
    m = reason(root, AssembleOptions(target=target())).manifest
    f = m.initial_state.facets["atomtype_namespace"]
    assert f.status.value == "satisfied", f.detail
    assert "installed GROMACS force field amber99sb-ildn" in f.detail
    # without a force field named by the target nothing is assumed (unchanged behaviour)
    m = reason(root, AssembleOptions(target=target(forcefield=None, protein_topology={"forcefield": None}))).manifest
    assert m.initial_state.facets["atomtype_namespace"].status.value == "unknown"


# ═══════════════════════════════════════════════════════════════════════════════
# R4 — insertion codes in [ atoms ] residue numbers
# ═══════════════════════════════════════════════════════════════════════════════

def test_r4_insertion_code_residue_numbers_are_parsed(tmp_path):
    itp = tmp_path / "icode.itp"
    itp.write_text("[ moleculetype ]\nP 3\n\n[ atoms ]\n"
                   "1 N 184 GLY N 1 -0.4 14.01\n2 CT 184 GLY CA 1 0.4 12.01\n"
                   "3 N 184A GLY N 2 -0.4 14.01\n4 CT 184A GLY CA 2 0.4 12.01\n"
                   "5 N 185 TRP N 3 0.0 14.01\n")
    clear_cache()
    t = parse_topology(itp)
    mt = t.moleculetype("P")
    assert not t.warnings and mt.n_atoms == 5
    assert [(a.resnr, a.icode) for a in mt.atoms] == [(184, ""), (184, ""), (184, "A"), (184, "A"), (185, "")]
    assert mt.residue_names() == ["GLY", "GLY", "TRP"]          # 184 and 184A are two residues


# ═══════════════════════════════════════════════════════════════════════════════
# R5 + R6 + R1 end to end: native AMBER route, structural Ca2+ and waters kept through ions
# ═══════════════════════════════════════════════════════════════════════════════

@requires_gmx
def test_r1_r5_r6_structural_ion_and_waters_survive_assembly_and_ionization(tmp_path):
    root = project(tmp_path, waters=2)
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=target())))
    ops = [it.operation for it in r.iterations if it.outcome is not None]
    assert r.stop_reason == StopReason.CONVERGED, r.message
    assert ops[:2] == ["GENERATE_PROTEIN_TOPOLOGY", "ASSEMBLE_TOPOLOGY"]
    assert {"SOLVATE", "ADD_IONS", "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT"} <= set(ops)

    ions = next(it.outcome.result for it in r.iterations if it.operation == "ADD_IONS" and it.outcome)
    assert ions["request"]["solvent_block"] == "last"
    assert [b[:2] for b in ions["preserved_water_blocks"]] == [["SOL", 2]]
    assert next(c for c in ions["checks"] if c["name"] == "non_solvent_atoms_preserved")["passed"]
    # protein fragment -2 e + structural Ca2+ +2 e: the Ca2+ charge is part of the system charge
    assert ions["net_charge_before_e"] == 0.0 and ions["net_charge_after_e"] == 0.0
    assert ions["n_cations"] == ions["n_anions"] > 0                     # salt only, no counterion
    val = next(it for it in r.iterations if it.operation == "VALIDATE_ION_STATE" and it.outcome)
    summary = val.outcome.attestations[0]["summary"]
    assert summary["structural_ions"] == {"CA": 1} and "CA" not in summary["counts"]

    o = reason(root, AssembleOptions(mode="execute", target=target()))
    res = o.resolution
    top = res.frontier_topology
    names = [n for n, _ in top.molecules]
    assert names[:3] == ["Protein_chain_A", "SOL", "CA"] and names[3] == "SOL" and names[-2:] == ["NA", "CL"]
    assert top.molecules[1] == ("SOL", 2) and top.molecules[2] == ("CA", 1)
    comp = res.frontier_comp
    assert comp.structural_ion_counts() == {"CA": 1} and len(comp.structural_waters) == 2
    assert "CA" not in comp.bulk_ion_counts
    # the coordination geometry is the input's (rigid translation only before EM)
    view = res.frontier_view
    ca = next(i for i, (rn, an) in enumerate(zip(view.resname, view.atomname)) if rn == "CA" and an == "CA")
    ow = [i for i, an in enumerate(view.atomname) if an == "OW"][:2]
    assert all(abs(float(np.linalg.norm(view.coords[i] - view.coords[ca])) - 0.24) < 0.002 for i in ow)
    assert o.state.facets["ions"].status.value == "satisfied"
    assert o.state.facets["structural_topology"].status.value == "satisfied"


@requires_gmx
def test_r5_complete_master_is_extended_with_the_target_includes(tmp_path):
    """A master that reproduces the system but includes no water model / ion definitions is extended
    with the target's explicit includes (never an unanswerable SOLVATE question)."""
    import subprocess
    root = tmp_path / "r5"
    root.mkdir()
    (root / "p.pdb").write_text("\n".join(with_ter(atoms("single_his.pdb"))) + "\nEND\n")
    cmd = ["gmx", "pdb2gmx", "-f", "p.pdb", "-o", "system.gro", "-p", "topol.top", "-i", "posre.itp",
           "-ff", "amber99sb-ildn", "-water", "none", "-ignh", "-his"]
    p = subprocess.run(cmd, cwd=root, input="1\n", capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    (root / "p.pdb").unlink()
    (root / "em.mdp").write_text(EM_MDP)
    (root / "ions.mdp").write_text(IONS_MDP)
    t = target(protein_topology=None)
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), max_operations=1))
    it = next(it for it in r.iterations if it.outcome is not None)
    assert it.operation == "ASSEMBLE_TOPOLOGY", r.message
    req = it.outcome.result["request"]
    assert req["mode"] == "extend_existing_master"
    assert req["solvent_ion_includes"] == ["amber99sb-ildn.ff/tip3p.itp", "amber99sb-ildn.ff/ions.itp"]
    o = reason(root, AssembleOptions(mode="execute", target=t))
    assert o.resolution.record(o.state.frontier.topology).path.startswith(ART)    # the verified descendant
    assert o.state.facets["master_topology"].status.value == "satisfied"
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t)))
    assert r.stop_reason == StopReason.CONVERGED, r.message


def test_r6_partition_structural_vs_bulk(tmp_path):
    """Unsolvated: the Ca2+ and its two waters belong to the solute.  A solvated copy (bulk water
    appended after the solute, one NA after it): without a topology the bulk block is the last run
    of one water residue name (here SOL after HOH), so the HOH stay structural and NA is bulk.  The
    Ca2+ before the bulk solvent is structural only on evidence — verified pre-solvation provenance
    or a solute moleculetype holding it — never by atom order alone (then: bulk, role ambiguous)."""
    from core.assembly.classify import partition_solvent
    pdb = complex_pdb(tmp_path / "c.pdb", waters=2)
    from core.assembly.adapters.structure import read_structure
    v = read_structure(pdb, "pdb")
    c = compose(v)
    assert not c.solvated and c.water_molecules == 0 and c.ions == 0
    assert c.structural_ion_counts() == {"CA": 1} and len(c.structural_waters) == 2
    lines = pdb.read_text().splitlines()[:-1]
    k = 0
    for x in range(-12, 13, 3):
        for y in range(-12, 13, 3):
            for z in range(-12, 13, 3):
                k += 1
                lines.append(_het(20000 + k, "OW", "SOL", "W", 1000 + k, np.array([x, y, z]) + 60.0, "O"))
    lines.append(_het(29999, "NA", "NA", "I", 1, np.array([70.0, 70.0, 70.0]), "NA"))
    lines.insert(0, "CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1           1")
    solv = tmp_path / "s.pdb"
    solv.write_text("\n".join(lines + ["END"]) + "\n")
    sv = read_structure(solv, "pdb")
    c = compose(sv)
    assert c.solvated and c.water_molecules == k and len(c.structural_waters) == 2
    assert c.structural_ion_counts() == {} and c.bulk_ion_counts == {"CA": 1, "NA": 1}
    assert [r.resname for r in c.unresolved_ions] == ["CA"] and "role ambiguous" in c.partition_basis
    ca = next(r for r in sv.residues() if r.resname == "CA")
    for kw in ({"presolvation_ions": ["CA"], "provenance": "test lineage"},
               {"solute_blocks": [(0, ca.end)]}):
        c = partition_solvent(compose(sv), sv, **kw)
        assert c.structural_ion_counts() == {"CA": 1} and c.bulk_ion_counts == {"NA": 1}, kw
        assert not c.unresolved_ions and len(c.structural_waters) == 2
    # provenance that does not match the frontier's ions is not applied
    c = partition_solvent(compose(sv), sv, presolvation_ions=["ZN"])
    assert [r.resname for r in c.unresolved_ions] == ["CA"] and "provenance not applied" in c.partition_basis


# ═══════════════════════════════════════════════════════════════════════════════
# R6 outside the 3PTB layout: roles are never inferred from atom order or one stray water
# ═══════════════════════════════════════════════════════════════════════════════

def _gmx(root: Path, args: list[str], stdin: str = "") -> None:
    import subprocess
    p = subprocess.run(["gmx", *args], cwd=root, input=stdin, capture_output=True, text=True)
    assert p.returncode == 0, (args, p.stderr[-1500:])


def external_ions_before_water(tmp_path: Path) -> Path:
    """An externally prepared, neutralized + 0.15 M system written in the CHARMM-GUI order: protein,
    bulk NA, bulk CL, then the water block.  No SimForge workspace, hence no assembly provenance."""
    root = tmp_path / "ext"
    root.mkdir()
    (root / "p.pdb").write_text("\n".join(with_ter(atoms("single_his.pdb"))) + "\nEND\n")
    _gmx(root, ["pdb2gmx", "-f", "p.pdb", "-o", "p.gro", "-p", "topol.top", "-i", "posre.itp",
                "-ff", "amber99sb-ildn", "-water", "tip3p", "-ignh", "-his"], "1\n")
    _gmx(root, ["editconf", "-f", "p.gro", "-o", "box.gro", "-d", "1.0", "-bt", "cubic"])
    _gmx(root, ["solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-o", "solv.gro", "-p", "topol.top"])
    (root / "ions.mdp").write_text(IONS_MDP)
    # exactly the one expected warning before ionization (Ewald with a net charge), as add_ions' policy
    _gmx(root, ["grompp", "-f", "ions.mdp", "-c", "solv.gro", "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"])
    _gmx(root, ["genion", "-s", "ions.tpr", "-o", "ionized.gro", "-p", "topol.top", "-pname", "NA", "-nname", "CL",
                "-neutral", "-conc", "0.15", "-seed", "2026"], "SOL\n")
    lines = (root / "ionized.gro").read_text().splitlines()
    n = int(lines[1].strip())
    body = lines[2:2 + n]
    prot = [l for l in body if l[5:10].strip() not in ("SOL", "NA", "CL")]
    reordered = prot + [l for l in body if l[5:10].strip() == "NA"] + [l for l in body if l[5:10].strip() == "CL"] \
        + [l for l in body if l[5:10].strip() == "SOL"]
    (root / "system.gro").write_text("\n".join([lines[0], lines[1], *reordered, lines[2 + n]]) + "\n")
    top = (root / "topol.top").read_text()
    head, mols = top.split("[ molecules ]")
    entries = [l.split() for l in mols.splitlines() if l.strip() and not l.strip().startswith(";")]
    order = [e for e in entries if e[0] not in ("SOL", "NA", "CL")] + [e for e in entries if e[0] == "NA"] \
        + [e for e in entries if e[0] == "CL"] + [e for e in entries if e[0] == "SOL"]
    (root / "topol.top").write_text(head + "[ molecules ]\n" + "".join(f"{a:<20s}{b}\n" for a, b in order))
    for f in ("p.pdb", "p.gro", "box.gro", "solv.gro", "ions.tpr", "ionized.gro", "mdout.mdp"):
        (root / f).unlink(missing_ok=True)
    for f in root.glob("#*"):
        f.unlink()
    (root / "em.mdp").write_text(EM_MDP)
    return root


@requires_gmx
def test_r6_bulk_ions_before_the_water_block_are_not_reionized(tmp_path):
    """Atom order alone never makes an ion structural: without assembly provenance (or a solute
    moleculetype holding it) an ion of a solvated frontier stays bulk electrolyte, the ambiguity is
    reported, and the normal CLI validates the ion state instead of running genion a second time."""
    root = external_ions_before_water(tmp_path)
    t = target(protein_topology=None)
    o = reason(root, AssembleOptions(target=t))
    comp = o.resolution.frontier_comp
    assert comp.solvated and not comp.structural_ions
    assert set(comp.bulk_ion_counts) == {"NA", "CL"} and sum(comp.bulk_ion_counts.values()) > 2
    assert comp.unresolved_ions and {r.resname for r in comp.unresolved_ions} == {"NA", "CL"}
    assert "ADD_IONS" not in [op.operation for op in o.manifest.plan.operations]
    ions = o.state.facets["ions"]
    assert ions.status.value == "unknown" and "role" in ions.detail and "ADD_IONS" in ions.detail
    assert any("ion role ambiguous" in w for w in o.state.warnings)

    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t)))
    ops = [it.operation for it in r.iterations if it.outcome is not None]
    assert r.stop_reason == StopReason.CONVERGED, r.message
    assert "ADD_IONS" not in ops and "VALIDATE_ION_STATE" in ops
    val = next(it for it in r.iterations if it.operation == "VALIDATE_ION_STATE" and it.outcome)
    summary = val.outcome.attestations[0]["summary"]
    assert summary["structural_ions"] == {} and set(summary["counts"]) == {"NA", "CL"}


def _far_water_project(tmp_path: Path) -> Path:
    """3PTB layout (CA + its two waters) plus HOH A 800, a retained crystallographic water 0.8 nm
    beyond every solute atom (farther than the 0.35 nm first-shell contact)."""
    root = project(tmp_path, waters=2)
    pdb = root / "complex.pdb"
    lines = pdb.read_text().splitlines()
    xyz = np.array([_xyz(l) for l in lines if l.startswith(("ATOM", "HETATM"))])
    far = xyz.max(0) + np.array([8.0, 0.0, 0.0])
    lines.insert(lines.index("END"), _het(9010, "O", "HOH", "A", 800, far, "O"))
    pdb.write_text("\n".join(lines) + "\n")
    return root


def test_r6_unbound_crystal_water_does_not_suppress_solvation(tmp_path):
    """A hydrogen-free (experimental) water is never bulk solvent, however far from the solute."""
    root = _far_water_project(tmp_path)
    from core.assembly.adapters.structure import read_structure
    c = compose(read_structure(root / "complex.pdb", "pdb"))
    assert not c.solvated and c.water_molecules == 0 and len(c.structural_waters) == 3
    assert not c.solvent_role_ambiguity
    o = reason(root, AssembleOptions(target=target()))
    assert o.state.facets["solvent"].status.value == "absent"
    assert "SOLVATE" in [op.operation for op in o.manifest.plan.operations]


@requires_gmx
def test_r6_unbound_crystal_water_is_solvated_end_to_end(tmp_path):
    """pdb2gmx gives the far water its hydrogens; the verified GENERATE_PROTEIN_TOPOLOGY provenance
    keeps it structural, so SOLVATE still runs and genion leaves all three crystal waters alone."""
    root = _far_water_project(tmp_path)
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=target())))
    ops = [it.operation for it in r.iterations if it.outcome is not None]
    assert r.stop_reason == StopReason.CONVERGED, r.message
    assert ops[0] == "GENERATE_PROTEIN_TOPOLOGY" and "SOLVATE" in ops and "ADD_IONS" in ops
    ions = next(it.outcome.result for it in r.iterations if it.operation == "ADD_IONS" and it.outcome)
    assert [b[:2] for b in ions["preserved_water_blocks"]] == [["SOL", 3]]
    comp = reason(root, AssembleOptions(mode="execute", target=target())).resolution.frontier_comp
    assert len(comp.structural_waters) == 3 and comp.structural_ion_counts() == {"CA": 1}
    assert not comp.unresolved_ions and not comp.solvent_role_ambiguity


def test_r6_sparse_unidentified_water_reading_is_reported(tmp_path):
    """Complete (hydrogenated) sparse water with no role evidence keeps the legacy bulk reading, but
    the ambiguity — which decides whether SOLVATE runs — is reported explicitly."""
    root = _far_water_project(tmp_path)
    pdb = root / "complex.pdb"
    lines = pdb.read_text().splitlines()
    o = next(l for l in lines if l[17:20] == "HOH" and int(l[22:26]) == 800)
    ox = _xyz(o)
    k = lines.index(o)
    lines[k + 1:k + 1] = [_het(9011, "H1", "HOH", "A", 800, ox + [0.957, 0, 0], "H"),
                          _het(9012, "H2", "HOH", "A", 800, ox + [-0.24, 0.927, 0], "H")]
    pdb.write_text("\n".join(lines) + "\n")
    from core.assembly.adapters.structure import read_structure
    c = compose(read_structure(pdb, "pdb"))
    assert c.solvated and "solvent role ambiguous" in c.solvent_role_ambiguity
    o = reason(root, AssembleOptions(target=target()))
    assert any("solvent role ambiguous" in w for w in o.state.warnings)
    assert "solvent role ambiguous" in o.state.facets["solvent"].detail


def test_r6_placeholder_cryst1_does_not_make_crystal_water_bulk(tmp_path):
    """A placeholder CRYST1 (1 A cell, written by many tools) is not a simulation box: it cannot
    turn two crystallographic waters into a 'dense' bulk solvent."""
    pdb = complex_pdb(tmp_path / "c.pdb", waters=2)
    pdb.write_text("CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1\n" + pdb.read_text())
    from core.assembly.adapters.structure import read_structure
    c = compose(read_structure(pdb, "pdb"))
    assert not c.solvated and len(c.structural_waters) == 2 and c.structural_ion_counts() == {"CA": 1}
