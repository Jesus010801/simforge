"""Regressions for the blockers the 3PTB external validation exposed (AMBER route, structural Ca2+).

One test (or group) per reproducer of the 3PTB evidence archive (07_reproducers):

* R2  AMBER's termini databases are empty: termini are the .r2b terminal building blocks, with no
      prompt and no echo (charged -> StopIteration; explicit "None" -> prompt mismatch before)
* R3  library force field + ligand with inline atomtypes + no master: atomtype namespace unknown
* R4  [ atoms ] residue numbers carrying an insertion code ("184A") were dropped by the parser
* R5  extending an existing master ignored the target's water / ion includes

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
# R5 — a complete master is extended with the target's water / ion includes
# ═══════════════════════════════════════════════════════════════════════════════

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
