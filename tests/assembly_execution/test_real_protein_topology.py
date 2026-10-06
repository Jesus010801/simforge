"""S6a regressions on the real structures that exposed pdb2gmx's silent choices (gated).

* PTP1B  — one chain; nine generic HIS that GROMACS would protonate on its own
* HMGCoA — four chains that a GRO input would fuse into one
* DPP4   — two chains with alternate locations GROMACS would silently drop, and ten
           geometric disulfide candidates
Inputs are copied to tmp; nothing is written next to the originals.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

import core.gromacs.protein_topology as PT
from core.assembly.pipeline import AssembleOptions
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.gromacs.models import ProteinTopologyRequest
from core.transaction.models import OpStatus
from tests.gromacs._helpers import requires_gmx
from tests.gromacs._protein import oplsaa

PTP1B = Path(os.environ.get("SIMFORGE_PTP1B_PDB", "/home/jesusxd/Escritorio/PTP1B/PTP1B_clean_noAlt.pdb"))
HMGCOA = Path(os.environ.get("SIMFORGE_HMGCOA_PDB", "/home/jesusxd/Escritorio/Enzimas/HMGCoA.pdb"))
DPP4 = Path(os.environ.get("SIMFORGE_DPP4_PDB", "/home/jesusxd/Escritorio/DPP4/DPP4.pdb"))
OPLS = oplsaa()
pytestmark = [requires_gmx, pytest.mark.skipif(OPLS is None, reason="GROMACS oplsaa.ff not installed")]


def gated(path: Path):
    return pytest.mark.skipif(not path.is_file(), reason=f"{path.name} not available")


def req(**kw) -> ProteinTopologyRequest:
    base = dict(forcefield="oplsaa", forcefield_dir=str(OPLS), hydrogens="preserve", termini="charged",
                histidines="not_applicable", titratable="standard", disulfides="not_applicable", posre=True)
    base.update(kw)
    return ProteinTopologyRequest(**base)


def gen(src: Path, out: Path, r: ProteinTopologyRequest):
    out.mkdir(parents=True, exist_ok=True)
    return PT.generate_protein_topology(src, r, out, "protein")


def no_gmx(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("pdb2gmx must not run")
    monkeypatch.setattr(PT, "run_gmx", boom)


@gated(PTP1B)
def test_ptp1b_histidines_are_never_assigned_silently(tmp_path, monkeypatch):
    src = shutil.copy(PTP1B, tmp_path / "ptp1b.pdb")
    with monkeypatch.context() as m:
        no_gmx(m)
        refused = gen(Path(src), tmp_path / "r", req())
        assert refused.status == OpStatus.PRECONDITION_FAILED
        assert any(v.field == "histidines" and "9 generic HIS" in v.message for v in refused.preconditions)
    res = gen(Path(src), tmp_path / "o", req(histidines="hbond_network"))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert len(res.chains) == 1 and res.chains[0].residues == 298 and res.molecules == [["Protein_chain_A", 1]]
    assert len(res.histidines) == 9 and set(res.histidines.values()) <= {"HISD", "HISE", "HISH"}
    assert all(c.passed for c in res.checks)
    assert res.disulfide_candidates == [] and res.disulfides == []
    assert "none" == res.invocations[0].argv[res.invocations[0].argv.index("-water") + 1]


@gated(PTP1B)
def test_ptp1b_executor_generates_once(tmp_path):
    root = tmp_path / "ptp1b"
    root.mkdir()
    shutil.copy(PTP1B, root / "protein.pdb")
    t = AssemblyTarget.model_validate({
        "protein_topology": {"forcefield": "oplsaa", "termini": "charged", "histidines": "hbond_network",
                             "titratable": "standard", "posre": True},
        "solvent": {"water_include": "oplsaa.ff/spce.itp"}, "ions": {"include": "oplsaa.ff/ions.itp"}})
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), max_operations=1))
    assert [it.operation for it in r.iterations if it.outcome] == ["GENERATE_PROTEIN_TOPOLOGY"]
    assert r.iterations[0].effect["observed"] == {"protein_topology": "satisfied"}
    again = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), max_operations=1))
    assert "GENERATE_PROTEIN_TOPOLOGY" not in [it.operation for it in again.iterations if it.outcome]


@gated(HMGCOA)
def test_hmgcoa_four_chains_stay_four(tmp_path):
    src = Path(shutil.copy(HMGCOA, tmp_path / "hmgcoa.pdb"))
    res = gen(src, tmp_path / "o", req(histidines="hbond_network"))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert [c.chain for c in res.chains] == ["A", "B", "C", "D"]
    assert [c.residues for c in res.chains] == [409, 405, 404, 396]
    assert res.molecules == [[f"Protein_chain_{c}", 1] for c in "ABCD"]
    assert sorted(Path(o.path).name for o in res.outputs if "chain_topology" in o.role) == \
        [f"protein_Protein_chain_{c}.itp" for c in "ABCD"]
    assert res.chains[3].start_terminus == "PRO-NH2+"            # residue-specific menu, verified by echo


@gated(HMGCOA)
def test_hmgcoa_gro_is_rejected_before_pdb2gmx(tmp_path, monkeypatch):
    """GROMACS fuses a multi-chain GRO into one chain; S6a refuses GRO before running anything."""
    gro = tmp_path / "hmgcoa.gro"
    r = subprocess.run(["gmx", "editconf", "-f", str(HMGCOA), "-o", str(gro)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    no_gmx(monkeypatch)
    res = gen(gro, tmp_path / "o", req(histidines="hbond_network"))
    assert res.status == OpStatus.PRECONDITION_FAILED and "PDB only" in res.preconditions[0].message


@gated(DPP4)
def test_dpp4_altloc_is_resolved_explicitly(tmp_path, monkeypatch):
    src = Path(shutil.copy(DPP4, tmp_path / "dpp4.pdb"))
    with monkeypatch.context() as m:
        no_gmx(m)
        none = gen(src, tmp_path / "n", req(histidines="hbond_network", disulfides="geometric"))
        assert any("alternate locations" in v.message and "100 atoms in 12 residue" in v.message
                   for v in none.preconditions)
        tie = gen(src, tmp_path / "t", req(histidines="hbond_network", disulfides="geometric",
                                          altloc="highest_occupancy"))
        ties = [v.message for v in tie.preconditions if "tie" in v.message]
        assert any("A:59" in t for t in ties) and any("A:471" in t for t in ties)
    res = gen(src, tmp_path / "o", req(histidines="hbond_network", disulfides="geometric", altloc="A"))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.altloc_atoms_removed == 50 and [c.residues for c in res.chains] == [728, 728]
    assert len(res.disulfides) == 10 and len(res.disulfide_candidates) == 10
    assert {tuple(p) for p in res.disulfides} >= {("A:328", "A:339"), ("A:385", "A:394")}


@gated(DPP4)
def test_dpp4_disulfide_subset_is_honoured(tmp_path):
    src = Path(shutil.copy(DPP4, tmp_path / "dpp4.pdb"))
    pairs = [("A:328", "A:339"), ("B:328", "B:339")]
    res = gen(src, tmp_path / "o", req(histidines="hbond_network", disulfides="explicit", disulfide_pairs=pairs,
                                      altloc="A"))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert sorted(tuple(p) for p in res.disulfides) == sorted(pairs)
    assert "-ss" in res.invocations[0].argv and res.stdin.count("y") == 2 and res.stdin.count("n") == 8
