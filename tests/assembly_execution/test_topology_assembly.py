"""ASSEMBLE_TOPOLOGY as a component-agnostic operation (S6a2), driven by the fixed point.

Existing partial masters (membrane / ligand / membrane + ligand) + protein components generated
by S6a; nothing in the implementation is protein-specific — the protein is simply the missing
component here because S6a is what produces first-class components from a PDB.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest

from core.assembly.adapters.topology import clear_cache, parse_topology
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.provenance import gromacs_data_prefix

from tests.assembly_execution.conftest import journal, tree_hash
from tests.assembly_execution.test_protein_bindings import (
    EM_MDP, FULL, LIG_ITP, SOLVENT, _lipid_lines, _master, membrane_project,
)
from tests.gromacs._helpers import requires_gmx
from tests.gromacs._protein import atoms, ligand_lines, oplsaa, with_ter, write

pytestmark = [requires_gmx, pytest.mark.skipif(oplsaa() is None, reason="GROMACS oplsaa.ff not installed")]
ART = ".simforge/assembly/artifacts"


def target(**kw) -> AssemblyTarget:
    return AssemblyTarget.model_validate({**SOLVENT, "protein_topology": dict(FULL), **kw})


def run(root, t=None, **kw):
    return execute(root, ExecuteOptions(assemble=AssembleOptions(target=t or target()), **kw))


def ops(r):
    return [it.operation for it in r.iterations if it.outcome is not None]


def started(root, op):
    return [e for e in journal(root) if e["event"] == "OPERATION_STARTED" and e.get("operation") == op]


def observe(root, t=None, decisions=None):
    return reason(root, AssembleOptions(mode="execute", target=t or target(), decisions=dict(decisions or {})))


def top_of(root, rel):
    clear_cache()
    return parse_topology(root / rel, project_root=(root / rel).parent, data_dir=gromacs_data_prefix())


def assembled(r):
    it = next(it for it in r.iterations if it.operation == "ASSEMBLE_TOPOLOGY" and it.outcome is not None)
    return it, it.outcome.result


def project(tmp_path, name, pdb_lines, includes, molecules, files=()) -> Path:
    root = tmp_path / name
    root.mkdir()
    write(root / "protein.pdb", pdb_lines)
    for f in files:
        if f == "topol_DPP.itp":
            from tests.assembly import _toy
            _toy.membrane_itp(root / f)
        elif f == "lig.itp":
            (root / f).write_text(LIG_ITP)
    _master(root / "topol.top", includes, molecules)
    return root


NEAR_LIG = ligand_lines(x_ang=10.0)                         # 1.2 nm from the protein, inside a small box


# ═══════════════════════════════════════════════════════════════════════════════
# partial masters + generated protein components
# ═══════════════════════════════════════════════════════════════════════════════

def test_membrane_master_is_extended_and_dpp_stays_one_molecule(tmp_path):
    root = membrane_project(tmp_path)
    before = (root / "topol.top").read_bytes()
    r = run(root, max_operations=2)
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY", "ASSEMBLE_TOPOLOGY"], r.message
    it, asm = assembled(r)
    assert asm["mode"] == "extend_existing_master" and asm["molecules_before"] == [["DPP", 1]]
    assert asm["molecules_after"] == [["Protein_chain_A", 1], ["DPP", 1]]          # 8 lipid residues, DPP 1
    assert asm["covered_atoms"] == asm["n_atoms"] and asm["molecules_reconstructed"]
    assert it.effect["observed"]["master_topology"] == "satisfied"
    assert (root / "topol.top").read_bytes() == before                             # never edited
    new = it.outcome.outputs[0]["path"]
    t = top_of(root, new)
    assert not t.missing_includes and t.molecules == [("Protein_chain_A", 1), ("DPP", 1)]
    itp = next(Path(f) for f in t.files_read if f.endswith("_Protein_chain_A.itp"))
    posre = next(l.split('"')[1] for l in itp.read_text().splitlines() if l.startswith("#include"))
    assert (itp.parent / posre).is_file()                                          # posre still resolves
    o = observe(root)
    assert o.resolution.record(o.state.frontier.topology).path == new
    assert o.state.facets["master_topology"].status.value == "satisfied"
    old = {a.path: a for a in o.manifest.artifacts}["topol.top"]
    assert old.status.value == "superseded" and "verified lineage ancestor" in old.status_reason
    assert not [d for d in o.resolution.decisions if d.id == "frontier_topology"]


def test_two_chain_protein_is_integrated_in_coordinate_order(tmp_path):
    root = project(tmp_path, "two", with_ter(atoms("two_chains.pdb")) + _lipid_lines(), ["topol_DPP.itp"],
                   [("DPP", 1)], files=["topol_DPP.itp"])
    r = run(root, target(protein_topology={**FULL, "histidines": None}), max_operations=2)
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY", "ASSEMBLE_TOPOLOGY"], r.message
    _, asm = assembled(r)
    assert asm["molecules_after"] == [["Protein_chain_A", 1], ["Protein_chain_B", 1], ["DPP", 1]]
    t = top_of(root, asm["outputs"][0]["path"])
    chain_itps = [Path(f) for f in t.files_read if "_Protein_chain_" in f and "posre" not in f]
    assert len(chain_itps) == 2
    for itp in chain_itps:
        posre = [l.split('"')[1] for l in itp.read_text().splitlines() if l.startswith("#include")]
        assert len(posre) == 1 and (itp.parent / posre[0]).is_file()


def test_ligand_master_extended_then_preparation_continues(tmp_path):
    root = project(tmp_path, "lig", with_ter(atoms("single_his.pdb")) + NEAR_LIG,
                   ["lig.itp", "oplsaa.ff/spce.itp", "oplsaa.ff/ions.itp"], [("LIG", 1)], files=["lig.itp"])
    (root / "em.mdp").write_text(EM_MDP)
    before = (root / "topol.top").read_bytes()
    t = target(box={"mode": "padding", "padding_nm": 1.0, "recenter": "geometric"},
               ions={**SOLVENT["ions"], "neutralize": True, "concentration_M": 0.15,
                     "concentration_basis": "box_volume", "cation": "NA", "anion": "CL", "seed": 7,
                     "mdp": "SIMFORGE_DEFAULT_IONIZATION"},
               preflight={"mdp": "em.mdp"})
    r = run(root, t)
    assert r.stop_reason == StopReason.CONVERGED, r.message
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY", "ASSEMBLE_TOPOLOGY", "NORMALIZE_BOX", "SOLVATE", "ADD_IONS",
                      "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT"]
    _, asm = assembled(r)
    assert asm["molecules_after"] == [["Protein_chain_A", 1], ["LIG", 1]]
    assert asm["component_charges_e"]["LIG"] == 0.0                                # ligand unchanged
    assert (root / "topol.top").read_bytes() == before
    again = run(root, t)
    assert again.stop_reason == StopReason.NOTHING_TO_DO and again.operations_executed == 0


def test_membrane_and_ligand_master_keep_their_representations(tmp_path):
    root = project(tmp_path, "memlig", with_ter(atoms("single_his.pdb")) + _lipid_lines() + NEAR_LIG,
                   ["topol_DPP.itp", "lig.itp"], [("DPP", 1), ("LIG", 1)], files=["topol_DPP.itp", "lig.itp"])
    r = run(root, max_operations=2)
    _, asm = assembled(r)
    assert asm["molecules_after"] == [["Protein_chain_A", 1], ["DPP", 1], ["LIG", 1]]
    t = top_of(root, asm["outputs"][0]["path"])
    old = top_of(root, "topol.top")
    for name in ("DPP", "LIG"):
        a, b = t.moleculetype(name), old.moleculetype(name)
        assert [(x.name, x.atype, x.charge) for x in a.atoms] == [(x.name, x.atype, x.charge) for x in b.atoms]
        assert a.source == b.source                                               # same file, included in place


# ═══════════════════════════════════════════════════════════════════════════════
# idempotency, lineage, edited descendants
# ═══════════════════════════════════════════════════════════════════════════════

def test_second_run_assembles_nothing(tmp_path):
    root = membrane_project(tmp_path)
    run(root, max_operations=2)
    art = sorted(p.name for p in (root / ART).iterdir())
    again = run(root, max_operations=2)
    assert "ASSEMBLE_TOPOLOGY" not in ops(again) and "GENERATE_PROTEIN_TOPOLOGY" not in ops(again)
    assert sorted(p.name for p in (root / ART).iterdir()) == art                    # zero topology writes
    assert len(started(root, "ASSEMBLE_TOPOLOGY")) == 1


def test_edited_descendant_loses_its_lineage(tmp_path):
    root = membrane_project(tmp_path)
    r = run(root, max_operations=2)
    new = root / assembled(r)[1]["outputs"][0]["path"]
    new.write_text(new.read_text() + "; edited by hand\n")                          # still reproduces the system
    o = observe(root)
    old = {a.path: a for a in o.manifest.artifacts}["topol.top"]
    assert "verified lineage ancestor" not in old.status_reason                    # no lineage claim any more
    o = observe(root)
    assert o.resolution.record(o.state.frontier.topology).path == str(new.relative_to(root))   # by evidence only
    broken = new.read_text().splitlines()
    k = max(i for i, l in enumerate(broken) if l.startswith("DPP"))
    broken[k] = "DPP                 2"                                            # no longer reproduces
    new.write_text("\n".join(broken) + "\n")
    arts = sorted(p.name for p in (root / ART).iterdir())
    r = run(root, max_operations=1)
    o = observe(root)
    dec = [d for d in o.resolution.decisions if d.id == "frontier_topology"]
    assert dec and dec[0].resolved_key is None                     # two masters compete: asked, not preferred
    assert r.stop_reason == StopReason.DECISION_REQUIRED and "ASSEMBLE_TOPOLOGY" not in ops(r)
    assert sorted(p.name for p in (root / ART).iterdir()) == arts


# ═══════════════════════════════════════════════════════════════════════════════
# refusals (zero writes)
# ═══════════════════════════════════════════════════════════════════════════════

def _alias(src: Path, dst_dir: Path, name: str, edit=lambda t: t) -> Path:
    """A copy of a generated chain ITP (and its restraints file) under another moleculetype name."""
    posre = next(l.split('"')[1] for l in src.read_text().splitlines() if l.startswith("#include"))
    if not (dst_dir / posre).exists():
        (dst_dir / posre).write_text((src.parent / posre).read_text())
    out = dst_dir / f"{name}.itp"
    text = re.sub(r"(?m)^(Protein_chain_A)(\s+\d+)", lambda m: name + m.group(2), src.read_text(), count=1)
    out.write_text(edit(text))
    return out


def _bump_first_charge(text: str) -> str:
    lines = text.splitlines()
    k = next(i for i, l in enumerate(lines) if l.strip() and l.split()[0] == "1" and "opls_" in l)
    f = lines[k].split()
    f[6] = f"{float(f[6]) + 0.05:.4f}"
    lines[k] = " ".join(f)
    return "\n".join(lines) + "\n"


def test_verified_relationship_wins_over_equivalent_alternative(tmp_path):
    """The S6a sidecar binds its chain ITP to the atoms of its coordinates: that relationship is used
    even though an equivalent definition would come first in name order."""
    root = membrane_project(tmp_path)
    run(root, max_operations=1)                                                     # GENERATE only
    gen = next(p for p in (root / ART).glob("generate-protein-topology-*_Protein_chain_A.itp") if "_posre_" not in p.name)
    _alias(gen, root, "Protein_aaa")                                                # equivalent, sorts first
    r = run(root, max_operations=1)
    assert ops(r) == ["ASSEMBLE_TOPOLOGY"], r.message
    _, asm = assembled(r)
    assert asm["molecules_after"][0] == ["Protein_chain_A", 1]
    (ev,) = asm["request"]["component_assignments"]
    assert ev["evidence"] == "verified_component_relationship" and ev["topology"] == gen.name


def _unrelated_copy(tmp_path) -> tuple[Path, Path]:
    """The generated system copied into a fresh project: same files, no provenance relationship."""
    src = membrane_project(tmp_path)
    run(src, max_operations=1)
    root = tmp_path / "copy"
    root.mkdir()
    for f in ("topol.top", "topol_DPP.itp"):
        shutil.copy(src / f, root / f)
    gro = next((src / ART).glob("generate-protein-topology-*.gro"))
    shutil.copy(gro, root / "system.gro")
    itp = next(p for p in (src / ART).glob("generate-protein-topology-*_Protein_chain_A.itp") if "_posre_" not in p.name)
    return root, _alias(itp, root, "Protein_chain_A")


def test_unrelated_non_equivalent_definitions_are_a_decision(tmp_path):
    root, chain = _unrelated_copy(tmp_path)
    _alias(chain, root, "Protein_alt", _bump_first_charge)                          # different charge
    before = tree_hash(root)
    r = run(root, max_operations=1)
    assert r.stop_reason == StopReason.DECISION_REQUIRED and ops(r) == []
    (d,) = [d for d in r.decisions if d["id"].startswith("component_topology:")]
    assert len(d["options"]) == 2
    assert not (root / ART).exists() or not list((root / ART).glob("assemble-topology-*"))
    assert tree_hash(root) == before
    alt = next(o["key"] for o in d["options"] if "Protein_alt" in o["label"])
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=target()), decide={d["id"]: alt},
                                     max_operations=1))
    assert ops(r) == ["ASSEMBLE_TOPOLOGY"], r.message
    assert assembled(r)[1]["molecules_after"][0] == ["Protein_alt", 1]


def test_unrelated_equivalent_definitions_are_assigned_and_recorded(tmp_path):
    root, chain = _unrelated_copy(tmp_path)
    _alias(chain, root, "Protein_aaa")                                              # same Hamiltonian
    r = run(root, max_operations=1)
    assert ops(r) == ["ASSEMBLE_TOPOLOGY"], r.message
    _, asm = assembled(r)
    (ev,) = asm["request"]["component_assignments"]
    assert ev["evidence"] == "equivalent_component_assignment" and ev["chosen"] == "Protein_aaa"
    assert {n for n, _ in ev["candidates"]} == {"Protein_aaa", "Protein_chain_A"} and ev["ordering_rule"]


def test_missing_component_topology_blocks(tmp_path):
    root = project(tmp_path, "nolig", with_ter(atoms("single_his.pdb")) + _lipid_lines() + NEAR_LIG,
                   ["topol_DPP.itp"], [("DPP", 1)], files=["topol_DPP.itp"])
    r = run(root)
    assert ops(r) == ["GENERATE_PROTEIN_TOPOLOGY"]
    assert r.stop_reason == StopReason.BLOCKED and "LIG" in r.message and "nothing is guessed" in r.message
    assert not list((root / ART).glob("assemble-topology-*"))


def test_incoherent_master_is_not_extended(tmp_path):
    root = membrane_project(tmp_path)
    (root / "topol.top").write_text((root / "topol.top").read_text().replace("DPP             1",
                                                                             "DPP             2"))
    before = (root / "topol.top").read_bytes()
    r = run(root)
    assert "ASSEMBLE_TOPOLOGY" not in ops(r) and r.stop_reason == StopReason.BLOCKED
    o = observe(root)
    f = o.state.facets["membrane_topology"]
    assert f.status.value == "inconsistent" and "claims the membrane" in f.detail          # never repaired
    assert (root / "topol.top").read_bytes() == before


def test_forcefield_mismatch_is_refused_at_assembly(tmp_path):
    """Protein components produced with OPLS-AA (provenance) next to a master in another force field."""
    from core.gromacs.models import ProteinTopologyRequest
    from core.gromacs.protein_topology import generate_protein_topology
    root = membrane_project(tmp_path)
    (root / "topol.top").write_text((root / "topol.top").read_text().replace("oplsaa.ff", "amber99sb-ildn.ff"))
    req = ProteinTopologyRequest(forcefield="oplsaa", forcefield_dir=str(oplsaa()), hydrogens="preserve",
                                 termini="charged", histidines="hbond_network", titratable="standard",
                                 disulfides="not_applicable", posre=True, system_master=False)
    assert generate_protein_topology(root / "protein.pdb", req, root, "prot").status.value == "succeeded"
    r = run(root)
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "force field" in r.message, r.message
    assert ops(r) == [] and not list((root / ART).glob("assemble-topology-*"))
