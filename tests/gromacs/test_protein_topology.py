"""``generate_protein_topology`` (S6a) against real GROMACS on the small fixtures."""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

import core.gromacs.protein_topology as PT
import core.gromacs.staging as S
from core.gromacs.models import ProteinTopologyRequest
from core.transaction.models import OpStatus
from tests.gromacs._helpers import requires_gmx, staging_dirs
from tests.gromacs._protein import (
    SMALL, atoms, edit, ligand_lines, oplsaa, protonated, rename_residue, resnum, with_altloc, with_ter, write,
)

OPLS = oplsaa()
pytestmark = [requires_gmx, pytest.mark.skipif(OPLS is None, reason="GROMACS oplsaa.ff not installed")]


def req(**kw) -> ProteinTopologyRequest:
    base = dict(forcefield="oplsaa", forcefield_dir=str(OPLS), hydrogens="preserve", termini="charged",
                histidines="not_applicable", titratable="standard", disulfides="not_applicable", posre=True)
    base.update(kw)
    return ProteinTopologyRequest(**base)


def gen(src, out: Path, r: ProteinTopologyRequest, prefix="prot", **kw):
    out.mkdir(parents=True, exist_ok=True)
    return PT.generate_protein_topology(Path(src), r, out, prefix, **kw)


def checks(res) -> dict[str, bool]:
    return {c.name: c.passed for c in res.checks}


def argv(res) -> list[str]:
    return res.invocations[0].argv


def no_gmx(monkeypatch):
    """Any pdb2gmx invocation fails the test: the refusal must come first."""
    def boom(*a, **k):
        raise AssertionError("pdb2gmx must not run")
    monkeypatch.setattr(PT, "run_gmx", boom)


# ═══════════════════════════════════════════════════════════════════════════════
# basic contract
# ═══════════════════════════════════════════════════════════════════════════════

def test_single_chain_bundle(tmp_path):
    res = gen(SMALL / "single_his.pdb", tmp_path, req(histidines="hbond_network"))
    assert res.status == OpStatus.SUCCEEDED, (res.preconditions, res.checks)
    assert all(checks(res).values())
    roles = {o.role: Path(o.path).name for o in res.outputs}
    assert roles == {"output_coordinates": "prot.gro", "output_topology": "prot.top",
                     "chain_topology:A": "prot_Protein_chain_A.itp",
                     "position_restraints:A": "prot_posre_Protein_chain_A.itp"}
    top = (tmp_path / "prot.top").read_text()               # one chain = one component ITP, as for N chains
    assert '#include "prot_Protein_chain_A.itp"' in top and "[ atoms ]" not in top
    assert '#include "prot_posre_Protein_chain_A.itp"' in (tmp_path / "prot_Protein_chain_A.itp").read_text()
    a = argv(res)
    assert a[a.index("-water") + 1] == "none" and a[a.index("-merge") + 1] == "no"
    assert a[a.index("-chainsep") + 1] == "id_or_ter" and a[a.index("-ff") + 1] == "oplsaa"
    assert "-ignh" not in a and "-missing" not in a and len(res.invocations) == 1
    assert [c.chain for c in res.chains] == ["A"] and res.molecules == [["Protein_chain_A", 1]]
    assert res.histidines == {"A:25": "HISE"} and res.net_charge_e == -2.0
    assert (tmp_path / "prot.gro.provenance.json").is_file() and not staging_dirs(tmp_path)
    assert "water" not in (tmp_path / "prot.top").read_text().lower().split("[ system ]")[0].replace("-water", "")


def test_multi_chain_stays_multi_chain(tmp_path):
    res = gen(SMALL / "two_chains.pdb", tmp_path, req())
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.molecules == [["Protein_chain_A", 1], ["Protein_chain_B", 1]]
    assert [(c.chain, c.moleculetype, c.residues) for c in res.chains] == [
        ("A", "Protein_chain_A", 7), ("B", "Protein_chain_B", 9)]
    names = sorted(Path(o.path).name for o in res.outputs)
    assert names == ["prot.gro", "prot.top", "prot_Protein_chain_A.itp", "prot_Protein_chain_B.itp",
                     "prot_posre_Protein_chain_A.itp", "prot_posre_Protein_chain_B.itp"]
    top = (tmp_path / "prot.top").read_text()
    assert '#include "prot_Protein_chain_A.itp"' in top and '#include "prot_Protein_chain_B.itp"' in top
    assert '#include "prot_posre_Protein_chain_A.itp"' in (tmp_path / "prot_Protein_chain_A.itp").read_text()
    assert checks(res)["one_moleculetype_per_chain"] and checks(res)["protein_topology_coordinates_consistent"]


def test_heavy_atoms_are_invariant(tmp_path):
    from core.assembly.adapters.structure import read_gro
    res = gen(SMALL / "two_chains.pdb", tmp_path, req())
    c = next(c for c in res.checks if c.name == "heavy_atoms_preserved")
    assert c.passed and c.values["lost"] == [] and c.values["created"] == []
    assert c.values["max_deviation_nm"] <= PT.COORD_TOL_NM
    gro = read_gro(tmp_path / "prot.gro")
    assert "CD" in gro.atomname and "CD1" not in [n for n, r in zip(gro.atomname, gro.resname) if r == "ILE"]


# ═══════════════════════════════════════════════════════════════════════════════
# refusals before pdb2gmx
# ═══════════════════════════════════════════════════════════════════════════════

def test_gro_input_is_rejected_before_pdb2gmx(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    g = tmp_path / "in.gro"
    g.write_text("x\n    0\n   1.0 1.0 1.0\n")
    res = gen(g, tmp_path / "o", req())
    assert res.status == OpStatus.PRECONDITION_FAILED and "PDB only" in res.preconditions[0].message


def test_multiple_models_are_unsupported(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    lines = with_ter(atoms("single_his.pdb"))
    p = write(tmp_path / "nmr.pdb", ["MODEL        1"] + lines + ["ENDMDL", "MODEL        2"] + lines + ["ENDMDL"])
    res = gen(p, tmp_path / "o", req(histidines="hbond_network"))
    assert res.status == OpStatus.PRECONDITION_FAILED and any("MODEL" in v.message for v in res.preconditions)


def test_altloc_ambiguity_is_caught_before_pdb2gmx(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    p = write(tmp_path / "alt.pdb", with_ter(with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.5, 0.5)))
    for policy, expect in ((None, "alternate locations"), ("highest_occupancy", "tie")):
        res = gen(p, tmp_path / "o", req(histidines="hbond_network", altloc=policy))
        assert res.status == OpStatus.PRECONDITION_FAILED and any(expect in v.message for v in res.preconditions)


def test_altloc_letter_policy(tmp_path):
    p = write(tmp_path / "alt.pdb", with_ter(with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.6, 0.4)))
    res = gen(p, tmp_path / "o", req(histidines="hbond_network", altloc="B"))
    assert res.status == OpStatus.SUCCEEDED and res.altloc_atoms_removed == 1
    res2 = gen(p, tmp_path / "o2", req(histidines="hbond_network", altloc="highest_occupancy"))
    assert res2.status == OpStatus.SUCCEEDED and res2.altloc_atoms_removed == 1


def test_unknown_residue_is_unsupported(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    p = write(tmp_path / "mod.pdb", with_ter(rename_residue(atoms("two_chains.pdb"), 465, "MSE")))
    res = gen(p, tmp_path / "o", req())
    msgs = [v.message for v in res.preconditions]
    assert res.status == OpStatus.PRECONDITION_FAILED
    assert any("unknown to the force field" in m and "MSE" in m and "465" in m for m in msgs)


def test_missing_heavy_atom_is_a_precondition(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    lines = [l for l in atoms("two_chains.pdb") if not (resnum(l) == 466 and l[21] == "A" and l[12:16].strip() == "CD")]
    res = gen(write(tmp_path / "miss.pdb", with_ter(lines)), tmp_path / "o", req())
    assert res.status == OpStatus.PRECONDITION_FAILED
    (d,) = [d for d in res.diagnostics if d["kind"] == "precondition"]
    assert d["chain"] == "A" and d["residue_number"] == "466" and d["atoms"] == ["CD"]


def test_interleaved_and_linked_remainders_are_unsupported(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    lines = atoms("single_his.pdb")
    cut = max(i for i, l in enumerate(lines) if resnum(l) == 24) + 1
    res = gen(write(tmp_path / "i.pdb", lines[:cut] + ligand_lines() + lines[cut:]), tmp_path / "o",
              req(histidines="hbond_network"))
    assert any("interleaved" in v.message for v in res.preconditions)
    c = next(l for l in lines if resnum(l) == 30 and l[12:16].strip() == "CZ")
    x = float(c[30:38]) + 1.5                                  # a ligand atom 0.15 nm from PHE30 CZ
    linked = [f"HETATM 9001  C1  LIG X 901    {x:8.3f}{c[38:54]}  1.00  0.00           C"]
    res = gen(write(tmp_path / "l.pdb", with_ter(lines) + linked), tmp_path / "o2", req(histidines="hbond_network"))
    assert any("possible covalent link" in v.message for v in res.preconditions)


def test_inter_chain_disulfide_is_unsupported(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    a = atoms("disulfide.pdb")
    b = [l[:21] + "B" + l[22:] for l in a if resnum(l) == 339]             # chain B: CYS339 alone
    a = [l for l in a if resnum(l) <= 338]
    res = gen(write(tmp_path / "x.pdb", with_ter(a + b)), tmp_path / "o", req(disulfides="none"))
    assert any("inter-chain disulfide" in v.message for v in res.preconditions)


# ═══════════════════════════════════════════════════════════════════════════════
# explicit choices: histidines, titratable, termini, disulfides
# ═══════════════════════════════════════════════════════════════════════════════

def test_histidine_policy_is_required_and_never_silent(tmp_path, monkeypatch):
    for policy in ("not_applicable", "from_input_names"):
        res = gen(SMALL / "single_his.pdb", tmp_path / policy, req(histidines=policy))
        assert res.status == OpStatus.PRECONDITION_FAILED and any(v.field == "histidines" for v in res.preconditions)
    res = gen(SMALL / "single_his.pdb", tmp_path / "x", req(histidines="explicit", histidine_states={"A:25": "HISH"}))
    assert res.status == OpStatus.SUCCEEDED and res.histidines == {"A:25": "HISH"} and res.net_charge_e == -1.0
    assert checks(res)["no_automatic_histidine_assignment"]
    named = write(tmp_path / "named.pdb", with_ter(rename_residue(atoms("single_his.pdb"), 25, "HISD")))
    res = gen(named, tmp_path / "y", req(histidines="from_input_names"))
    assert res.status == OpStatus.SUCCEEDED and res.histidines == {"A:25": "HISD"}


def test_titratable_explicit_states_reach_the_topology(tmp_path):
    res = gen(SMALL / "single_his.pdb", tmp_path, req(histidines="hbond_network", titratable="explicit",
                                                       titratable_states={"A:22": "ASPH", "A:24": "ARGN"}))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.titratable_renames == {"A:22": "ASPH", "A:24": "ARGN"} and res.net_charge_e == -2.0 + 1 - 1
    a = argv(res)
    assert "-asp" in a and "-arg" in a and "-glu" in a and "-lys" not in a
    assert res.stdin == "0\n1\n0\n0\n"                       # ARG24, ASP22, ASP29, GLU26 (menu order)


def test_input_encoded_protonation_is_refused(tmp_path, monkeypatch):
    """pdb2gmx would revert ASPH to ASP without -asp ("Replaced ... to the default")."""
    no_gmx(monkeypatch)
    p = write(tmp_path / "asph.pdb", with_ter(rename_residue(atoms("single_his.pdb"), 22, "ASPH")))
    res = gen(p, tmp_path / "o", req(histidines="hbond_network"))
    assert any("encode protonation states" in v.message for v in res.preconditions)


def test_titratable_state_must_exist_in_the_force_field(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    res = gen(SMALL / "single_his.pdb", tmp_path, req(histidines="hbond_network", titratable="explicit",
                                                       titratable_states={"A:22": "GLUH"}))
    assert any(v.field == "titratable_states" for v in res.preconditions)


def test_termini_neutral_and_explicit(tmp_path):
    res = gen(SMALL / "two_chains.pdb", tmp_path / "n", req(termini="neutral"))
    assert res.status == OpStatus.SUCCEEDED
    assert [(c.start_terminus, c.end_terminus) for c in res.chains] == [("NH2", "COOH")] * 2
    assert "-ter" in argv(res) and res.net_charge_e == -4.0
    res = gen(SMALL / "two_chains.pdb", tmp_path / "e",
              req(termini="explicit", terminus_choices={"A": ("NH2", "COOH"), "B": ("NH3+", "COO-")}))
    assert [(c.start_terminus, c.end_terminus) for c in res.chains] == [("NH2", "COOH"), ("NH3+", "COO-")]
    bad = gen(SMALL / "two_chains.pdb", tmp_path / "b", req(termini="explicit", terminus_choices={"A": ("NH2", "COOH")}))
    assert bad.status == OpStatus.PRECONDITION_FAILED and any("chain B" in v.message for v in bad.preconditions)


@pytest.mark.parametrize("policy,pairs,bonded", [("geometric", [], True), ("none", [], False),
                                                 ("explicit", [("A:328", "A:339")], True)])
def test_disulfide_policies(tmp_path, policy, pairs, bonded):
    res = gen(SMALL / "disulfide.pdb", tmp_path, req(disulfides=policy, disulfide_pairs=pairs))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.disulfides == ([["A:328", "A:339"]] if bonded else [])
    assert ("-ss" in argv(res)) == (policy != "geometric")
    assert checks(res)["disulfides_as_requested"]


def test_disulfide_policy_required_and_explicit_pair_verified(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    res = gen(SMALL / "disulfide.pdb", tmp_path / "a", req())
    assert any(v.field == "disulfides" for v in res.preconditions)
    res = gen(SMALL / "disulfide.pdb", tmp_path / "b", req(disulfides="explicit", disulfide_pairs=[("A:326", "A:339")]))
    assert any("not a geometrically plausible" in v.message for v in res.preconditions)


# ═══════════════════════════════════════════════════════════════════════════════
# hydrogens / no adaptive retry
# ═══════════════════════════════════════════════════════════════════════════════

def test_preserve_and_rebuild_hydrogens(tmp_path):
    src = protonated(SMALL / "disulfide.pdb", tmp_path / "withH.pdb")
    res = gen(src, tmp_path / "p", req(disulfides="geometric", hydrogens="preserve"))
    assert res.status == OpStatus.SUCCEEDED and checks(res)["input_hydrogens_preserved"]
    assert res.hydrogens_in == res.hydrogens_out > 0 and "-ignh" not in argv(res)
    res = gen(src, tmp_path / "r", req(disulfides="geometric", hydrogens="rebuild"))
    assert res.status == OpStatus.SUCCEEDED and "-ignh" in argv(res) and res.hydrogens_out > 0


def test_no_adaptive_ignh_retry(tmp_path):
    """A hydrogen the force field does not know fails the operation once — never retried with -ignh."""
    src = protonated(SMALL / "disulfide.pdb", tmp_path / "withH.pdb")
    lines = [l for l in src.read_text().splitlines() if l.startswith("ATOM")]
    bad = edit(lines, lambda l: resnum(l) == 330 and l[12:16].strip() == "HA", lambda l: l[:12] + " HXX" + l[16:])
    res = gen(write(tmp_path / "bad.pdb", with_ter(bad)), tmp_path / "o", req(disulfides="geometric"))
    assert res.status == OpStatus.FAILED and len(res.invocations) == 1 and "-ignh" not in argv(res)
    assert not list((tmp_path / "o").glob("prot*"))
    assert Path(PT.__file__).read_text().count('"-ignh"') == 1            # one code path: hydrogens=rebuild


# ═══════════════════════════════════════════════════════════════════════════════
# outputs: posre, includes, mixed systems
# ═══════════════════════════════════════════════════════════════════════════════

def test_posre_policy_and_extra_includes(tmp_path):
    res = gen(SMALL / "two_chains.pdb", tmp_path, req(posre=False, extra_includes=["oplsaa.ff/spce.itp",
                                                                                   "oplsaa.ff/ions.itp"]))
    assert res.status == OpStatus.SUCCEEDED
    assert not list(tmp_path.glob("*posre*")) and all(c.posre is None for c in res.chains)
    top = (tmp_path / "prot.top").read_text()
    for itp in ("prot_Protein_chain_A.itp", "prot_Protein_chain_B.itp"):
        assert "POSRES" not in (tmp_path / itp).read_text()
    assert top.index('#include "oplsaa.ff/spce.itp"') < top.index("[ system ]")
    assert checks(res)["includes_resolve"] and checks(res)["no_position_restraints"]


def test_project_local_forcefield_include_is_relative(tmp_path):
    proj = tmp_path / "proj"
    proj.mkdir()
    shutil.copytree(OPLS, proj / "oplsaa.ff")
    art = proj / "artifacts"
    res = gen(SMALL / "single_his.pdb", art, req(histidines="hbond_network", forcefield_dir=str(proj / "oplsaa.ff")))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert '#include "../oplsaa.ff/forcefield.itp"' in (art / "prot.top").read_text()


def test_mixed_contiguous_protein_and_trailing_ligand(tmp_path):
    p = write(tmp_path / "mixed.pdb", with_ter(atoms("single_his.pdb")) + ligand_lines())
    res = gen(p, tmp_path / "o", req(histidines="hbond_network"))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.remainder_atoms == 2 and checks(res)["remainder_unchanged"]
    tail = (tmp_path / "o/prot.gro").read_text().splitlines()[-3:-1]
    assert [l[5:15].split() for l in tail] == [["LIG", "C1"], ["LIG", "O1"]]
    assert res.molecules == [["Protein_chain_A", 1]]           # the ligand keeps its own topology


# ═══════════════════════════════════════════════════════════════════════════════
# transaction: echo verification, rollback, reuse, stale input
# ═══════════════════════════════════════════════════════════════════════════════

def test_echo_mismatch_fails_with_staging_kept(tmp_path, monkeypatch):
    """If the precomputed answers do not produce what was requested, nothing is promoted."""
    real = PT._terminus_choice

    def lying(plan, request, ch, kind):
        choice, menu = real(plan, request, ch, kind)
        return choice, list(reversed(menu[:-1])) + ["None"]   # answers index into a wrong menu
    monkeypatch.setattr(PT, "_terminus_choice", lying)
    out = tmp_path / "o"
    res = gen(SMALL / "two_chains.pdb", out, req(termini="neutral"))
    assert res.status == OpStatus.FAILED and not checks(res)["termini_as_requested"]
    assert res.staging_dir and Path(res.staging_dir).is_dir() and not list(out.glob("prot*"))


def test_promotion_failure_rolls_back_the_whole_bundle(tmp_path, monkeypatch):
    calls = {"n": 0}
    real = S._replace

    def flaky(a, b):
        calls["n"] += 1
        if calls["n"] == 3:
            raise OSError("disk full")
        return real(a, b)
    monkeypatch.setattr(S, "_replace", flaky)
    out = tmp_path / "o"
    out.mkdir()
    res = gen(SMALL / "two_chains.pdb", out, req())
    assert res.status == OpStatus.FAILED and "rolled back" in " ".join(res.warnings)
    assert not list(out.glob("prot*"))
    assert sorted(p.name for p in out.iterdir() if not p.name.startswith(".simforge-staging")) == []


def test_reuse_and_stale_input(tmp_path):
    src = tmp_path / "in.pdb"
    shutil.copy(SMALL / "two_chains.pdb", src)
    out = tmp_path / "o"
    first = gen(src, out, req())
    again = gen(src, out, req(), reuse=True)
    assert first.status == OpStatus.SUCCEEDED and again.status == OpStatus.REUSED
    src.write_text(src.read_text().replace("ATOM      1  N   LEU A 462      -3.932",
                                           "ATOM      1  N   LEU A 462      -3.933"))
    stale = gen(src, out, req(), reuse=True)
    assert stale.status == OpStatus.PRECONDITION_FAILED
    assert any("refusing to overwrite" in v.message for v in stale.preconditions)
    assert any("input structure changed" in w for w in stale.warnings)


# ═══════════════════════════════════════════════════════════════════════════════
# residue identity: (chain, number, insertion code)
# ═══════════════════════════════════════════════════════════════════════════════

def test_insertion_code_residues_stay_distinct(tmp_path):
    """ILE 467 and ILE 467A share number and name: GRO / [ atoms ] cannot tell them apart, so the
    chain is renumbered explicitly and the mapping recorded — never collapsed by number."""
    from core.assembly.adapters.structure import read_gro
    res = gen(SMALL / "insertion_codes.pdb", tmp_path, req())
    assert res.status == OpStatus.SUCCEEDED, (res.preconditions, res.checks)
    assert res.chains[0].residues == 7
    assert res.residue_numbering == {"A:464A": 465, "A:464B": 466, "A:467A": 468}
    gro = read_gro(tmp_path / "prot.gro")
    assert [(r.resnum, r.resname) for r in gro.residues()] == [
        (462, "LEU"), (463, "SER"), (464, "ASP"), (465, "ALA"), (466, "GLU"), (467, "ILE"), (468, "ILE")]
    c = next(c for c in res.checks if c.name == "heavy_atoms_preserved")
    assert c.passed and c.values["residue_mapping_mismatch"] == [] and c.values["max_deviation_nm"] <= PT.COORD_TOL_NM
    # the CA of input ILE 467A is the CA of output residue 468, not of 467
    ca_in = next(l for l in atoms("insertion_codes.pdb") if l[22:27] == " 467A" and l[12:16] == " CA ")
    r468 = next(r for r in gro.residues() if r.resnum == 468)
    i = r468.start + gro.atomname[r468.start:r468.end].index("CA")
    assert abs(gro.coords[i][0] - float(ca_in[30:38]) / 10) < 1e-3


def test_insertion_code_choices_address_the_right_residue(tmp_path):
    res = gen(SMALL / "insertion_codes.pdb", tmp_path, req(titratable="explicit",
                                                           titratable_states={"A:464B": "GLUH"}))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert res.titratable_renames == {"A:464B": "GLUH"}            # GLU 464B, not ASP 464
    bad = gen(SMALL / "insertion_codes.pdb", tmp_path / "x", req(titratable="explicit",
                                                                 titratable_states={"A:464C": "GLUH"}))
    assert any("A:464C" in v.message for v in bad.preconditions)


def test_insertion_code_heavy_atom_checks_do_not_cross_match(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    lines = [l for l in atoms("insertion_codes.pdb") if not (l[22:27] == " 467A" and l[12:16].strip() == "CD1")]
    res = gen(write(tmp_path / "m.pdb", with_ter(lines)), tmp_path / "o", req())
    (d,) = [d for d in res.diagnostics if d["kind"] == "precondition"]
    assert d["residue_number"] == "467A" and d["atoms"] == ["CD"]          # ILE 467 is complete


def test_repeated_residue_identity_is_unsupported(tmp_path, monkeypatch):
    no_gmx(monkeypatch)
    lines = atoms("two_chains.pdb")
    a = [l for l in lines if l[21] == "A"]
    dup = a + [l for l in a if resnum(l) == 463]                          # SER 463 appears twice
    res = gen(write(tmp_path / "d.pdb", with_ter(dup)), tmp_path / "o", req())
    assert any("A:463 occurs more than once" in v.message for v in res.preconditions)


# ═══════════════════════════════════════════════════════════════════════════════
# component mode (an existing system master describes the other components)
# ═══════════════════════════════════════════════════════════════════════════════

def test_component_mode_promotes_no_master(tmp_path):
    p = write(tmp_path / "mixed.pdb", with_ter(atoms("single_his.pdb")) + ligand_lines())
    res = gen(p, tmp_path / "o", req(histidines="hbond_network", system_master=False))
    assert res.status == OpStatus.SUCCEEDED, res.checks
    assert sorted(o.role for o in res.outputs) == ["chain_topology:A", "output_coordinates", "position_restraints:A"]
    assert not (tmp_path / "o/prot.top").exists() and res.pdb2gmx_master_sha256
    assert checks(res)["protein_topology_coordinates_consistent"] and checks(res)["remainder_unchanged"]
    refused = gen(p, tmp_path / "x", req(histidines="hbond_network", system_master=False,
                                         extra_includes=["oplsaa.ff/spce.itp"]))
    assert refused.status == OpStatus.PRECONDITION_FAILED


# ═══════════════════════════════════════════════════════════════════════════════
# unexpected prompt -> bounded, typed failure (fake gmx; no real timeout wait)
# ═══════════════════════════════════════════════════════════════════════════════

FAKE_GMX = """#!/bin/sh
if [ "$1" = "--version" ]; then echo "GROMACS version:    fake"; exit 0; fi
echo "Which LYSINE type do you want for residue 1"
while true; do echo "Type a number:"; sleep 0.05; done
"""


def test_unexpected_prompt_times_out_as_failed(tmp_path):
    fake = tmp_path / "gmx"
    fake.write_text(FAKE_GMX)
    fake.chmod(0o755)
    out = tmp_path / "o"
    res = gen(SMALL / "two_chains.pdb", out, req(), gmx=str(fake), timeout_s=1.0)
    assert res.status == OpStatus.FAILED and "timed out" in " ".join(res.warnings)
    assert res.invocations[0].returncode == 124
    assert not list(out.glob("prot*")) and res.staging_dir and Path(res.staging_dir).is_dir()


def test_resolved_request_does_not_reach_the_timeout(tmp_path):
    res = gen(SMALL / "two_chains.pdb", tmp_path, req())
    assert res.status == OpStatus.SUCCEEDED
    assert res.invocations[0].returncode == 0 and res.invocations[0].duration_s < PT.PDB2GMX_TIMEOUT_S / 10
    assert not any("timed out" in w for w in res.warnings)
