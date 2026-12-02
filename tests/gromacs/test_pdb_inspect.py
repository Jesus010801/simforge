"""Pure PDB / force-field inspection used by S6a (no GROMACS execution)."""
from __future__ import annotations

import pytest

from core.assembly.adapters.structure import read_pdb as s1_read_pdb
from core.gromacs import pdb_inspect as PI
from tests.gromacs._protein import (
    SMALL, atoms, ligand_lines, oplsaa, resnum, with_altloc, with_ter, write,
)

OPLS = oplsaa()
needs_opls = pytest.mark.skipif(OPLS is None, reason="GROMACS oplsaa.ff not installed")


def test_chains_follow_chain_ids_and_ter():
    st = PI.read_pdb(SMALL / "two_chains.pdb")
    chains = PI.chains(st, list(range(len(st.residues))))
    assert [c.label for c in chains] == ["A", "B"] and [len(c.residues) for c in chains] == [7, 9]
    assert all(not PI.chain_breaks(st, c) for c in chains)


def test_chain_break_is_detected(tmp_path):
    lines = [l for l in atoms("single_his.pdb") if resnum(l) != 26]           # drop GLU26: a gap
    st = PI.read_pdb(write(tmp_path / "gap.pdb", with_ter(lines)))
    (ch,) = PI.chains(st, list(range(len(st.residues))))
    assert any("A:25" in b and "A:27" in b for b in PI.chain_breaks(st, ch))


def test_s1_adapter_reports_altloc_occupancy_and_models(tmp_path):
    lines = with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.6, 0.4)
    p = write(tmp_path / "alt.pdb", ["MODEL        1"] + with_ter(lines) + ["ENDMDL", "MODEL        2"]
              + with_ter(lines) + ["ENDMDL"])
    view = s1_read_pdb(p)
    assert view.n_models == 2
    assert sum(1 for a in view.altloc if a) == 2 and 0.6 in view.occupancy
    assert any("altloc" in w for w in view.warnings) and any("MODEL" in w for w in view.warnings)
    st = PI.read_pdb(p)
    assert st.n_models == 2 and len(st.altloc_atoms) == 2          # only the first model is represented


@pytest.mark.parametrize("policy,kept_alt,problem", [
    (None, None, "alternate locations"), ("A", "A", None), ("B", "B", None), ("C", None, "C"),
    ("highest_occupancy", "A", None)])
def test_altloc_policies(tmp_path, policy, kept_alt, problem):
    st = PI.read_pdb(write(tmp_path / "alt.pdb", with_ter(with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.6, 0.4))))
    keep, problems = PI.resolve_altloc(st, policy)
    if problem:
        assert keep is None and any(problem in p for p in problems)
    else:
        assert not problems
        alts = {st.atoms[i].altloc for i in keep if st.atoms[i].altloc}
        assert alts == {kept_alt} and len(keep) == len(st.atoms) - 1


def test_highest_occupancy_tie_is_never_broken(tmp_path):
    st = PI.read_pdb(write(tmp_path / "tie.pdb", with_ter(with_altloc(atoms("single_his.pdb"), 23, "CD1", 0.5, 0.5))))
    keep, problems = PI.resolve_altloc(st, "highest_occupancy")
    assert keep is None and any("tie" in p for p in problems)


@needs_opls
def test_terminus_menus_replicate_pdb2gmx():
    ff = PI.load_forcefield(OPLS)
    assert ff.terminus_menu("GLU", "start") == ["NH3+", "ZWITTERION_NH3+", "NH2", "None"]
    assert ff.terminus_menu("PRO", "end") == ["PRO-COO-", "PRO-ZWITTERION_COO-", "None"]
    assert ff.terminus_menu("GLY", "start")[0] == "GLY-NH3+"
    assert ff.histidine_states() == ["HISD", "HISE", "HISH"]


@needs_opls
def test_xlateat_names_are_applied_before_heavy_atom_checks():
    """ILE CD1 is CD in OPLS: not a missing/unexpected atom (pdb2gmx renames it)."""
    from core.provenance import gromacs_data_prefix
    ff = PI.load_forcefield(OPLS, gromacs_data_prefix())
    assert ff.translate("ILE", "CD1") == "CD"
    st = PI.read_pdb(SMALL / "two_chains.pdb")
    ile = next(r for r in st.residues if r.resname == "ILE")
    assert PI.heavy_atom_problems(st, ile, "ILE", ff, set(range(len(st.atoms))), c_terminal=False) == ([], [])


def test_disulfide_candidates_use_the_specbond_window():
    st = PI.read_pdb(SMALL / "disulfide.pdb")
    idx = list(range(len(st.residues)))
    cands = PI.disulfide_candidates(st, idx, {k: "A" for k in idx}, set(range(len(st.atoms))))
    assert [(a, b, s) for a, b, _, s in cands] == [("A:328", "A:339", True)]
    assert 0.18 <= cands[0][2] <= 0.22


@needs_opls
def test_layout_contiguous_remainder_and_interleaving(tmp_path):
    ff = PI.load_forcefield(OPLS)
    lines = atoms("single_his.pdb")
    mixed = PI.read_pdb(write(tmp_path / "m.pdb", with_ter(lines) + ligand_lines()))
    lay = PI.classify_layout(mixed, ff)
    assert lay.contiguous and len(lay.remainder) == 1 and not lay.problems
    cut = max(i for i, l in enumerate(lines) if resnum(l) == 24) + 1      # at a residue boundary
    inter = PI.read_pdb(write(tmp_path / "i.pdb", lines[:cut] + ligand_lines() + lines[cut:]))
    assert any("interleaved" in p for p in PI.classify_layout(inter, ff).problems)
