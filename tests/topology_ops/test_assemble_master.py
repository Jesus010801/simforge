"""Component tiling + ``assemble_master_topology`` on the S5c toy system (no GROMACS needed)."""
from __future__ import annotations

from pathlib import Path

import pytest

import core.transaction.files as TF
from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import clear_cache, parse_topology
from core.assembly.component_assembly import Candidate, tile_components
from core.topology_ops.assemble import AssembleMasterRequest, assemble_master_topology
from core.transaction.models import OpStatus
from tests.assembly import _toy

FULL = ["tol_atomtypes.itp", "topol_Protein_chain_A.itp", "topol_DPP.itp", "tol.itp",
        "toyff.ff/water.itp", "toyff.ff/ions.itp"]


@pytest.fixture
def toy(tmp_path) -> Path:
    """Protein + DPP (8 lipid residues, ONE moleculetype) + parameterized TOL, complete master."""
    root = tmp_path / "toy"
    _toy.build(root, ligand="integrated", master=True)
    (root / "posre_Protein_chain_A.itp").write_text(        # the toy ITP's conditional include, made real
        "[ position_restraints ]\n" + "".join(f"{i} 1 1000 1000 1000\n" for i in range(1, 33)))
    return root


def master(root: Path, name: str, molecules, includes) -> Path:
    _toy.master_top(root / name, molecules, includes)
    return root / name


def parse(p: Path):
    clear_cache()
    return parse_topology(p, project_root=p.parent)


def cands(root: Path, *files: str) -> list[Candidate]:
    out = []
    for f in files:
        for mt in parse(root / f).moleculetypes:
            out.append(Candidate(mt, Path(mt.source).resolve(), False))
    return out


# ═══════════════════════════════════════════════════════════════════════════════
# tiling (pure)
# ═══════════════════════════════════════════════════════════════════════════════

def test_missing_first_block_keeps_dpp_one_molecule(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])
    t = tile_components(read_gro(toy / "system.gro"), parse(part), cands(toy, "topol_Protein_chain_A.itp"))
    assert t.molecules == [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]          # DPP 1, not 8
    assert [p.name for p in t.new_sources] == ["topol_Protein_chain_A.itp"]
    assert not (t.uncovered or t.ambiguous or t.master_incoherent or t.name_conflicts)


def test_missing_middle_block_is_placed_by_coordinates_not_appended(toy):
    part = master(toy, "part.top", [("Protein_chain_A", 1), ("TOL", 1)],
                  ["tol_atomtypes.itp", "topol_Protein_chain_A.itp", "tol.itp"])
    t = tile_components(read_gro(toy / "system.gro"), parse(part), cands(toy, "topol_DPP.itp"))
    assert t.molecules == [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]


def test_incoherent_master_is_detected(toy):
    bad = master(toy, "bad.top", [("Protein_chain_A", 1), ("DPP", 2)], ["topol_Protein_chain_A.itp", "topol_DPP.itp"])
    t = tile_components(read_gro(toy / "system.gro"), parse(bad), cands(toy, "tol.itp"))
    assert t.master_incoherent and "DPP" in t.master_incoherent


def test_missing_definition_is_uncovered(toy):
    part = master(toy, "part.top", [("DPP", 1)], ["topol_DPP.itp"])
    t = tile_components(read_gro(toy / "system.gro"), parse(part), [])
    assert t.uncovered and t.uncovered[0]["resname"] == "ALA" and t.uncovered[0]["residues"] == 8


def _variant(toy: Path, name: str, edit=lambda t: t) -> str:
    text = (toy / "topol_Protein_chain_A.itp").read_text().replace("Protein_chain_A  3", f"{name}  3")
    (toy / f"{name}.itp").write_text(edit(text))
    return f"{name}.itp"


def _tile_two(toy: Path, other: str, pins=None):
    part = master(toy, "part.top", [("DPP", 1)], ["topol_DPP.itp"])
    return tile_components(read_gro(toy / "system.gro"), parse(part),
                           cands(toy, "topol_Protein_chain_A.itp", other), pins)


def _first(text: str, section: str, edit) -> str:
    lines, cur = text.splitlines(), None
    for i, l in enumerate(lines):
        if l.strip().startswith("["):
            cur = l.strip("[] ").lower()
        elif cur == section and l.strip() and not l.startswith(";"):
            lines[i] = edit(l)
            break
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize("what,edit", [
    ("charge", lambda t: _first(t, "atoms", lambda l: l.replace("    0.0000 ", "    0.1000 ", 1))),
    ("mass", lambda t: _first(t, "atoms", lambda l: l.replace("14.0067", "15.0000"))),
    ("atomtype", lambda t: _first(t, "atoms", lambda l: l.replace("opls_001", "opls_003"))),
    ("bonded parameter", lambda t: _first(t, "bonds", lambda l: l + " 0.1100 300000.0")),
    ("extra exclusion", lambda t: t + "\n[ exclusions ]\n1 5\n"),
])
def test_same_atom_sequence_but_different_hamiltonian_is_ambiguous(toy, what, edit):
    t = _tile_two(toy, _variant(toy, "Protein_alt", edit))
    assert len(t.ambiguous) == 1 and t.ambiguous[0]["equivalence"] == "different definitions", what
    assert not t.equivalent_choices


def test_unestablishable_equivalence_is_ambiguous(toy):
    t = _tile_two(toy, _variant(toy, "Protein_alt", lambda x: x.replace("posre_Protein_chain_A.itp", "gone.itp")))
    assert t.ambiguous and t.ambiguous[0]["equivalence"] == "not established"


def test_ambiguity_records_keep_names_sources_and_ids_aligned(toy):
    t = _tile_two(toy, _variant(toy, "Protein_alt", lambda x: x.replace("14.0067", "15.0000", 1)))
    amb = t.ambiguous[0]
    assert [Path(s).name for _, s in amb["candidates"]] == [Path(a).name for a in amb["aids"]]
    assert [n for n, _ in amb["candidates"]] == ["Protein_alt", "Protein_chain_A"]


def test_fully_equivalent_differently_named_definitions_are_assigned_not_asked(toy):
    """Same Hamiltonian, other name, other formatting/comments: interchangeable."""
    other = _variant(toy, "Protein_alias", lambda x: "; reformatted copy\n" + x.replace(
        "    0.0000", "  0.00").replace("    14.0067", " 14.006700"))
    t = _tile_two(toy, other)
    assert not t.ambiguous
    (c,) = t.equivalent_choices
    assert c["evidence"] == "equivalent_component_assignment" and c["chosen"] == "Protein_alias"   # name order
    assert {n for n, _ in c["candidates"]} == {"Protein_alias", "Protein_chain_A"} and c["ordering_rule"]


def test_verified_relationship_wins_over_equivalent_fallback(toy):
    other = _variant(toy, "Protein_alias")
    t = _tile_two(toy, other, pins={0: (toy / "topol_Protein_chain_A.itp").resolve()})
    assert t.molecules[0] == ("Protein_chain_A", 1) and not t.equivalent_choices and not t.ambiguous
    assert t.relationship_assignments[0]["evidence"] == "verified_component_relationship"


def test_component_redefining_a_master_moleculetype_conflicts(toy):
    (toy / "other_dpp.itp").write_text((toy / "topol_DPP.itp").read_text().replace("0.5000", "0.4000", 1))
    part = master(toy, "part.top", [("DPP", 1)], ["topol_DPP.itp"])
    t = tile_components(read_gro(toy / "system.gro"), parse(part), cands(toy, "topol_Protein_chain_A.itp",
                                                                          "other_dpp.itp"))
    assert t.name_conflicts and "DPP" in t.name_conflicts[0]


# ═══════════════════════════════════════════════════════════════════════════════
# assemble_master_topology (transactional)
# ═══════════════════════════════════════════════════════════════════════════════

def extend(toy, part, molecules, itps, atomtypes=(), **kw):
    req = AssembleMasterRequest(mode="extend_existing_master", molecules=molecules, moleculetype_includes=list(itps),
                                atomtype_includes=list(atomtypes))
    return assemble_master_topology(toy / "system.gro", req, toy / "assembled.top", base_master=part,
                                    component_files={f"component_{k}": toy / s for k, s in enumerate(itps)}, **kw)


def test_extend_preserves_the_master_and_rebuilds_molecules(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)],
                  ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp", "toyff.ff/water.itp", "toyff.ff/ions.itp"])
    (toy / "part.top").write_text((toy / "part.top").read_text().replace(
        '#include "toyff.ff/ions.itp"', '#include "toyff.ff/ions.itp"\n\n#ifdef EXTRA\n#include "nothing.itp"\n#endif'))
    before = part.read_bytes()
    res = extend(toy, part, [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)], ["topol_Protein_chain_A.itp"])
    assert res.status == OpStatus.SUCCEEDED, [(c.name, c.values) for c in res.checks if not c.passed]
    assert part.read_bytes() == before                                         # immutable input
    checks = {c.name: c.passed for c in res.checks}
    assert checks["existing_master_preserved"] and checks["topology_reproduces_every_coordinate_atom"]
    assert res.molecules_before == [["DPP", 1], ["TOL", 1]] and res.molecules_reconstructed
    assert res.covered_atoms == res.n_atoms and res.component_charges_e["TOL"] == round(
        parse(toy / "tol.itp").moleculetypes[0].total_charge, 6)
    text = (toy / "assembled.top").read_text()
    assert text.count('#include "tol_atomtypes.itp"') == 1 and "#ifdef EXTRA" in text      # preserved, not duplicated
    lines = text.splitlines()
    idx = lambda s: next(i for i, l in enumerate(lines) if s in l)
    assert idx('topol_Protein_chain_A.itp"') < idx("[ system ]") < idx("[ molecules ]")
    assert idx("toyff.ff/forcefield.itp") < idx("tol_atomtypes.itp") < idx('topol_Protein_chain_A.itp"')
    top = parse(toy / "assembled.top")
    assert top.molecules == [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]


def test_companion_goes_after_the_forcefield_before_moleculetypes(toy):
    part = master(toy, "part.top", [("Protein_chain_A", 1), ("DPP", 1)], ["topol_Protein_chain_A.itp", "topol_DPP.itp"])
    res = extend(toy, part, [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)], ["tol.itp"],
                 atomtypes=["tol_atomtypes.itp"])
    assert res.status == OpStatus.SUCCEEDED, [(c.name, c.values) for c in res.checks if not c.passed]
    lines = (toy / "assembled.top").read_text().splitlines()
    ff = next(i for i, l in enumerate(lines) if "forcefield.itp" in l)
    assert lines[ff + 1] == '#include "tol_atomtypes.itp"'
    assert ff + 1 < next(i for i, l in enumerate(lines) if 'topol_Protein_chain_A.itp' in l)


def test_wrong_molecules_never_promote(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])
    res = extend(toy, part, [("Protein_chain_A", 1), ("TOL", 1), ("DPP", 1)], ["topol_Protein_chain_A.itp"])
    assert res.status == OpStatus.FAILED and not (toy / "assembled.top").exists()
    assert not {c.name: c.passed for c in res.checks}["topology_reproduces_every_coordinate_atom"]


def test_duplicate_include_is_refused(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])
    res = extend(toy, part, [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)],
                 ["topol_Protein_chain_A.itp", "topol_DPP.itp"])
    assert res.status == OpStatus.FAILED and not (toy / "assembled.top").exists()


def test_rollback_on_promotion_failure(toy, monkeypatch):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])

    def boom(a, b):
        raise OSError("disk full")
    monkeypatch.setattr(TF, "_replace", boom)
    res = extend(toy, part, [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)], ["topol_Protein_chain_A.itp"])
    assert res.status == OpStatus.FAILED and not (toy / "assembled.top").exists()
    assert not (toy / "assembled.top.provenance.json").exists()


def test_reuse(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])
    mols = [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]
    first = extend(toy, part, mols, ["topol_Protein_chain_A.itp"])
    again = extend(toy, part, mols, ["topol_Protein_chain_A.itp"], reuse=True)
    assert first.status == OpStatus.SUCCEEDED and again.status == OpStatus.REUSED


def test_compose_from_components_in_any_coordinate_order(toy):
    """No 'ligand must be last' rule: the order is the coordinates'."""
    from tests.assembly._toy import write_gro
    segs = [_toy.ligand_full_seg()] + _toy.protein_segs() + _toy.lipid_segs()
    write_gro(toy / "reordered.gro", segs, box=(6.0, 6.0, 12.0))
    req = AssembleMasterRequest(mode="compose_from_components", forcefield_include="toyff.ff/forcefield.itp",
                                atomtype_includes=["tol_atomtypes.itp"],
                                moleculetype_includes=["tol.itp", "topol_Protein_chain_A.itp", "topol_DPP.itp"],
                                molecules=[("TOL", 1), ("Protein_chain_A", 1), ("DPP", 1)])
    res = assemble_master_topology(toy / "reordered.gro", req, toy / "composed.top")
    assert res.status == OpStatus.SUCCEEDED, [(c.name, c.values) for c in res.checks if not c.passed]
    assert parse(toy / "composed.top").molecules == [("TOL", 1), ("Protein_chain_A", 1), ("DPP", 1)]


def test_active_missing_include_blocks_but_inactive_conditional_one_is_diagnostic(toy):
    part = master(toy, "part.top", [("DPP", 1), ("TOL", 1)], ["tol_atomtypes.itp", "topol_DPP.itp", "tol.itp"])
    mols = [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]
    text = (toy / "topol_Protein_chain_A.itp").read_text()
    (toy / "cond.itp").write_text(text.replace("posre_Protein_chain_A.itp", "missing_posre.itp"))
    ok = extend(toy, part, mols, ["cond.itp"])
    assert ok.status == OpStatus.SUCCEEDED
    diag = next(c for c in ok.checks if c.name == "conditional_component_includes")
    assert not diag.passed and diag.severity == "advisory" and "missing_posre.itp" in diag.values["unresolved"][0]
    (toy / "active.itp").write_text(text.replace('#ifdef POSRES\n#include "posre_Protein_chain_A.itp"\n#endif',
                                                 '#include "missing_active.itp"'))
    (toy / "assembled.top").unlink()
    (toy / "assembled.top.provenance.json").unlink()
    bad = extend(toy, part, mols, ["active.itp"])
    assert bad.status == OpStatus.FAILED and not (toy / "assembled.top").exists()
    assert not next(c for c in bad.checks if c.name == "includes_resolve").passed
