"""Component equivalence across nested position-restraint includes (no gmx needed).

Two chain moleculetypes match the same coordinate block; an unparameterized ligand pose leaves
the frontier partially described (as in the recovered MEUG seed), so the resolver tiles it.
Each chain includes, under ``#ifdef POSRES``, its own ``posre_Protein_chain_X.itp``, which in
turn nests ``strong_posre_X.itp`` under ``#ifdef STRONG_POSRES`` (the layout of the recovered
MEUG channel chains).

* identical effective restraints -> equivalent: assigned automatically, no Decision;
* chain-specific restraints that differ -> a Decision (restraints are part of the model);
* a nested include that does not exist -> a blocking missing-input error naming the file and
  the include that references it, never a ``--decide`` choice.
"""
from __future__ import annotations

from pathlib import Path

from core.assembly.component_assembly import unresolved_includes
from core.assembly.adapters.topology import parse_topology
from core.assembly.pipeline import AssembleOptions, reason
from tests.assembly import _toy

POSRE = ("[ position_restraints ]\n1  1  1000  1000  1000\n"
         "#ifdef STRONG_POSRES\n#include \"strong_posre_{c}.itp\"\n#endif\n")
STRONG = "[ position_restraints ]\n1  1  {k}  {k}  {k}\n"


def _project(tmp_path: Path, strong: dict) -> Path:
    root = tmp_path / "p"
    _toy.build(root, ligand="pose", ligand_param=False)
    base = (root / "topol_Protein_chain_A.itp").read_text()
    for c in "AB":
        (root / f"topol_Protein_chain_{c}.itp").write_text(
            base.replace("Protein_chain_A", f"Protein_chain_{c}"))
        (root / f"posre_Protein_chain_{c}.itp").write_text(POSRE.format(c=c))
        if strong.get(c) is not None:
            (root / f"strong_posre_{c}.itp").write_text(STRONG.format(k=strong[c]))
    return root


def _component_decisions(o):
    return [d for d in o.manifest.decisions if d.id.startswith("component_topology:")]


def test_identical_nested_restraints_resolve_automatically(tmp_path):
    o = reason(_project(tmp_path, {"A": 100000, "B": 100000}), AssembleOptions(mode="execute"))
    assert not _component_decisions(o)
    assert not o.resolution.input_errors
    assert o.plan.status != "decision_required"
    assert not any("pending decisions" in r for r in o.plan.blocking_reasons)


def test_different_chain_specific_restraints_require_a_decision(tmp_path):
    o = reason(_project(tmp_path, {"A": 100000, "B": 5000}), AssembleOptions(mode="execute"))
    (d,) = _component_decisions(o)
    assert len(d.options) == 2 and "parameters differ" in d.context
    assert not o.resolution.input_errors
    assert o.plan.status == "decision_required"


def test_missing_nested_strong_posre_is_a_blocking_input_error(tmp_path):
    root = _project(tmp_path, {"A": 100000})               # strong_posre_B.itp absent
    o = reason(root, AssembleOptions(mode="execute"))
    assert not _component_decisions(o)                      # no --decide is offered
    (err,) = o.resolution.input_errors
    assert "strong_posre_B.itp" in err and "posre_Protein_chain_B.itp:4" in err
    assert "strong_posre_A.itp" not in err
    assert o.plan.status == "blocked" and err in o.plan.blocking_reasons


def test_unresolved_includes_names_file_and_referencing_include(tmp_path):
    root = _project(tmp_path, {})
    (mt,) = parse_topology(root / "topol_Protein_chain_A.itp").moleculetypes
    (r,) = unresolved_includes(mt)
    assert r["include"] == "strong_posre_A.itp"
    assert Path(r["referenced_by"]).name == "posre_Protein_chain_A.itp" and r["line"] == 4
