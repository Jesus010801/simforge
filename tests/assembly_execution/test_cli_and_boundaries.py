"""CLI contract of --execute and the dependency boundary of the read-only layer."""
from __future__ import annotations

import ast
import json
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

from cli import cli
from core.assembly.operations import CATALOG
from core.assembly_execution.bindings import BindingKind, default_registry
from tests.assembly import _toy
from tests.assembly_execution.conftest import tree_hash

runner = CliRunner()
REPO = Path(__file__).resolve().parents[2]
PRIMITIVES = ("core.gromacs", "core.ligand_ops", "core.membrane_ops", "core.transaction", "core.assembly_execution")


def test_plain_assemble_still_executes_nothing(unsolvated):
    before = tree_hash(unsolvated)
    res = runner.invoke(cli, ["assemble", str(unsolvated)])
    assert res.exit_code == 2 and "execution not yet available" in res.output
    assert tree_hash(unsolvated) == before


def test_dry_run_with_decide_is_zero_write_even_with_a_workspace(unsolvated):
    lines = (unsolvated / "system.gro").read_text().splitlines()
    lines[2] = lines[2][:20] + f"{float(lines[2][20:28]) + 0.1:8.3f}" + lines[2][28:]
    (unsolvated / "system_b.gro").write_text("\n".join(lines) + "\n")
    (unsolvated / ".simforge/assembly/artifacts").mkdir(parents=True)
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--dry-run", "--json"])
    key = json.loads(res.output)["decisions"][0]["options"][0]["key"]
    before = tree_hash(unsolvated)
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--dry-run", "--decide", f"frontier_coordinates={key}"])
    assert res.exit_code == 0, res.output
    assert tree_hash(unsolvated) == before
    assert not (unsolvated / ".simforge/assembly/assembly_decisions.yaml").exists()


def _unparameterized_membrane(tmp_path):
    """Lipids without a topology: GENERATE_MEMBRANE_TOPOLOGY is planned and has no binding."""
    root = tmp_path / "membrane"
    _toy.build(root, protein="gro_itp", ligand=None, membrane=True)
    (root / "topol_DPP.itp").unlink()
    return root


def test_execute_stops_on_an_unsupported_operation_and_writes_nothing(tmp_path):
    root = _unparameterized_membrane(tmp_path)
    before = tree_hash(root)
    res = runner.invoke(cli, ["assemble", str(root), "--execute"])
    assert res.exit_code == 4, res.output
    assert "unsupported_operation" in res.output and "GENERATE_MEMBRANE_TOPOLOGY" in res.output
    assert "active frontier" in res.output and "system.gro" in res.output
    assert tree_hash(root) == before and not (root / ".simforge").exists()


def test_execute_on_a_started_simulation_is_zero_operations(tmp_path):
    root = tmp_path / "running"
    _toy.build(root, ligand="integrated", water=20, ions=(0, 1), master=True, simulation=True)
    before = tree_hash(root)
    res = runner.invoke(cli, ["assemble", str(root), "--execute", "--json"])
    assert res.exit_code == 0, res.output
    rep = json.loads(res.output)
    assert rep["stop_reason"] == "nothing_to_do" and rep["operations_executed"] == 0
    assert tree_hash(root) == before


@pytest.mark.parametrize("extra", [["--dry-run"], ["--inspect"], ["--manifest-out", "m.json"]])
def test_execute_flag_combinations_are_rejected(unsolvated, extra):
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--execute", *extra])
    assert res.exit_code == 1


def test_target_replaces_legacy_flags(unsolvated, tmp_path):
    t = tmp_path / "t.yaml"
    t.write_text("ions: {concentration_M: 0.0}\n")
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--dry-run", "--target", str(t), "--cutoff", "1.0"])
    assert res.exit_code == 1
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--dry-run", "--target", str(t)])
    assert res.exit_code == 0, res.output
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--max-operations", "1"])
    assert res.exit_code == 1


def test_base_registry_binds_no_scientific_operation():
    reg = default_registry()
    assert reg.check() == []
    assert set(reg.operations()) == {s.name for s in CATALOG}
    kinds = {reg.get(s.name).kind for s in CATALOG}
    assert kinds <= {BindingKind.UNSUPPORTED, BindingKind.EXTERNAL}
    assert reg.get("PARAMETERIZE_LIGAND").kind == BindingKind.EXTERNAL


def test_execution_registry_binds_exactly_the_approved_scope():
    from core.assembly_execution.real_bindings import BOUND_OPERATIONS, execution_registry
    reg = execution_registry()
    assert reg.check() == []
    assert set(reg.operations()) == {s.name for s in CATALOG}            # full catalog coverage
    bound = {s.name for s in CATALOG if reg.get(s.name).kind in (BindingKind.MUTATING, BindingKind.VALIDATING)}
    assert bound == set(BOUND_OPERATIONS) == {
        "SOLVATE", "VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER", "ADD_IONS",
        "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT",                                         # S5b
        "NORMALIZE_LIGAND_PARAMETERIZATION", "RESOLVE_ATOMTYPE_NAMESPACE", "TRANSFER_LIGAND_POSE",
        "REPLACE_LIGAND_COORDINATES", "ASSEMBLE_TOPOLOGY",                                # S5c
        "NORMALIZE_BOX", "VALIDATE_BOX",                                                  # S5d
        "GENERATE_PROTEIN_TOPOLOGY"}                                                      # S6a
    assert reg.get("NORMALIZE_LIGAND_PARAMETERIZATION") is reg.get("RESOLVE_ATOMTYPE_NAMESPACE")
    assert reg.get("TRANSFER_LIGAND_POSE") is reg.get("REPLACE_LIGAND_COORDINATES")
    for name in ("GENERATE_MEMBRANE_TOPOLOGY", "VALIDATE_TOPOLOGY", "SYNCHRONIZE_TOPOLOGY"):
        assert reg.get(name).kind == BindingKind.UNSUPPORTED, name
    assert reg.get("PARAMETERIZE_LIGAND").kind == BindingKind.EXTERNAL


def test_unsupported_topology_generation_loads_no_primitive(tmp_path):
    root = _unparameterized_membrane(tmp_path)
    code = ("import sys\n"
            "from typer.testing import CliRunner\n"
            "from cli import cli\n"
            f"r = CliRunner().invoke(cli, ['assemble', {str(root)!r}, '--execute'])\n"
            "assert r.exit_code == 4, r.output\n"
            "bad = sorted(m for m in sys.modules if m.startswith(('core.gromacs.box', 'core.gromacs.solvate', "
            "'core.gromacs.ions', 'core.membrane_ops', 'core.ligand_ops')))\n"
            "print('LOADED', bad)\n")
    out = subprocess.run([sys.executable, "-c", code], cwd=REPO, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "LOADED []" in out.stdout


def test_no_study_specific_box_default_anywhere():
    for f in ("core/assembly/target.py", "core/assembly/box.py", "core/assembly/state.py",
              "core/assembly_execution/box_bindings.py", "core/gromacs/box.py", "core/gromacs/models.py",
              "core/gromacs/commands.py"):
        src = (REPO / f).read_text()
        assert "19.2" not in src and "0.627545" not in src, f


def test_core_assembly_never_imports_execution_or_primitives():
    for py in sorted((REPO / "core" / "assembly").rglob("*.py")):
        tree = ast.parse(py.read_text())
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            for n in names:
                assert not n.startswith(PRIMITIVES), f"{py.relative_to(REPO)} imports {n}"
    code = ("import sys\n"
            "import core.assembly.pipeline, core.assembly.cli, core.assembly.render, core.assembly.lineage\n"
            "import core.assembly.attestations, core.assembly.decisions, core.assembly.target\n"
            f"bad = sorted(m for m in sys.modules if m.startswith({PRIMITIVES!r}))\n"
            "print('LOADED', bad)\n")
    out = subprocess.run([sys.executable, "-c", code], cwd=REPO, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "LOADED []" in out.stdout
