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


def test_execute_with_the_default_registry_is_unsupported_and_writes_nothing(unsolvated):
    before = tree_hash(unsolvated)
    res = runner.invoke(cli, ["assemble", str(unsolvated), "--execute"])
    assert res.exit_code == 4, res.output
    assert "unsupported_operation" in res.output and "SOLVATE" in res.output
    assert "active frontier" in res.output and "system.gro" in res.output
    assert tree_hash(unsolvated) == before and not (unsolvated / ".simforge").exists()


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


def test_default_registry_binds_no_scientific_operation():
    reg = default_registry()
    assert reg.check() == []
    assert set(reg.operations()) == {s.name for s in CATALOG}
    kinds = {reg.get(s.name).kind for s in CATALOG}
    assert kinds <= {BindingKind.UNSUPPORTED, BindingKind.EXTERNAL}
    assert reg.get("PARAMETERIZE_LIGAND").kind == BindingKind.EXTERNAL


def test_execute_cannot_load_any_mutating_primitive():
    """Running the --execute path end to end imports no S2-S4 primitive module."""
    code = ("import sys, tempfile, pathlib\n"
            "from tests.assembly import _toy\n"
            "from typer.testing import CliRunner\n"
            "from cli import cli\n"
            "d = pathlib.Path(tempfile.mkdtemp()) / 'p'\n"
            "_toy.build(d, ligand='integrated', water=0, master=True, membrane=False)\n"
            "r = CliRunner().invoke(cli, ['assemble', str(d), '--execute'])\n"
            "assert r.exit_code == 4, r.output\n"
            "bad = sorted(m for m in sys.modules if m.startswith(('core.gromacs', 'core.ligand_ops', "
            "'core.membrane_ops')))\n"
            "print('LOADED', bad)\n")
    out = subprocess.run([sys.executable, "-c", code], cwd=REPO, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr[-2000:]
    assert "LOADED []" in out.stdout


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
