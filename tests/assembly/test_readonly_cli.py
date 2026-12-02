"""CLI contract: zero writes, explicit manifest persistence, determinism, idempotency."""
from __future__ import annotations

import hashlib
import json
import os
import random
from pathlib import Path

import pytest
from typer.testing import CliRunner

from cli import cli
from core.assembly.pipeline import AssembleOptions, reason
from tests.assembly import _toy

runner = CliRunner()


def tree_hash(root: Path) -> str:
    h = hashlib.sha256()
    for p in sorted(root.rglob("*")):
        st = p.lstat()
        h.update(f"{p.relative_to(root)}|{p.is_dir()}|{st.st_size}|{st.st_mtime_ns}".encode())
        if p.is_file():
            h.update(p.read_bytes())
    return h.hexdigest()


@pytest.fixture
def project(tmp_path):
    root = tmp_path / "proj"
    _toy.build(root, ligand="pose")
    return root


@pytest.mark.parametrize("flags", [["--dry-run"], ["--inspect"], ["--dry-run", "--json"], ["--inspect", "--dry-run"]])
def test_reasoning_modes_write_nothing(project, flags):
    before = tree_hash(project)
    res = runner.invoke(cli, ["assemble", str(project), *flags])
    assert res.exit_code == 0, res.output
    assert tree_hash(project) == before


def test_plain_assemble_is_not_available_and_writes_nothing(project):
    before = tree_hash(project)
    res = runner.invoke(cli, ["assemble", str(project)])
    assert res.exit_code == 2
    assert "execution not yet available" in res.output
    assert tree_hash(project) == before


def test_manifest_out_writes_only_that_file(project, tmp_path):
    before = tree_hash(project)
    out = tmp_path / "assembly_manifest.json"
    res = runner.invoke(cli, ["assemble", str(project), "--dry-run", "--manifest-out", str(out)])
    assert res.exit_code == 0, res.output
    assert tree_hash(project) == before
    data = json.loads(out.read_text())
    assert data["schema_version"].startswith("simforge-assembly/")
    for key in ("artifacts", "relationships", "decisions", "initial_state", "desired_state", "plan",
                "transformations", "warnings"):
        assert key in data
    assert data["transformations"] == []
    assert any(r["kind"] == "ligand_pose_parameterization" for r in data["relationships"])
    assert all(a["sha256"] for a in data["artifacts"])


def test_manifest_out_refuses_to_clobber_a_molecular_file(project):
    target = project / "system.gro"
    before = target.read_bytes()
    res = runner.invoke(cli, ["assemble", str(project), "--dry-run", "--manifest-out", str(target)])
    assert res.exit_code == 1
    assert target.read_bytes() == before


def test_json_output_is_the_manifest(project):
    res = runner.invoke(cli, ["assemble", str(project), "--dry-run", "--json"])
    data = json.loads(res.output)
    assert data["mode"] == "dry-run" and data["plan"]["operations"]


def test_decision_exit_code(project):
    _toy.ligand_itp(project / "TOL_v2.itp", charge_shift=0.05)
    res = runner.invoke(cli, ["assemble", str(project), "--dry-run"])
    assert res.exit_code == 3
    d = [line for line in res.output.splitlines() if "--decide ligand_parameterization" in line][0]
    choice = d.split()[1]
    res2 = runner.invoke(cli, ["assemble", str(project), "--dry-run", "--decide", choice])
    assert res2.exit_code == 0, res2.output


# ── determinism ─────────────────────────────────────────────────────────────

def _semantic(manifest) -> dict:
    d = manifest.model_dump(mode="json")
    d.pop("environment")
    return d


def test_discovery_order_cannot_change_the_result(project):
    names = sorted(os.listdir(project))
    reference = _semantic(reason(project).manifest)
    rng = random.Random(1234)
    for _ in range(5):
        shuffled = names[:]
        rng.shuffle(shuffled)
        got = _semantic(reason(project, listdir=lambda _p, s=shuffled: list(s)).manifest)
        assert got == reference


def test_renaming_files_does_not_change_semantic_state(project, tmp_path):
    ref = reason(project).manifest
    (project / "system.gro").rename(project / "zz_whatever")
    (project / "TOLitp").rename(project / "aa_param.txt")
    got = reason(project).manifest
    assert got.initial_state.progress == ref.initial_state.progress
    assert {k: v.status for k, v in got.initial_state.facets.items()} == \
        {k: v.status for k, v in ref.initial_state.facets.items()}
    assert [o.operation for o in got.plan.operations] == [o.operation for o in ref.plan.operations]


# ── idempotency ─────────────────────────────────────────────────────────────

def test_repeated_dry_runs_are_identical(project):
    assert _semantic(reason(project).manifest) == _semantic(reason(project).manifest)


def test_ready_system_plans_no_assembly(tmp_path):
    _toy.build(tmp_path, ligand="integrated", water=20, ions=(0, 1), master=True, membrane=False)
    m = reason(tmp_path, AssembleOptions()).manifest
    assert m.plan.assembly_operations == []
