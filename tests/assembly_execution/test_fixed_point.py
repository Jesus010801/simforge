"""Fixed-point execution with fake bindings: observe -> one op -> re-observe -> replan."""
from __future__ import annotations

import os
from pathlib import Path

from core.assembly.models import FacetStatus
from core.assembly.operations import CATALOG
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly_execution.executor import DEFAULT_MAX_ITERATIONS, ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.transaction.models import OpStatus
from tests.assembly import _toy
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal, tree_hash, user_files


def ops(report):
    return [it.operation for it in report.iterations if it.outcome is not None]


def test_fixed_point_convergence(unsolvated):
    before = user_files(unsolvated)
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.CONVERGED and r.ok
    assert ops(r) == ["SOLVATE", "ADD_IONS", "GROMPP_PREFLIGHT"]
    # every iteration re-planned from the observed state, each plan shorter than the last
    assert [it.planned for it in r.iterations] == [
        ["SOLVATE", "ADD_IONS", "GROMPP_PREFLIGHT"], ["ADD_IONS", "GROMPP_PREFLIGHT"], ["GROMPP_PREFLIGHT"], []]
    assert all(it.effect and not it.effect["missing"] for it in r.iterations[:-1])
    assert len({it.state_fp for it in r.iterations}) == 4
    assert r.final_progress == "ionized" and set(r.final_facets.values()) <= {"satisfied", "not_applicable"}
    assert r.frontier["coordinates"].startswith(".simforge/assembly/artifacts/add-ions-")
    assert user_files(unsolvated) == before                        # never touches user files
    assert not (unsolvated / ".simforge/assembly/lock").exists()     # lock released
    assert len(r.iterations) < DEFAULT_MAX_ITERATIONS == 2 * len(CATALOG)


def test_single_operation_then_replan_then_resume(unsolvated):
    first = execute(unsolvated, ExecuteOptions(max_operations=1), registry=_fake.tail_registry())
    assert first.stop_reason == StopReason.OPERATION_LIMIT and ops(first) == ["SOLVATE"]
    assert first.iterations[-1].planned == ["ADD_IONS", "GROMPP_PREFLIGHT"]     # replanned, not the static plan
    second = execute(unsolvated, registry=_fake.tail_registry())
    assert second.stop_reason == StopReason.CONVERGED
    assert ops(second) == ["ADD_IONS", "GROMPP_PREFLIGHT"]                     # continues from physical state
    assert second.initial_state_fp == first.final_state_fp


def test_already_ready_is_zero_operations_zero_writes(unsolvated):
    execute(unsolvated, registry=_fake.tail_registry())
    before = tree_hash(unsolvated)
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.NOTHING_TO_DO and r.operations_executed == 0
    assert not r.workspace_written and tree_hash(unsolvated) == before


def test_simulation_started_is_zero_operations_zero_writes(tmp_path):
    root = tmp_path / "running"
    _toy.build(root, ligand="integrated", water=20, ions=(0, 1), master=True, simulation=True)
    before = tree_hash(root)
    r = execute(root, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.NOTHING_TO_DO and r.final_progress == "simulation_started"
    assert r.operations_executed == 0 and not r.workspace_written
    assert tree_hash(root) == before and not (root / ".simforge").exists()


def test_not_required_with_evidence_converges(unsolvated):
    """changed=False is not 'no knowledge': a NOT_REQUIRED check may still attest."""
    reg = _fake.tail_registry().with_bindings(
        _fake.FakeValidate("GROMPP_PREFLIGHT", "preflight", result="not_required"))
    r = execute(unsolvated, registry=reg)
    assert r.stop_reason == StopReason.CONVERGED
    last = [it for it in r.iterations if it.operation == "GROMPP_PREFLIGHT"][0]
    assert last.outcome.status == OpStatus.NOT_REQUIRED and not last.outcome.changed
    assert last.attestations_written


def test_reused_converges_without_being_a_change(unsolvated):
    reg = _fake.tail_registry().with_bindings(_fake.FakeSolvate(mode="reused"))
    r = execute(unsolvated, registry=reg)
    assert r.stop_reason == StopReason.CONVERGED
    first = r.iterations[0]
    assert first.outcome.status == OpStatus.REUSED and not first.outcome.changed
    assert first.effect["missing"] == []


def test_fixed_point_is_cwd_independent_and_deterministic(unsolvated, tmp_path, monkeypatch):
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.CONVERGED
    again = reason(unsolvated, AssembleOptions(mode="execute"))
    assert again.state_fp == r.final_state_fp                     # same physical state -> same fingerprint
    assert again.plan.state_fingerprint == again.state_fp
    assert not list(elsewhere.iterdir())


def test_journal_and_snapshots(unsolvated):
    r = execute(unsolvated, registry=_fake.tail_registry())
    ev = journal(unsolvated)
    kinds = [e["event"] for e in ev]
    assert kinds[0] == "RUN_STARTED" and kinds[-1] == "RUN_COMPLETED"
    for k in ("OBSERVED", "OPERATION_STARTED", "OPERATION_FINISHED", "EFFECT_CHECK", "ATTESTED"):
        assert k in kinds
    assert all(e["run_id"] == r.run_id for e in ev)
    for e in ev:
        if e["event"].startswith("OPERATION_"):
            assert e["state_fp"] and e["op_seq"] >= 1
    started = [e for e in ev if e["event"] == "OPERATION_STARTED"]
    assert all(i["sha256"] for e in started for i in e["inputs"])
    run_dir = unsolvated / ".simforge/assembly/runs" / r.run_id
    snaps = sorted(p.name for p in run_dir.glob("observation-*.json"))
    assert snaps == [f"observation-{i:03d}.json" for i in range(len(snaps))] and len(snaps) >= 4
    assert (run_dir / "report.json").is_file()
    # a second run appends; it never rewrites history
    head = (unsolvated / ".simforge/assembly/journal.jsonl").read_text()
    execute(unsolvated, ExecuteOptions(max_operations=0), registry=_fake.tail_registry())
    assert (unsolvated / ".simforge/assembly/journal.jsonl").read_text().startswith(head)
    for s in snaps:
        assert (run_dir / s).stat().st_mode                         # still present, untouched
