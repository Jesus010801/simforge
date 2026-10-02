"""Decisions (persisted, fingerprint-bound), state-based resume, interrupted runs, the lock."""
from __future__ import annotations

import json
import os

import yaml

from core.assembly.pipeline import AssembleOptions, reason
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.assembly_execution.workspace import Workspace
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal, tree_hash, user_files


def _second_candidate(root):
    lines = (root / "system.gro").read_text().splitlines()
    lines[2] = lines[2][:20] + f"{float(lines[2][20:28]) + 0.1:8.3f}" + lines[2][28:]
    (root / "system_b.gro").write_text("\n".join(lines) + "\n")


def _ops(r):
    return [it.operation for it in r.iterations if it.outcome]


def test_decision_stop_writes_nothing(unsolvated):
    _second_candidate(unsolvated)
    before = tree_hash(unsolvated)
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed == 0
    assert [d["id"] for d in r.decisions] == ["frontier_coordinates"]
    assert not r.workspace_written and tree_hash(unsolvated) == before


def test_decide_is_persisted_bound_and_the_run_continues(unsolvated):
    _second_candidate(unsolvated)
    d = reason(unsolvated, AssembleOptions(mode="execute")).manifest.decisions[0]
    key = [o.key for o in d.options if o.label == "system_b.gro"][0]
    r = execute(unsolvated, ExecuteOptions(decide={"frontier_coordinates": key}), registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.CONVERGED
    doc = yaml.safe_load((unsolvated / ".simforge/assembly/assembly_decisions.yaml").read_text())
    (ans,) = doc["answers"]
    assert ans["decision_id"] == "frontier_coordinates" and ans["key"] == key
    assert set(ans["bound"]) == {o.key for o in d.options}          # every candidate's fingerprint
    assert any(e["event"] == "DECISION_RECORDED" for e in journal(unsolvated))
    # the solvated descendant of the chosen candidate carries on; the answer is no longer asked
    assert r.decision_answers[0]["status"] == "inactive"


def test_stale_answer_is_never_reused(unsolvated):
    _second_candidate(unsolvated)
    d = reason(unsolvated, AssembleOptions(mode="execute")).manifest.decisions[0]
    key = d.options[0].key
    r = execute(unsolvated, ExecuteOptions(decide={"frontier_coordinates": key}, max_operations=0),
                registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.OPERATION_LIMIT
    o = reason(unsolvated, AssembleOptions(mode="execute"))
    assert o.answers[0].status == "applied" and o.plan.status == "ready"
    _second_candidate(unsolvated)                                   # unchanged candidate -> still valid
    (unsolvated / "system_b.gro").write_text((unsolvated / "system_b.gro").read_text().replace(
        "toy system", "toy system v2"))                             # a candidate changed
    o = reason(unsolvated, AssembleOptions(mode="execute"))
    assert o.answers[0].status == "stale" and o.plan.status == "decision_required"
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.DECISION_REQUIRED
    assert [a["status"] for a in r.decision_answers] == ["stale"]


def test_invalid_decide_is_rejected_without_writing(unsolvated):
    _second_candidate(unsolvated)
    before = tree_hash(unsolvated)
    r = execute(unsolvated, ExecuteOptions(decide={"frontier_coordinates": "nope"}), registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.BLOCKED and "not an option" in r.message
    assert tree_hash(unsolvated) == before


def test_failure_then_state_based_resume(unsolvated):
    before = user_files(unsolvated)
    r = execute(unsolvated, registry=_fake.tail_registry().with_bindings(_fake.FakeAddIons(mode="fail")))
    assert r.stop_reason == StopReason.OPERATION_FAILED and _ops(r) == ["SOLVATE", "ADD_IONS"]
    assert r.failure.staging_dir
    r2 = execute(unsolvated, registry=_fake.tail_registry())        # same command again
    assert r2.stop_reason == StopReason.CONVERGED
    assert _ops(r2) == ["ADD_IONS", "GROMPP_PREFLIGHT"]              # SOLVATE is never repeated
    assert r2.initial_state_fp == r.final_state_fp
    assert user_files(unsolvated) == before


def test_interrupted_journal_entry_is_diagnostic_only(unsolvated):
    ws = Workspace(unsolvated)
    ws.create()
    ws.journal.write_text(json.dumps({"event": "OPERATION_STARTED", "run_id": "crashed", "op_seq": 7,
                                      "operation": "ADD_IONS", "at": "2026-01-01T00:00:00+00:00"}) + "\n"
                          + '{"event": "OPERATION_FINI')         # torn last line
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.interrupted_operations == [{"run_id": "crashed", "op_seq": 7, "operation": "ADD_IONS",
                                         "started_at": "2026-01-01T00:00:00+00:00", "intended_outputs": None}]
    assert r.stop_reason == StopReason.CONVERGED
    assert _ops(r) == ["SOLVATE", "ADD_IONS", "GROMPP_PREFLIGHT"]   # decided by state, not by step 7


def test_lock_prevents_concurrent_execute(unsolvated):
    ws = Workspace(unsolvated)
    ws.create()
    ws.lock.write_text(json.dumps({"run_id": "other", "pid": os.getpid(), "host": os.uname().nodename}))
    before = user_files(unsolvated)
    r = execute(unsolvated, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.LOCKED and r.operations_executed == 0
    assert "another assemble --execute" in r.message
    assert ws.lock.is_file() and json.loads(ws.lock.read_text())["run_id"] == "other"
    assert user_files(unsolvated) == before
    assert not list(ws.artifacts.iterdir()) and not ws.journal.exists()


def test_lock_is_acquired_exclusively(unsolvated):
    a, b = Workspace(unsolvated), Workspace(unsolvated)
    a.acquire("run-a")
    try:
        try:
            b.acquire("run-b")
            raise AssertionError("second lock acquired")
        except Exception as exc:
            assert "run-a" in str(exc)
    finally:
        a.release()
    assert not a.lock.exists()
