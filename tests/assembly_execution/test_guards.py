"""Termination guards and the status policy — never an automatic retry."""
from __future__ import annotations

import copy

import pytest

from core.assembly.pipeline import AssembleOptions, reason
from core.assembly_execution import executor as X
from core.assembly_execution.bindings import Binding, BindingKind, BoundCall
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import OperationOutcome, StopReason
from core.transaction.models import OpStatus
from tests.assembly import _toy
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal, user_files


def test_not_required_on_a_physically_unmet_predicate_is_no_progress(membrane):
    reg = _fake.tail_registry().with_bindings(_fake.FakeAddIons(mode="not_required"))
    r = execute(membrane, registry=reg)
    assert r.stop_reason == StopReason.NO_PROGRESS
    assert [it.operation for it in r.iterations if it.outcome] == ["VALIDATE_MEMBRANE_CORE_WATER", "ADD_IONS"]
    assert "selected again" in r.message


def test_changed_without_semantic_change_is_no_progress(membrane):
    """A 'clean' that reports a change nobody can observe."""
    reg = _fake.tail_registry(status="inconsistent").with_bindings(_fake.FakeClean(mode="lie"))
    r = execute(membrane, registry=reg)
    assert r.stop_reason == StopReason.NO_PROGRESS
    assert r.failure.operation == "CLEAN_MEMBRANE_CORE_WATER"
    assert r.failure.pre_state_fp == r.failure.current_state_fp


def test_success_without_observable_effect(membrane):
    reg = _fake.tail_registry().with_bindings(
        _fake.FakeValidate("VALIDATE_MEMBRANE_CORE_WATER", "membrane_core_water", attest=False))
    r = execute(membrane, registry=reg)
    assert r.stop_reason == StopReason.EFFECT_NOT_OBSERVED
    assert r.iterations[0].effect["missing"] == ["membrane_core_water"]
    assert any(e["event"] == "EFFECT_CHECK" and e["missing"] for e in journal(membrane))


def test_mutation_without_its_promised_predicate(membrane):
    """CLEAN that leaves no evidence of the cleaned output: membrane_core_water stays unknown."""
    reg = _fake.tail_registry(status="inconsistent").with_bindings(_fake.FakeClean(facts=[]))
    r = execute(membrane, registry=reg)
    assert r.stop_reason == StopReason.EFFECT_NOT_OBSERVED
    assert "membrane_core_water" in r.failure.reason


def test_max_iterations(unsolvated):
    r = execute(unsolvated, ExecuteOptions(max_iterations=1), registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.MAX_ITER and r.operations_executed == 1


def test_operation_limit(unsolvated):
    r = execute(unsolvated, ExecuteOptions(max_operations=2), registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.OPERATION_LIMIT and r.operations_executed == 2
    assert "GROMPP_PREFLIGHT" in r.message


def test_stale_plan_is_reobserved_not_executed(unsolvated):
    """A file changes between observation and execution (TOCTOU): the plan is discarded."""
    solv = _fake.FakeSolvate(tamper_once=True)
    reg = _fake.tail_registry().with_bindings(solv)
    r = execute(unsolvated, registry=reg)
    assert r.stop_reason == StopReason.CONVERGED
    assert "plan stale" in r.iterations[0].note and r.iterations[0].outcome is None
    assert solv.calls == 1                                       # executed once, on the fresh state
    assert any(e["event"] == "PLAN_STALE" for e in journal(unsolvated))


@pytest.mark.parametrize("kw,needle", [({"write_file": True}, "modified the project directory"),
                                       ({"claim_changed": True}, "claimed changed=True")])
def test_validation_must_be_read_only(unsolvated, kw, needle):
    reg = _fake.tail_registry().with_bindings(_fake.FakeValidate("GROMPP_PREFLIGHT", "preflight", **kw))
    r = execute(unsolvated, registry=reg)
    assert r.stop_reason == StopReason.INVALID_RESULT and needle in r.failure.reason


def test_rendered_is_invalid_in_execute_mode(unsolvated):
    r = execute(unsolvated, registry=_fake.tail_registry().with_bindings(_fake.FakeSolvate(mode="rendered")))
    assert r.stop_reason == StopReason.INVALID_RESULT


@pytest.mark.parametrize("mode,reason", [("fail", StopReason.OPERATION_FAILED),
                                         ("precondition", StopReason.PRECONDITION_FAILED)])
def test_failures_stop_safely_with_a_report(unsolvated, mode, reason):
    before = user_files(unsolvated)
    reg = _fake.tail_registry().with_bindings(_fake.FakeAddIons(mode=mode))
    r = execute(unsolvated, registry=reg)
    assert r.stop_reason == reason and not r.ok
    f = r.failure
    assert f.operation == "ADD_IONS" and f.pre_state_fp and f.current_state_fp == f.pre_state_fp
    assert f.pre_facets["ions"] == "absent" and f.current_facets["solvent"] == "satisfied"
    assert r.resume_command.startswith("simforge assemble --execute ")
    assert user_files(unsolvated) == before
    assert journal(unsolvated)[-1]["event"] == "RUN_STOPPED"


class _Raises(Binding):
    operation, covers, kind = "SOLVATE", ("SOLVATE",), BindingKind.MUTATING

    def prepare(self, ctx):
        return BoundCall(operation="SOLVATE")

    def run(self, call, ctx):
        raise RuntimeError("binding bug")


def test_binding_exception_stops_the_run(unsolvated):
    r = execute(unsolvated, registry=_fake.tail_registry().with_bindings(_Raises()))
    assert r.stop_reason == StopReason.OPERATION_FAILED and "binding bug" in r.message


class _Toggle(Binding):
    operation, covers, kind = "GROMPP_PREFLIGHT", ("GROMPP_PREFLIGHT",), BindingKind.VALIDATING

    def prepare(self, ctx):
        return BoundCall(operation="GROMPP_PREFLIGHT")

    def run(self, call, ctx):
        return OperationOutcome(status=OpStatus.SUCCEEDED, changed=False)


def _scripted(base, fp):
    o = copy.deepcopy(base)
    o.state_fp = fp
    o.manifest.plan.state_fingerprint = fp
    o.manifest.plan.status = "ready"
    o.manifest.plan.operations = [op for op in base.plan.operations if op.operation == "GROMPP_PREFLIGHT"]
    for f in o.state.facets.values():           # requirements met; the check "establishes" preflight
        if f.status.value != "not_applicable":
            f.status = type(f.status).SATISFIED
    return o


def test_returning_to_an_earlier_state_is_a_loop(membrane, monkeypatch):
    """Scripted observations A -> B -> A (the guard is independent of how a cycle arises)."""
    base = reason(membrane, AssembleOptions(mode="execute"))
    a, b = _scripted(base, "a" * 64), _scripted(base, "b" * 64)
    seq = iter([a, b, a, b, a])
    monkeypatch.setattr(X, "reason", lambda *args, **kw: next(seq))
    monkeypatch.setattr(X, "_current_frontier", lambda root, obs: {k: obs.frontier.get(k) for k in
                                                                   ("coordinates", "topology", "topology_closure")})
    r = execute(membrane, registry=_fake.tail_registry().with_bindings(_Toggle()))
    assert r.stop_reason == StopReason.LOOP_DETECTED
    assert [it.state_fp[0] for it in r.iterations] == ["a", "b", "a"]


def test_unsupported_operation_writes_nothing(tmp_path):
    """The production registry: box mutation is still not executable (deferred to S5d)."""
    from core.assembly.pipeline import AssembleOptions
    from core.assembly.target import AssemblyTarget
    root = tmp_path / "box"
    _toy.build(root, ligand="integrated", water=0, master=True, membrane=False)
    before = user_files(root)
    t = AssemblyTarget.model_validate({"box": {"mode": "fixed", "vectors_nm": [7.0, 7.0, 12.0]}})
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=t)))
    assert r.stop_reason == StopReason.UNSUPPORTED_OPERATION and "NORMALIZE_BOX" in r.message
    assert r.operations_executed == 0 and not r.workspace_written
    assert not (root / ".simforge").exists() and user_files(root) == before


def test_internal_error_is_never_reported_as_success(unsolvated, monkeypatch):
    """An unexpected exception after the workspace exists: recorded, lock released, re-raised."""
    calls = {"n": 0}
    real = X.reason

    def flaky(*a, **kw):
        calls["n"] += 1
        if calls["n"] == 3:
            raise RuntimeError("disk vanished")
        return real(*a, **kw)

    monkeypatch.setattr(X, "reason", flaky)
    with pytest.raises(RuntimeError):
        execute(unsolvated, registry=_fake.tail_registry())
    ev = journal(unsolvated)
    assert ev[-1]["event"] == "RUN_STOPPED" and ev[-1]["stop_reason"] == "internal_error"
    assert not (unsolvated / ".simforge/assembly/lock").exists()
    (report,) = (unsolvated / ".simforge/assembly/runs").glob("*/report.json")
    assert '"internal_error"' in report.read_text()


def test_execute_mode_never_inherits_reasoning_defaults(unsolvated):
    o = reason(unsolvated, AssembleOptions(mode="execute"))
    assert o.manifest.desired_state["parameters"]["ion_concentration_M"] is None
    assert o.manifest.desired_state["parameters"]["box_padding_nm"] is None
    assert o.manifest.target is not None
    dry = reason(unsolvated, AssembleOptions())                      # S1 dry-run: unchanged defaults
    assert dry.manifest.desired_state["parameters"]["ion_concentration_M"] == 0.15
