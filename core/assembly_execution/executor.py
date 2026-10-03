"""Fixed-point assembly executor.

    observe -> plan -> choose ONE currently executable operation -> verify
    freshness -> execute one atomic binding -> observe again -> verify the
    actual effect -> replan

The plan of one iteration only chooses the next operation and is bound to the
``state_fp`` it was derived from; the original plan is never executed
sequentially.  Resume is the same command again: the physical artifacts, valid
provenance, valid attestations and fingerprint-bound decisions are re-read and
the plan re-derived (the journal is diagnostic history, never a step pointer).

Termination is guaranteed by explicit guards, never by retrying:

* returning to an earlier distinct state           -> LOOP_DETECTED
* change reported but the semantic state unchanged -> NO_PROGRESS
* same operation selected again on the same state  -> NO_PROGRESS
* success reported, expected predicate not observed -> EFFECT_NOT_OBSERVED
* more than ``max_iterations`` observations        -> MAX_ITER (2 x |catalog|)
"""
from __future__ import annotations

import hashlib
import json
import traceback
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Optional

from core.assembly.attestations import Attestation
from core.assembly.fingerprint import closure_digest
from core.assembly.manifest import manifest_json
from core.assembly.models import FacetStatus, OperationKind, PlannedOperation
from core.assembly.operations import CATALOG, by_name
from core.assembly.pipeline import AssembleOptions, AssemblyReasoning, reason
from core.assembly.target import AssemblyTarget
from core.assembly_execution import journal as J
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Registry, Stale, Stop,
)
from core.assembly_execution.evidence import (
    derive_attestation, make_attestation, persist_answer, write_attestation,
)
from core.assembly_execution.models import (
    FailureDetail, IterationRecord, OperationOutcome, RunReport, StopReason,
)
from core.assembly_execution.workspace import LockHeld, Workspace, call_key, new_run_id, now
from core.provenance import sha256_file
from core.transaction.models import OpStatus

S, NA, U = FacetStatus.SATISFIED, FacetStatus.NOT_APPLICABLE, FacetStatus.UNKNOWN
DEFAULT_MAX_ITERATIONS = 2 * len(CATALOG)
_FAILURE = {OpStatus.FAILED: StopReason.OPERATION_FAILED,
            OpStatus.PRECONDITION_FAILED: StopReason.PRECONDITION_FAILED,
            OpStatus.TOOL_UNAVAILABLE: StopReason.TOOL_UNAVAILABLE}


@dataclass
class ExecuteOptions:
    assemble: AssembleOptions = field(default_factory=lambda: AssembleOptions(mode="execute"))
    decide: dict[str, str] = field(default_factory=dict)       # persisted (fingerprint-bound)
    max_iterations: int = DEFAULT_MAX_ITERATIONS
    max_operations: Optional[int] = None
    target_path: Optional[Path] = None                          # for the resume command only


class _Stop(Exception):
    def __init__(self, reason: StopReason, message: str, failure: Optional[FailureDetail] = None):
        super().__init__(message)
        self.reason, self.message, self.failure = reason, message, failure


class _Run:
    """Buffers journal events and observation snapshots until the first write is
    actually needed; a run that changes nothing leaves no trace on disk."""

    def __init__(self, root: Path, options: ExecuteOptions, listdir):
        self.root = Path(root).resolve()
        self.options = options
        self.listdir = listdir
        self.ws = Workspace(self.root)
        self.run_id = new_run_id()
        self.events: list[dict] = []
        self.snapshots: list[tuple[str, str]] = []
        self.n_obs = 0
        self.op_seq = 0
        self.materialized = False
        self.last_obs: Optional[AssemblyReasoning] = None
        self.report = RunReport(run_id=self.run_id, root=str(self.root), workspace=self.ws.rel(self.ws.dir),
                                started_at=now(), stop_reason=StopReason.INTERNAL_ERROR)

    # ── persistence ─────────────────────────────────────────────────────────
    def emit(self, event: J.Event, **fields) -> None:
        self.events.append(J.make_event(event, self.run_id, **fields))
        if self.materialized:
            self._flush()

    def _flush(self) -> None:
        for name, text in self.snapshots:
            self.ws.write_once(self.ws.run_dir(self.run_id) / name, text)
        self.snapshots.clear()
        J.append(self.ws.journal, self.events)
        self.events.clear()

    def materialize(self) -> None:
        if self.materialized:
            return
        try:
            self.ws.acquire(self.run_id)
        except LockHeld as exc:
            raise _Stop(StopReason.LOCKED, str(exc)) from None
        self.materialized = True
        self.report.workspace_written = True
        self._flush()

    # ── observation ─────────────────────────────────────────────────────────
    def observe(self, why: str) -> AssemblyReasoning:
        obs = reason(self.root, self.options.assemble, listdir=self.listdir)
        name = f"observation-{self.n_obs:03d}.json"
        self.n_obs += 1
        self.snapshots.append((name, manifest_json(obs.manifest) + "\n"))
        plan = obs.plan
        self.emit(J.Event.OBSERVED, why=why, observation=name, state_fp=obs.state_fp,
                  progress=obs.state.progress.value, plan_status=plan.status,
                  planned=[o.operation for o in plan.operations],
                  frontier={k: obs.frontier.get(k) for k in ("coordinates_path", "topology_path")},
                  attestations_applied=[v.id[:16] for v in obs.attestations if v.applied])
        if self.materialized:
            self._flush()
        return obs


def _facets(obs: AssemblyReasoning) -> dict[str, str]:
    return {k: f.status.value for k, f in obs.state.facets.items()}


def _current_frontier(root: Path, obs: AssemblyReasoning) -> dict[str, Optional[str]]:
    out: dict[str, Optional[str]] = {}
    for role in ("coordinates", "topology"):
        rel = obs.frontier.get(f"{role}_path")
        out[role] = sha256_file(root / rel) if rel else None
    topo = obs.resolution.frontier_topology
    out["topology_closure"] = (closure_digest(topo.files_read)
                               if topo is not None and not topo.missing_includes else None)
    return out


def _tree(root: Path, ws: Workspace) -> dict[str, tuple[int, int]]:
    """Cheap snapshot of every file assemble must not touch outside its own records."""
    snap = {}
    for d in (root, ws.artifacts):
        if not d.is_dir():
            continue
        for p in sorted(d.iterdir()):
            if p.is_file():
                st = p.stat()
                snap[ws.rel(p)] = (st.st_size, st.st_mtime_ns)
    return snap


def _select(obs: AssemblyReasoning) -> Optional[PlannedOperation]:
    facets = obs.state.facets
    for op in obs.plan.operations:
        if all(facets[r].status in (S, NA) for r in op.requires if r in facets):
            return op
    return None


def _expected(binding: Binding, obs: AssemblyReasoning) -> list[str]:
    planned = {o.operation for o in obs.plan.operations}
    facets = obs.state.facets
    out: list[str] = []
    for name in binding.covers:
        if name in planned:
            out += [p for p in by_name(name).establishes if p in facets and p not in out]
    return out


def _invalidated(binding: Binding) -> set[str]:
    return {p for name in binding.covers for p in by_name(name).invalidates}


def _established(binding: Binding) -> set[str]:
    return {p for name in binding.covers for p in by_name(name).establishes}


def execute(root: Path, options: Optional[ExecuteOptions] = None, *, registry: Optional[Registry] = None,
            listdir: Optional[Callable[[Path], list[str]]] = None) -> RunReport:
    """Drive the project at ``root`` toward ``simulation_ready`` (see module docstring).

    ``registry`` is an internal/test seam: ``simforge assemble --execute`` always
    uses ``real_bindings.execution_registry()``."""
    options = options or ExecuteOptions()
    # execute mode reasons on persisted (fingerprint-bound) answers only; --decide is persisted first
    options = replace(options, assemble=replace(options.assemble, mode="execute", decisions={}))
    if registry is None:
        from core.assembly_execution.real_bindings import execution_registry
        registry = execution_registry()
    problems = registry.check()
    if problems:
        raise ValueError("invalid binding registry: " + "; ".join(problems))
    run = _Run(root, options, listdir)
    report = run.report
    report.interrupted_operations = J.interrupted_operations(J.read_events(run.ws.journal))
    resume = f"simforge assemble --execute {run.root}" + (
        f" --target {options.target_path}" if options.target_path else "")
    report.resume_command = resume
    obs: Optional[AssemblyReasoning] = None
    try:
        run.emit(J.Event.RUN_STARTED, root=str(run.root), target_hash=None if options.assemble.target is None
                 else options.assemble.target.target_hash(), max_iterations=options.max_iterations,
                 max_operations=options.max_operations,
                 interrupted_operations=report.interrupted_operations)
        obs = run.observe("initial")
        run.last_obs = obs
        report.initial_state_fp = obs.state_fp
        if options.decide:
            obs = _record_decisions(run, obs)
        obs = _loop(run, obs, registry)
    except _Stop as stop:
        report.stop_reason, report.message, report.failure = stop.reason, stop.message, stop.failure
        obs = getattr(stop, "observation", None) or run.last_obs or obs
    except BaseException as exc:                # bug or Ctrl-C: record it, release the lock, re-raise
        report.stop_reason = StopReason.INTERNAL_ERROR
        report.message = f"{type(exc).__name__}: {exc}"
        _finish(run, run.last_obs or obs)
        raise
    _finish(run, obs)
    return report


def _record_decisions(run: _Run, obs: AssemblyReasoning) -> AssemblyReasoning:
    for did, key in sorted(run.options.decide.items()):
        dec = obs.resolution.decision(did)
        if dec is None:
            raise _Stop(StopReason.BLOCKED, f"--decide {did}={key}: the current state asks no such question")
        if key not in [o.key for o in dec.options]:
            raise _Stop(StopReason.BLOCKED, f"--decide {did}={key}: not an option "
                        f"({', '.join(o.key for o in dec.options)})")
        run.materialize()
        ans = persist_answer(run.ws, dec, key, obs.resolution, run.run_id)
        run.emit(J.Event.DECISION_RECORDED, decision_id=did, key=key, bound=ans.bound, state_fp=obs.state_fp)
    obs = run.observe("decisions recorded")
    run.last_obs = obs
    return obs


def _loop(run: _Run, obs: AssemblyReasoning, registry: Registry) -> AssemblyReasoning:
    opts, report = run.options, run.report
    seen: set[str] = set()
    executed: set[tuple[str, str]] = set()
    last_pre_fp: Optional[str] = None
    iterations = 0
    while True:
        run.last_obs = obs
        rec = IterationRecord(index=len(report.iterations), state_fp=obs.state_fp,
                              progress=obs.state.progress.value, plan_status=obs.plan.status,
                              planned=[o.operation for o in obs.plan.operations],
                              observation=f"observation-{run.n_obs - 1:03d}.json")
        report.iterations.append(rec)
        if obs.state_fp in seen and obs.state_fp != last_pre_fp:
            raise _Stop(StopReason.LOOP_DETECTED, "the semantic state returned to an earlier, different state "
                        f"({obs.state_fp[:12]}); refusing to cycle")
        seen.add(obs.state_fp)

        plan = obs.plan
        if plan.state_fingerprint != obs.state_fp:
            raise _Stop(StopReason.INVALID_RESULT, "plan is not bound to the observed state")
        if plan.status == "nothing_to_do":
            raise _Stop(StopReason.CONVERGED if report.operations_executed else StopReason.NOTHING_TO_DO,
                        "simulation_ready" if obs.state.progress.value != "simulation_started" else
                        "the frontier system has already entered simulation; assemble never modifies it")
        if plan.status == "decision_required":
            pending = [d for d in obs.resolution.decisions if d.blocking and d.resolved_key is None]
            report.decisions = [d.model_dump(mode="json") for d in pending]
            run.emit(J.Event.DECISION_REQUIRED, state_fp=obs.state_fp, decisions=[d.id for d in pending])
            raise _Stop(StopReason.DECISION_REQUIRED, "decision required: " + ", ".join(d.id for d in pending))
        if plan.status == "blocked":
            external = [o.operation for o in plan.operations if not o.automatable]
            raise _Stop(StopReason.EXTERNAL_REQUIRED if external else StopReason.BLOCKED,
                        "; ".join(plan.blocking_reasons) or "plan blocked")

        op = _select(obs)
        if op is None:
            raise _Stop(StopReason.BLOCKED, "no planned operation is executable in the observed state")
        rec.operation = op.operation
        if (op.operation, obs.state_fp) in executed:
            raise _Stop(StopReason.NO_PROGRESS, f"{op.operation} selected again on the identical semantic "
                        "state; the operation did not change what the planner needs (no automatic retry)")
        if opts.max_operations is not None and report.operations_executed >= opts.max_operations:
            raise _Stop(StopReason.OPERATION_LIMIT, f"--max-operations {opts.max_operations} reached; "
                        f"next operation would be {op.operation}")
        if iterations >= opts.max_iterations:
            raise _Stop(StopReason.MAX_ITER, f"{opts.max_iterations} iterations without reaching a fixed point")
        iterations += 1

        binding = registry.get(op.operation)
        rec.covers = list(binding.covers)
        ctx = ExecutionContext(root=run.root, workspace=run.ws, observation=obs, operation=op,
                               run_id=run.run_id, target=opts.assemble.target)
        prep = binding.prepare(ctx)
        if isinstance(prep, Stale):
            rec.note = f"binding inputs stale ({prep.message}); re-observing"
            run.emit(J.Event.PLAN_STALE, state_fp=obs.state_fp, operation=op.operation, reason=prep.message)
            obs = run.observe("binding inputs stale")
            continue
        if isinstance(prep, Stop):
            if prep.decisions:
                report.decisions = prep.decisions
                run.emit(J.Event.DECISION_REQUIRED, state_fp=obs.state_fp, operation=op.operation,
                         decisions=[d["id"] for d in prep.decisions])
            raise _Stop(prep.reason, prep.message)
        call: BoundCall = prep

        # freshness: the files the plan was derived from must be exactly what is on disk now
        current = _current_frontier(run.root, obs)
        stale = [k for k, v in current.items() if obs.frontier.get(k) != v]
        input_shas = {role: sha256_file(p) for role, p in sorted(call.inputs.items())}
        if stale or any(v is None for v in input_shas.values()):
            rec.note = f"plan stale ({', '.join(stale) or 'missing input'}); re-observing"
            run.emit(J.Event.PLAN_STALE, state_fp=obs.state_fp, operation=op.operation,
                     changed=stale, missing_inputs=[r for r, v in input_shas.items() if v is None])
            obs = run.observe("plan stale")
            continue

        run.materialize()
        if not call.key:
            call.key = call_key(op.operation, call.request, {r: s for r, s in input_shas.items() if s})
        before = _tree(run.root, run.ws)
        run.op_seq += 1
        run.emit(J.Event.OPERATION_STARTED, op_seq=run.op_seq, operation=op.operation, covers=list(binding.covers),
                 binding=binding.kind.value, state_fp=obs.state_fp, key=call.key, request=call.request,
                 inputs=[{"role": r, "path": run.ws.rel(p), "sha256": input_shas[r]} for r, p in sorted(call.inputs.items())],
                 outputs=[{"role": r, "path": run.ws.rel(p)} for r, p in sorted(call.outputs.items())])
        try:
            outcome = binding.run(call, ctx)
        except Exception as exc:               # a binding bug must stop the run, never crash it silently
            outcome = OperationOutcome(status=OpStatus.FAILED, changed=False,
                                       message=f"binding raised {type(exc).__name__}: {exc}",
                                       result={"traceback": traceback.format_exc(limit=6)})
        report.operations_executed += 1
        executed.add((op.operation, obs.state_fp))
        rec.outcome = outcome
        after = _tree(run.root, run.ws)

        lineage = None
        if outcome.status == OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED:
            observed = [{"role": r, "path": run.ws.rel(p), "sha256": sha256_file(p)}
                        for r, p in sorted(call.outputs.items()) if Path(p).is_file()]
            outcome.outputs = observed
            lineage = {"operation": next(iter(binding.produces), op.operation),
                       "inputs": [{"role": r, "sha256": s} for r, s in input_shas.items() if s],
                       "outputs": observed}
        run.emit(J.Event.OPERATION_FINISHED, op_seq=run.op_seq, operation=op.operation, status=outcome.status.value,
                 ok=outcome.ok, changed=outcome.changed, state_fp=obs.state_fp, outputs=outcome.outputs,
                 staging_dir=outcome.staging_dir, message=outcome.message, lineage=lineage)

        violation = _write_violation(binding, outcome, before, after) or _authority_violation(binding, outcome)
        if violation:
            post = run.observe("invalid result")
            raise _failure(StopReason.INVALID_RESULT, violation, op, obs, outcome, post)
        for doc in outcome.attestations:
            att = Attestation.model_validate(doc)
            if att.run_id is None:
                att.run_id = run.run_id
            path, created = write_attestation(run.ws, att)
            rec.attestations_written.append(run.ws.rel(path))
            run.emit(J.Event.ATTESTED, op_seq=run.op_seq, facet=att.facet, status=att.status.value,
                     attestation=att.id, file=run.ws.rel(path), created=created, derived_from=None)

        if outcome.status in _FAILURE:
            post = run.observe("after failure")
            raise _failure(_FAILURE[outcome.status], outcome.message or outcome.status.value, op, obs, outcome, post)
        if outcome.status == OpStatus.RENDERED:
            post = run.observe("after invalid result")
            raise _failure(StopReason.INVALID_RESULT, "RENDERED is not a valid outcome in execute mode",
                           op, obs, outcome, post)
        if outcome.status == OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED:
            post = run.observe("after provenance failure")     # reconstruct the physical state immediately
            raise _failure(StopReason.PROVENANCE_FAILED, "outputs were promoted without their provenance "
                           "sidecar; the journal records the observed output hashes as fallback lineage. "
                           "Rerun to continue from the physical state.", op, obs, outcome, post)

        post = run.observe(f"after {op.operation}")
        if binding.kind == BindingKind.MUTATING and outcome.ok:
            created = False
            if outcome.status in (OpStatus.SUCCEEDED, OpStatus.REUSED):
                created |= _propagate(run, binding, obs, post, rec)
            created |= _bind_output_facts(run, binding, call, outcome, obs, post, rec)
            if created:
                post = run.observe("evidence recorded")

        if outcome.changed and post.state_fp == obs.state_fp:
            raise _failure(StopReason.NO_PROGRESS, f"{op.operation} reported a change, but the semantic state "
                           "is unchanged", op, obs, outcome, post)
        if outcome.status in (OpStatus.SUCCEEDED, OpStatus.REUSED):
            expected = _expected(binding, obs)
            facets = post.state.facets
            if binding.kind == BindingKind.VALIDATING:
                missing = [p for p in expected if facets[p].status == U]
            else:
                missing = [p for p in expected if facets[p].status not in
                           ((S, NA, U) if p in binding.deferred_facets else (S, NA))]
            rec.effect = {"expected": expected, "observed": {p: facets[p].status.value for p in expected},
                          "missing": missing}
            run.emit(J.Event.EFFECT_CHECK, op_seq=run.op_seq, operation=op.operation, state_fp=post.state_fp,
                     **rec.effect)
            if missing:
                raise _failure(StopReason.EFFECT_NOT_OBSERVED, f"{op.operation} reported {outcome.status.value} "
                               f"but {missing} not established after re-observation", op, obs, outcome, post)
        last_pre_fp = obs.state_fp
        obs = post


def _write_violation(binding: Binding, outcome: OperationOutcome, before: dict, after: dict) -> str:
    root_before = {k: v for k, v in before.items() if "/" not in k}
    root_after = {k: v for k, v in after.items() if "/" not in k}
    if root_before != root_after:
        diff = sorted(set(root_before.items()) ^ set(root_after.items()))
        return ("an operation modified the project directory outside the assembly workspace: "
                + ", ".join(sorted({k for k, _ in diff})))
    if binding.kind == BindingKind.VALIDATING:
        if outcome.changed:
            return f"validation {binding.operation} claimed changed=True"
        if before != after:
            return f"validation {binding.operation} wrote files"
    removed = sorted(set(before) - set(after))
    modified = sorted(k for k in set(before) & set(after) if before[k] != after[k])
    if removed or modified:
        return "existing workspace artifacts were modified or removed: " + ", ".join(removed + modified)
    return ""


def _authority_violation(binding: Binding, outcome: OperationOutcome) -> str:
    """Evidence may only name facets the binding is statically authorized to attest."""
    named = [a.get("facet") for a in outcome.attestations] + [f.get("facet") for f in outcome.output_facts]
    bad = sorted({str(f) for f in named if f not in binding.attestable_facets})
    if bad:
        return (f"{binding.operation} emitted evidence for {bad}, outside its attestable facets "
                f"{sorted(binding.attestable_facets)}")
    if outcome.attestations and binding.kind != BindingKind.VALIDATING:
        return f"{binding.operation}: only validating bindings emit attestations; mutations use output_facts"
    if outcome.output_facts and binding.kind != BindingKind.MUTATING:
        return f"{binding.operation}: output_facts are reserved for mutating bindings"
    if outcome.output_facts and not outcome.result:
        return f"{binding.operation}: output_facts without a typed result to justify them"
    return ""


def _result_digest(result: Optional[dict]) -> Optional[str]:
    if not result:
        return None
    blob = json.dumps(result, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def _propagate(run: _Run, binding: Binding, pre: AssemblyReasoning, post: AssemblyReasoning,
               rec: IterationRecord) -> bool:
    """Carry valid attestations across ONE verified sidecar edge when the operation
    does not invalidate (or re-establish) the attested facet.  Writes explicit
    derived attestations; returns whether any was created."""
    src, dst = pre.frontier.get("coordinates"), post.frontier.get("coordinates")
    if not pre.applied_attestations or not src or not dst or src == dst:
        return False
    chain = post.lineage.path_between(src, dst)
    if not chain or len(chain) != 1 or chain[0].source != "sidecar":
        return False
    edge = chain[0]
    if binding.produces and edge.operation not in binding.produces:
        return False
    if post.frontier.get("topology") not in edge.output_shas | {pre.frontier.get("topology")}:
        return False
    blocked = _invalidated(binding) | _established(binding)
    created = False
    for att in pre.applied_attestations:
        f = post.state.facets.get(att.facet)
        if att.facet in blocked or f is None or f.status != U:
            continue
        d = derive_attestation(att, via_operation=binding.operation, output_frontier=post.frontier,
                               run_id=run.run_id)
        path, new = write_attestation(run.ws, d)
        created |= new
        rec.attestations_written.append(run.ws.rel(path))
        run.emit(J.Event.ATTESTED, op_seq=run.op_seq, facet=d.facet, status=d.status.value, attestation=d.id,
                 file=run.ws.rel(path), created=new, derived_from=att.id, via_operation=binding.operation,
                 edge=edge.origin)
    return created


def _bind_output_facts(run: _Run, binding: Binding, call: BoundCall, outcome: OperationOutcome,
                       pre: AssemblyReasoning, post: AssemblyReasoning, rec: IterationRecord) -> bool:
    if not outcome.output_facts:
        return False
    dst = post.frontier.get("coordinates")
    if outcome.status == OpStatus.NOT_REQUIRED:
        bindable = dst is not None and dst == pre.frontier.get("coordinates")
    else:
        produced = {o.get("sha256") for o in outcome.outputs}
        verified = any(dst in e.output_shas and e.source == "sidecar" for e in post.lineage.verified)
        bindable = dst in produced and verified and (
            post.frontier.get("topology") is None or post.frontier.get("topology") in produced
            or post.frontier.get("topology") == pre.frontier.get("topology"))
    if not bindable:
        rec.note = "output facts not recorded: the re-observed frontier is not this operation's verified output"
        return False
    created = False
    for fact in outcome.output_facts:
        # bound to: the verified output frontier (fingerprints), the operation identity,
        # the exact call (request hash) and the typed result that justifies the fact
        request = {"operation": binding.operation, "call_key": call.key,
                   "call_request_sha256": hashlib.sha256(json.dumps(call.request, sort_keys=True,
                                                                     default=str).encode()).hexdigest(),
                   **(fact.get("request") or {})}
        summary = {**(fact.get("summary") or {}), "result_status": outcome.status.value,
                   "result_sha256": _result_digest(outcome.result),
                   "outputs": [o.get("sha256") for o in outcome.outputs]}
        att = make_attestation(post.frontier, fact["facet"], FacetStatus(fact["status"]),
                               validator=fact["validator"], validator_version=fact.get("validator_version", ""),
                               request=request, summary=summary, run_id=run.run_id)
        path, new = write_attestation(run.ws, att)
        created |= new
        rec.attestations_written.append(run.ws.rel(path))
        run.emit(J.Event.ATTESTED, op_seq=run.op_seq, facet=att.facet, status=att.status.value, attestation=att.id,
                 file=run.ws.rel(path), created=new, derived_from=None, produced_by=binding.operation)
    return created


def _failure(reason: StopReason, message: str, op: PlannedOperation, pre: AssemblyReasoning,
             outcome: OperationOutcome, post: AssemblyReasoning) -> _Stop:
    detail = FailureDetail(operation=op.operation, reason=message, pre_state_fp=pre.state_fp,
                           pre_facets=_facets(pre), result=outcome.result, staging_dir=outcome.staging_dir,
                           committed_files=[o["path"] for o in outcome.outputs],
                           current_state_fp=post.state_fp, current_facets=_facets(post))
    stop = _Stop(reason, message, detail)
    stop.observation = post
    return stop


def _finish(run: _Run, obs: Optional[AssemblyReasoning]) -> None:
    report = run.report
    report.finished_at = now()
    if obs is not None:
        report.final_state_fp = obs.state_fp
        report.final_progress = obs.state.progress.value
        report.final_facets = _facets(obs)
        report.frontier = {"coordinates": obs.frontier.get("coordinates_path"),
                           "topology": obs.frontier.get("topology_path")}
        report.decision_answers = [a.model_dump() for a in obs.answers]
        report.stale_attestations = [f"{v.file}: {v.reason}" for v in obs.attestations if not v.valid]
    if run.materialized:
        try:
            _close(run, report)
        finally:
            run.ws.release()


def _close(run: _Run, report: RunReport) -> None:
    ev = J.Event.RUN_COMPLETED if report.ok else J.Event.RUN_STOPPED
    run.emit(ev, stop_reason=report.stop_reason.value, message=report.message,
             state_fp=report.final_state_fp, operations_executed=report.operations_executed,
             frontier=report.frontier)
    run._flush()
    run.ws.write_once(run.ws.run_dir(run.run_id) / "report.json", report.model_dump_json(indent=2) + "\n")
