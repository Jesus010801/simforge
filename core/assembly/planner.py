"""Assembly planner: ``desired_state - current_state = required operations``.

Goal regression over facet predicates, then forward selection:

1. ``relevant`` = target predicates plus, transitively, the ``requires`` of
   every operation that could establish an unmet relevant predicate.
2. Repeatedly apply an operation that establishes an unmet relevant predicate,
   whose ``requires`` hold and whose ``applies_to`` admits the predicate's
   status.  Among several, prefer the one that invalidates the fewest
   currently-satisfied predicates; then the operation name (deterministic,
   independent of catalog order).
3. ``invalidates`` makes predicates unmet again (now *known* changed, i.e.
   ABSENT), which is how e.g. ``SOLVATE`` pulls in core-water cleanup and
   topology synchronization.

Ordering/rendering is delegated to ``SimulationPlan`` + ``WorkflowGraph``.
"""
from __future__ import annotations

from typing import Optional

from core.assembly.models import (
    AssemblyPlan, FacetStatus, MolecularState, OperationKind, PlannedOperation, Progress,
    SkippedOperation,
)
from core.assembly.operations import (
    CATALOG, MASTER_FROM_COMPONENT, RELATIONSHIP_SCOPED, OperationSpec, multi_ligand_message,
)
from core.assembly.state import FACET_ORDER
from core.execution_models import PlanStatus, SimulationPlan, SimulationStep, StepStage, StepType
from workflows.workflow_graph import WorkflowGraph

S, A, I, U, NA = (FacetStatus.SATISFIED, FacetStatus.ABSENT, FacetStatus.INCONSISTENT,
                  FacetStatus.UNKNOWN, FacetStatus.NOT_APPLICABLE)
MAX_STEPS = 64


def desired_state() -> dict:
    return {"name": "simulation_ready",
            "predicates": {p: "satisfied (or not_applicable)" for p in FACET_ORDER}}


def plan_assembly(state: MolecularState, *, pending_decisions: Optional[list[str]] = None,
                  catalog: tuple[OperationSpec, ...] = CATALOG) -> AssemblyPlan:
    pending_decisions = pending_decisions or []
    status = {p: state.facets[p].status for p in FACET_ORDER if p in state.facets}

    if state.progress == Progress.SIMULATION_STARTED:
        return AssemblyPlan(
            status="nothing_to_do",
            skipped=[SkippedOperation(operation=op.name, reason="the frontier system has already entered "
                                      "simulation (mdrun evidence); assemble never modifies a started run")
                     for op in sorted(catalog, key=lambda o: o.name)],
            predicted_final_facets={p: s.value for p, s in status.items()})
    if state.progress == Progress.EMPTY:
        return AssemblyPlan(status="blocked", blocking_reasons=["no coordinate artifact discovered"])

    applicable = {p for p, s in status.items() if s != NA}
    target = [p for p in FACET_ORDER if p in applicable]
    sat = {p for p, s in status.items() if s in (S, NA)}
    changed: set[str] = set()                       # invalidated by the plan -> known ABSENT

    def eff(p: str) -> FacetStatus:
        return A if p in changed else status.get(p, NA)

    def providers(p: str) -> list[OperationSpec]:
        return [op for op in catalog if p in op.establishes]

    relevant = set(target)
    frontier = [p for p in target if p not in sat]
    while frontier:
        p = frontier.pop()
        for op in providers(p):
            for r in op.requires:
                if r in applicable and r not in relevant:
                    relevant.add(r)
                    if r not in sat:
                        frontier.append(r)

    ops: list[PlannedOperation] = []
    blocking: list[str] = []
    provider_of: dict[str, str] = {}
    for _ in range(MAX_STEPS):
        unmet = [p for p in target if p not in sat]
        if not unmet:
            break
        cands: list[tuple[int, str, OperationSpec, list[str]]] = []
        for op in catalog:
            gives = [p for p in op.establishes if p in relevant and p not in sat and eff(p) in op.applies_to]
            if not gives:
                continue
            if not all(r in sat or r not in applicable for r in op.requires):
                continue
            cost = sum(1 for p in op.invalidates if p in sat and p in applicable)
            cands.append((cost, op.name, op, gives))
        if not cands:
            for p in unmet:
                provs = [op for op in providers(p) if eff(p) in op.applies_to]
                if not provs:
                    blocking.append(f"{p} is {eff(p).value}: {state.facets[p].detail} — no operation may "
                                    f"change a {eff(p).value} facet automatically; a decision is required")
                else:
                    missing = sorted({r for op in provs for r in op.requires if r not in sat and r in applicable})
                    blocking.append(f"{p}: providers {[o.name for o in provs]} wait for {missing}")
            break
        cands.sort(key=lambda t: (t[0], t[1]))
        _, _, op, gives = cands[0]
        step_id = f"{len(ops) + 1:02d}_{op.name.lower()}"
        reason = "; ".join(f"{p} is {eff(p).value}: {state.facets[p].detail}" if p not in changed else
                           f"{p} invalidated by {provider_of.get('!' + p, 'an earlier operation')}"
                           for p in gives)
        deps = sorted({provider_of[r] for r in op.requires if r in provider_of})
        ops.append(PlannedOperation(
            step_id=step_id, operation=op.name, title=op.title, kind=op.kind,
            requires=[r for r in op.requires if r in applicable], establishes=list(op.establishes),
            invalidates=[p for p in op.invalidates if p in applicable], reason=reason,
            primitive=op.primitive, depends_on=deps, automatable=op.automatable))
        for p in op.establishes:
            sat.add(p); provider_of[p] = step_id; changed.discard(p)
        for p in op.invalidates:
            if p in applicable and p in sat and p not in op.establishes:
                sat.discard(p); changed.add(p); provider_of["!" + p] = step_id
                provider_of.pop(p, None)
                relevant.add(p)

    _add_ordering_edges(ops)
    planned = {o.operation for o in ops}
    skipped = []
    for op in sorted(catalog, key=lambda o: o.name):
        if op.name in planned:
            continue
        est = [p for p in op.establishes if p in status]
        if est and all(status[p] == NA for p in est):
            skipped.append(SkippedOperation(operation=op.name, reason="not applicable: " + "; ".join(
                f"{p} ({state.facets[p].detail})" for p in est)))
        elif est and all(status[p] == S for p in est):
            skipped.append(SkippedOperation(operation=op.name, reason="already satisfied: " + "; ".join(
                f"{p} — {state.facets[p].detail}" for p in est)))
        elif op.applies_to == frozenset({U}) and not any(status.get(p) == U for p in est):
            skipped.append(SkippedOperation(operation=op.name, reason="check-only operation; the facet is "
                           "not unknown (" + ", ".join(f"{p}={status.get(p).value}" for p in est) + ")"))
        else:
            skipped.append(SkippedOperation(operation=op.name, reason="not required on the derived path to "
                           "simulation_ready (" + ", ".join(f"{p}={status.get(p).value}" for p in est) + ")"))

    plan = AssemblyPlan(status="ready", operations=ops, skipped=skipped,
                        unmet=[p for p in target if p not in sat], blocking_reasons=blocking,
                        predicted_final_facets={p: ("satisfied" if p in sat else eff(p).value)
                                                for p in FACET_ORDER if p in status})
    if any(not o.automatable for o in ops):
        plan.blocking_reasons.append("plan contains external operations that SimForge cannot perform: "
                                     + ", ".join(o.operation for o in ops if not o.automatable))
    boundary = relationship_boundary(state, [o.operation for o in ops])
    if boundary:
        plan.unsupported.append(boundary)
    if pending_decisions:
        plan.status = "decision_required"
        plan.blocking_reasons.append(f"pending decisions: {pending_decisions}")
    elif plan.unmet or plan.blocking_reasons:
        plan.status = "blocked"
    elif not ops:
        plan.status = "nothing_to_do"
    elif plan.unsupported:
        plan.status = "unsupported"
    if ops:
        _order_with_workflow_graph(plan)
    return plan


def relationship_boundary(state: MolecularState, planned: list[str]) -> Optional[str]:
    """The unsupported-operation stop the ligand bindings will raise on this plan, if any.

    The bindings act on one pending relationship (a ligand no master topology covers).  Pending
    are the ligands no topology covers now, plus — when the plan first makes a generated
    component topology the system master — those whose coverage is only inferred from their
    own definition.  The boundary is reached when a relationship-scoped operation is needed
    (planned now, or needed after that master exists) while more than one is pending."""
    creates_master = any(op in MASTER_FROM_COMPONENT for op in planned)
    displaced = [lg for lg in state.ligands if creates_master and lg.topology_coverage == "inferred"]
    pending = [lg for lg in state.ligands if not lg.topology_covered] + displaced
    scoped = [RELATIONSHIP_SCOPED[op] for op in planned if op in RELATIONSHIP_SCOPED]
    if any(lg.preparation_required for lg in displaced):
        scoped.append("NORMALIZE_LIGAND_PARAMETERIZATION")
    if not scoped or len(pending) < 2:
        return None
    # the binding the executor reaches first: normalization precedes pose placement
    op = "NORMALIZE_LIGAND_PARAMETERIZATION" if "NORMALIZE_LIGAND_PARAMETERIZATION" in scoped else scoped[0]
    names = [f"{lg.residue_name} {lg.residue_number}" for lg in state.ligands if lg in pending]
    return multi_ligand_message(op, names)


def _add_ordering_edges(ops: list[PlannedOperation]) -> None:
    """Anti-/output-dependencies so any topological order preserves semantics."""
    for j, b in enumerate(ops):
        deps = set(b.depends_on)
        for a in ops[:j]:
            a_e, a_r, a_i = set(a.establishes), set(a.requires), set(a.invalidates)
            b_e, b_r, b_i = set(b.establishes), set(b.requires), set(b.invalidates)
            if (a_e & b_r) or (a_r & b_i) or (a_e & b_i) or (a_i & b_e) or (a_i & b_r):
                deps.add(a.step_id)
        b.depends_on = sorted(deps)


def _order_with_workflow_graph(plan: AssemblyPlan) -> None:
    stage = {OperationKind.VALIDATE: StepStage.VALIDATION, OperationKind.EXTERNAL: StepStage.PARAMETRIZATION}
    sp = SimulationPlan(status=PlanStatus.READY, steps=[
        SimulationStep(step_id=o.step_id, title=o.title, stage=stage.get(o.kind, StepStage.ASSEMBLY),
                       step_type=StepType.EXTERNAL if not o.automatable else
                       (StepType.VALIDATION if o.kind == OperationKind.VALIDATE else StepType.AUTOMATIC),
                       engine="simforge-assembly", depends_on=o.depends_on,
                       params={"operation": o.operation}) for o in plan.operations])
    graph = WorkflowGraph(sp)
    graph.validate()
    order = [s.step_id for s in graph.to_execution_view()]
    by_id = {o.step_id: o for o in plan.operations}
    plan.operations = [by_id[sid] for sid in order]
    plan.mermaid = graph.render_mermaid(group_by_stage=False)


def as_simulation_plan(plan: AssemblyPlan) -> SimulationPlan:
    """Read-only view of the assembly plan in the existing planning contract."""
    return SimulationPlan(status=PlanStatus.READY if plan.status in ("ready", "nothing_to_do") else PlanStatus.BLOCKED,
                          steps=[SimulationStep(step_id=o.step_id, title=o.title, stage=StepStage.ASSEMBLY,
                                                engine="simforge-assembly", depends_on=o.depends_on,
                                                params={"operation": o.operation}) for o in plan.operations])
