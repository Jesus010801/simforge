"""Operation bindings: catalog operation -> one atomic executable unit.

The catalog (``core.assembly.operations``) stays declarative.  The executor
owns this registry; a binding may *cover* several catalog operations that one
primitive performs in a single transaction (e.g. pose transfer + coordinate
replacement).

``default_registry()`` is the base: every catalog entry resolves to an
``UnsupportedBinding`` (or ``ExternalBinding`` for work SimForge cannot do).
``real_bindings.execution_registry()`` — what ``simforge assemble --execute``
uses — overrides exactly the post-topology tail (S5b); everything else stays
explicitly unsupported.  Test bindings are injected through
``execute(..., registry=...)`` only.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import TYPE_CHECKING, Any, Optional, Union

from core.assembly.models import OperationKind, PlannedOperation
from core.assembly.operations import CATALOG, OperationSpec
from core.assembly_execution.models import OperationOutcome, StopReason

if TYPE_CHECKING:
    from core.assembly.pipeline import AssemblyReasoning
    from core.assembly.target import AssemblyTarget
    from core.assembly_execution.workspace import Workspace


class BindingKind(str, Enum):
    MUTATING = "mutating"          # writes new molecular artifacts (workspace only) via a transaction
    VALIDATING = "validating"      # read-only; may only produce attestations
    UNSUPPORTED = "unsupported"
    EXTERNAL = "external"


@dataclass
class ExecutionContext:
    root: Path
    workspace: "Workspace"
    observation: "AssemblyReasoning"
    operation: PlannedOperation
    run_id: str
    target: Optional["AssemblyTarget"] = None

    @property
    def state(self):
        return self.observation.state

    @property
    def frontier(self) -> dict[str, Optional[str]]:
        return self.observation.frontier

    def frontier_path(self, role: str) -> Optional[Path]:
        rel = self.frontier.get(f"{role}_path")
        return (self.root / rel) if rel else None


@dataclass
class BoundCall:
    operation: str
    request: dict[str, Any] = field(default_factory=dict)
    inputs: dict[str, Path] = field(default_factory=dict)       # role -> existing file (hashed before running)
    outputs: dict[str, Path] = field(default_factory=dict)      # role -> intended new file (workspace)
    key: str = ""
    data: dict[str, Any] = field(default_factory=dict)


@dataclass
class Stop:
    reason: StopReason
    message: str
    #: scientific choices the operation needs (``{id, question, options, answer_via}``);
    #: a missing target parameter is a Decision, never a default
    decisions: list[dict[str, Any]] = field(default_factory=list)


@dataclass
class Stale:
    """The binding was prepared against an observation whose relevant artifacts no longer
    match the files (e.g. a ligand mapping's bound fingerprints changed): do not execute,
    re-observe and re-plan.  Not a failure; cycles are bounded by the executor's guards."""
    message: str


def parameter_decision(field_path: str, question: str, options: Optional[list[dict]] = None) -> dict[str, Any]:
    return {"id": f"target.{field_path}", "question": question, "context": "required by the next operation; "
            "SimForge never invents it", "options": options or [], "answer_via": f"--target ({field_path})",
            "blocking": True}


class Binding:
    operation: str = ""
    covers: tuple[str, ...] = ()
    kind: BindingKind = BindingKind.UNSUPPORTED
    #: operation names a verified provenance sidecar of this binding carries
    produces: tuple[str, ...] = ()
    #: the ONLY facets this binding may attest (validation attestations and mutation
    #: ``output_facts``); a static contract of the binding, never taken from a primitive's
    #: payload.  Must be a subset of what the covered catalog operations establish.
    attestable_facets: frozenset[str] = frozenset()
    #: established facets whose truth is settled by a later *validation* of the
    #: result (e.g. ions against the target): after this binding they must no longer
    #: be ABSENT/INCONSISTENT, and may be UNKNOWN until that validation runs
    deferred_facets: frozenset[str] = frozenset()

    def prepare(self, ctx: ExecutionContext) -> Union[BoundCall, Stop, "Stale"]:
        raise NotImplementedError

    def run(self, call: BoundCall, ctx: ExecutionContext) -> OperationOutcome:
        raise NotImplementedError


class UnsupportedBinding(Binding):
    kind = BindingKind.UNSUPPORTED

    def __init__(self, spec: OperationSpec):
        self.operation, self.covers, self.spec = spec.name, (spec.name,), spec

    def prepare(self, ctx: ExecutionContext) -> Stop:
        return Stop(StopReason.UNSUPPORTED_OPERATION,
                    f"{self.operation}: no executable binding in this SimForge version "
                    f"(primitive '{self.spec.primitive}' is not connected to assemble --execute)")


class ExternalBinding(Binding):
    kind = BindingKind.EXTERNAL

    def __init__(self, spec: OperationSpec):
        self.operation, self.covers, self.spec = spec.name, (spec.name,), spec

    def prepare(self, ctx: ExecutionContext) -> Stop:
        return Stop(StopReason.EXTERNAL_REQUIRED,
                    f"{self.operation}: {self.spec.title} — SimForge cannot perform this step "
                    f"({self.spec.primitive}); provide its result in the project directory and rerun")


class Registry:
    def __init__(self, bindings: dict[str, Binding]):
        self._b = dict(bindings)

    def get(self, operation: str) -> Binding:
        return self._b[operation]

    def __contains__(self, operation: str) -> bool:
        return operation in self._b

    def operations(self) -> list[str]:
        return sorted(self._b)

    def with_bindings(self, *bindings: Binding) -> "Registry":
        """A copy with ``bindings`` registered under every operation they cover."""
        b = dict(self._b)
        for x in bindings:
            for op in x.covers:
                b[op] = x
        return Registry(b)

    def check(self, catalog: tuple[OperationSpec, ...] = CATALOG) -> list[str]:
        """Every catalog operation must have exactly one binding that covers it."""
        problems = []
        for spec in catalog:
            if spec.name not in self._b:
                problems.append(f"{spec.name}: no binding")
                continue
            x = self._b[spec.name]
            if spec.name not in x.covers:
                problems.append(f"{spec.name}: bound to {x.operation}, which does not cover it")
            if spec.kind == OperationKind.EXTERNAL and x.kind not in (BindingKind.EXTERNAL,):
                problems.append(f"{spec.name}: external operation bound as {x.kind.value}")
            if spec.kind == OperationKind.VALIDATE and x.kind == BindingKind.MUTATING:
                problems.append(f"{spec.name}: validation operation bound to a mutating binding")
        seen: set[int] = set()
        for x in self._b.values():
            if id(x) in seen:
                continue
            seen.add(id(x))
            allowed = {p for name in x.covers for spec in catalog if spec.name == name for p in spec.establishes}
            extra = sorted(set(x.attestable_facets) - allowed)
            if extra:
                problems.append(f"{x.operation}: may not attest {extra} (its operations establish {sorted(allowed)})")
            extra = sorted(set(x.deferred_facets) - allowed)
            if extra:
                problems.append(f"{x.operation}: cannot defer {extra} (its operations establish {sorted(allowed)})")
        return problems


def default_registry(catalog: tuple[OperationSpec, ...] = CATALOG) -> Registry:
    """The registry ``simforge assemble --execute`` uses (S5a: nothing scientific bound)."""
    return Registry({s.name: (ExternalBinding(s) if s.kind == OperationKind.EXTERNAL or not s.automatable
                              else UnsupportedBinding(s)) for s in catalog})
