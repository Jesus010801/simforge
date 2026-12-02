"""Typed contracts of the assembly executor (run report, outcomes, stop reasons)."""
from __future__ import annotations

from enum import Enum
from typing import Any, Optional

from pydantic import BaseModel, Field

from core.transaction.models import OpStatus

REPORT_SCHEMA = "simforge-assembly-run/0.1"


class StopReason(str, Enum):
    CONVERGED = "converged"                         # simulation_ready reached after >= 1 operation
    NOTHING_TO_DO = "nothing_to_do"                 # already ready, or the system is already simulating
    DECISION_REQUIRED = "decision_required"
    BLOCKED = "blocked"
    EXTERNAL_REQUIRED = "external_required"         # an operation SimForge cannot perform
    UNSUPPORTED_OPERATION = "unsupported_operation" # no executable binding (yet)
    PARAMETER_REQUIRED = "parameter_required"       # target lacks a value the operation needs
    OPERATION_FAILED = "operation_failed"
    PRECONDITION_FAILED = "precondition_failed"
    TOOL_UNAVAILABLE = "tool_unavailable"
    PROVENANCE_FAILED = "provenance_failed"         # output_promoted_provenance_failed
    INVALID_RESULT = "invalid_result"               # e.g. RENDERED in execute mode, a validation that wrote files
    EFFECT_NOT_OBSERVED = "effect_not_observed"
    NO_PROGRESS = "no_progress"
    LOOP_DETECTED = "loop_detected"
    MAX_ITER = "max_iter"
    OPERATION_LIMIT = "operation_limit"             # --max-operations reached (user request)
    LOCKED = "locked"
    INTERNAL_ERROR = "internal_error"               # unexpected exception / interruption (never a success)


#: stop reasons that end a run successfully
SUCCESS = frozenset({StopReason.CONVERGED, StopReason.NOTHING_TO_DO})


class OperationOutcome(BaseModel):
    """What one binding invocation did.  ``changed`` is explicit, never inferred:
    a validation produces knowledge (attestations) without changing molecular files."""
    status: OpStatus
    changed: bool
    message: str = ""
    result: Optional[dict[str, Any]] = None             # typed OperationResult dump (S2-S4 contract)
    outputs: list[dict[str, str]] = Field(default_factory=list)   # {role, path(rel), sha256}
    attestations: list[dict[str, Any]] = Field(default_factory=list)
    #: findings about the operation's OWN result ({facet, status, validator, request,
    #: summary}), interpreted by the binding.  The executor rejects any facet outside the
    #: binding's static ``attestable_facets`` (INVALID_RESULT) and binds the rest to the
    #: re-observed frontier only when that frontier is a verified output of this
    #: operation (or, for NOT_REQUIRED, the unchanged input it examined), together with
    #: the operation identity, the call's request hash and the typed result digest
    output_facts: list[dict[str, Any]] = Field(default_factory=list)
    staging_dir: Optional[str] = None

    @property
    def ok(self) -> bool:
        return self.status in (OpStatus.SUCCEEDED, OpStatus.REUSED, OpStatus.NOT_REQUIRED)


class IterationRecord(BaseModel):
    index: int
    state_fp: str
    progress: str
    plan_status: str
    planned: list[str] = Field(default_factory=list)
    operation: Optional[str] = None
    covers: list[str] = Field(default_factory=list)
    outcome: Optional[OperationOutcome] = None
    effect: Optional[dict[str, Any]] = None
    attestations_written: list[str] = Field(default_factory=list)
    observation: Optional[str] = None                   # snapshot path (root-relative)
    note: str = ""


class FailureDetail(BaseModel):
    operation: str
    reason: str
    pre_state_fp: str
    pre_facets: dict[str, str] = Field(default_factory=dict)
    result: Optional[dict[str, Any]] = None
    staging_dir: Optional[str] = None
    committed_files: list[str] = Field(default_factory=list)
    current_state_fp: Optional[str] = None
    current_facets: dict[str, str] = Field(default_factory=dict)


class RunReport(BaseModel):
    schema_version: str = REPORT_SCHEMA
    run_id: str
    root: str
    workspace: str
    workspace_written: bool = False
    started_at: str
    finished_at: str = ""
    stop_reason: StopReason
    message: str = ""
    iterations: list[IterationRecord] = Field(default_factory=list)
    operations_executed: int = 0
    initial_state_fp: str = ""
    final_state_fp: str = ""
    final_progress: str = ""
    final_facets: dict[str, str] = Field(default_factory=dict)
    frontier: dict[str, Optional[str]] = Field(default_factory=dict)   # coordinates / topology paths
    decisions: list[dict[str, Any]] = Field(default_factory=list)       # pending (when DECISION_REQUIRED)
    decision_answers: list[dict[str, Any]] = Field(default_factory=list)
    stale_attestations: list[str] = Field(default_factory=list)
    interrupted_operations: list[dict[str, Any]] = Field(default_factory=list)
    failure: Optional[FailureDetail] = None
    resume_command: str = ""

    @property
    def ok(self) -> bool:
        return self.stop_reason in SUCCESS
