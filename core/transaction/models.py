"""Generic typed results shared by every transactional SimForge primitive.

Extracted from ``core.gromacs.models`` (S2) so that non-GROMACS mutation
layers (``core.ligand_ops``) share the same result contract without depending
on GROMACS execution.  ``core.gromacs.models`` re-exports these names.
"""
from __future__ import annotations

from enum import Enum
from typing import Any, Literal, Optional

from pydantic import BaseModel, Field


class OpStatus(str, Enum):
    RENDERED = "rendered"                       # execute=False: commands only, nothing written
    SUCCEEDED = "succeeded"
    REUSED = "reused"                           # provenance proved outputs are current
    FAILED = "failed"                           # gmx failed or a blocking postcondition failed
    PRECONDITION_FAILED = "precondition_failed"
    TOOL_UNAVAILABLE = "tool_unavailable"
    #: outputs were promoted but the provenance sidecar could not be, and the
    #: outputs could not be rolled back — never reported as success
    OUTPUT_PROMOTED_PROVENANCE_FAILED = "output_promoted_provenance_failed"
    #: the requested state already holds; nothing was written (not a mutation)
    NOT_REQUIRED = "not_required"


class ToolInvocation(BaseModel):
    """One external-tool command.  ``gmx_version`` is the tool version (GROMACS today)."""
    argv: list[str]                             # staging-relative paths; deterministic
    stdin: Optional[str] = None
    cwd_role: str = "staging"
    returncode: Optional[int] = None
    duration_s: Optional[float] = None
    gmx_version: Optional[str] = None
    stdout_tail: str = ""
    stderr_tail: str = ""
    error_summary: str = ""


class FileFingerprint(BaseModel):
    role: str
    path: str
    sha256: str
    size_bytes: int


class Check(BaseModel):
    name: str
    passed: bool
    severity: Literal["blocking", "advisory"] = "blocking"
    detail: str = ""
    values: dict[str, Any] = Field(default_factory=dict)


class Violation(BaseModel):
    field: str
    message: str


class OperationResult(BaseModel):
    schema_version: str = "simforge-op/0.1"
    operation: str
    status: OpStatus
    request: dict[str, Any]
    inputs: list[FileFingerprint] = Field(default_factory=list)
    outputs: list[FileFingerprint] = Field(default_factory=list)
    invocations: list[ToolInvocation] = Field(default_factory=list)
    staged_files: dict[str, str] = Field(default_factory=dict)   # staging name -> role/description
    checks: list[Check] = Field(default_factory=list)
    preconditions: list[Violation] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    staging_dir: Optional[str] = None
    provenance_path: Optional[str] = None
    gromacs_version: Optional[str] = None
    simforge_version: Optional[str] = None

    # Two independent questions a pipeline asks of every result:
    #
    #   ok      — is this a valid terminal outcome (may the pipeline continue)?
    #   changed — did files/state change (must downstream state be invalidated)?
    #
    #   status                              ok     changed
    #   succeeded                           True   True
    #   reused                              True   False
    #   not_required  (idempotent no-op)    True   False
    #   rendered      (commands only)       False  False
    #   failed / precondition_failed /
    #   tool_unavailable                    False  False   (nothing promoted)
    #   output_promoted_provenance_failed   False  True    (outputs may be present
    #                                                       without provenance)

    @property
    def ok(self) -> bool:
        return self.status in (OpStatus.SUCCEEDED, OpStatus.REUSED, OpStatus.NOT_REQUIRED)

    @property
    def changed(self) -> bool:
        return self.status in (OpStatus.SUCCEEDED, OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED)

    def check(self, name: str) -> Optional[Check]:
        for c in self.checks:
            if c.name == name:
                return c
        return None
