"""Typed requests and results of the GROMACS execution primitives."""
from __future__ import annotations

from enum import Enum
from typing import Any, Literal, Optional

from pydantic import BaseModel, Field, model_validator

SCHEMA_VERSION = "simforge-gromacs-op/0.1"


# ═══════════════════════════════════════════════════════════════════════════════
# Requests (explicit scientific parameters; no hidden defaults)
# ═══════════════════════════════════════════════════════════════════════════════

class BoxRequest(BaseModel):
    """An explicit box request.  There is no default box.

    * ``mode="vectors"`` — set rectangular box lengths ``vectors_nm`` (x, y, z).
      Coordinates are translated only if ``center=True`` (rigid translation that
      puts the geometric centre at the box centre); otherwise they are untouched.
    * ``mode="distance"`` — box of ``box_type`` with at least ``distance_nm``
      between the solute and the box faces; GROMACS always centres in this mode.

    Rotation is never part of this primitive (no ``-princ``).
    ``membrane_policy`` guards periodic bilayers: by default only the membrane
    normal axis may change and distance mode is rejected.
    """
    mode: Literal["vectors", "distance"]
    vectors_nm: Optional[tuple[float, float, float]] = None
    distance_nm: Optional[float] = None
    box_type: Literal["rectangular", "cubic", "dodecahedron", "octahedron"] = "rectangular"
    center: bool = False
    membrane_policy: Literal["normal_axis_only", "allow_lateral_change"] = "normal_axis_only"

    @model_validator(mode="after")
    def _consistent(self) -> "BoxRequest":
        if self.mode == "vectors":
            if self.vectors_nm is None or self.distance_nm is not None:
                raise ValueError("mode='vectors' requires vectors_nm and no distance_nm")
            if any(v <= 0 for v in self.vectors_nm):
                raise ValueError("box vectors must be positive")
            if self.box_type != "rectangular":
                raise ValueError("mode='vectors' supports rectangular boxes only")
        else:
            if self.distance_nm is None or self.vectors_nm is not None:
                raise ValueError("mode='distance' requires distance_nm and no vectors_nm")
            if self.distance_nm <= 0:
                raise ValueError("distance_nm must be positive")
            if not self.center:
                self.center = True          # GROMACS centres in distance mode; make it explicit
        return self


class SolvateRequest(BaseModel):
    """``water_coordinates`` is *placement* geometry only (e.g. ``spc216.gro`` from
    the GROMACS library, or a path).  The physics comes from the topology's
    ``water_moleculetype`` — resolved semantically when omitted.  The two are
    checked for structural compatibility; no water model is inferred from the
    template file name.
    """
    water_coordinates: str = Field(..., description="library name or path of the placement template")
    water_moleculetype: Optional[str] = None


class IonRequest(BaseModel):
    """``seed`` is required: the primitive never invents stochastic policy.

    ``mdp`` is the caller's ionization/preparation run input (path).  When
    omitted, SimForge generates its default ionization protocol (PME
    electrostatics, see ``commands.DEFAULT_IONS_MDP``).  Scientific settings are never
    rewritten; only the ``include`` search path is added so the topology's
    relative includes resolve from the staging directory.

    There is no ``maxwarn`` knob: grompp warnings are handled by a semantic
    policy (``GromppWarningPolicy``) that allows exactly the warnings expected
    for the request and fails on anything else.
    """
    cation: str
    anion: str
    neutralize: bool
    target_concentration_molar: Optional[float] = None
    seed: int
    mdp: Optional[str] = None

    @model_validator(mode="after")
    def _consistent(self) -> "IonRequest":
        if not self.neutralize and not self.target_concentration_molar:
            raise ValueError("nothing to do: neutralize=False and no target_concentration_molar")
        if self.target_concentration_molar is not None and self.target_concentration_molar < 0:
            raise ValueError("target_concentration_molar must be >= 0")
        return self


# ═══════════════════════════════════════════════════════════════════════════════
# Results
# ═══════════════════════════════════════════════════════════════════════════════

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


class GmxInvocation(BaseModel):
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


class GromppWarning(BaseModel):
    category: str                    # normalized, e.g. "net_charge_before_ionization" | "unclassified"
    accepted: bool
    location: str = ""               # e.g. "topol.top, line 680"
    text: str                        # complete original GROMACS warning text


class GromppWarningPolicy(BaseModel):
    coulombtype: Optional[str] = None
    maxwarn_used: int
    expected: list[str] = Field(default_factory=list)
    observed: list[GromppWarning] = Field(default_factory=list)
    unexpected: list[GromppWarning] = Field(default_factory=list)
    passed: Optional[bool] = None


class Violation(BaseModel):
    field: str
    message: str


class OperationResult(BaseModel):
    schema_version: str = SCHEMA_VERSION
    operation: str
    status: OpStatus
    request: dict[str, Any]
    inputs: list[FileFingerprint] = Field(default_factory=list)
    outputs: list[FileFingerprint] = Field(default_factory=list)
    invocations: list[GmxInvocation] = Field(default_factory=list)
    staged_files: dict[str, str] = Field(default_factory=dict)   # staging name -> role/description
    checks: list[Check] = Field(default_factory=list)
    preconditions: list[Violation] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    staging_dir: Optional[str] = None
    provenance_path: Optional[str] = None
    gromacs_version: Optional[str] = None
    simforge_version: Optional[str] = None

    @property
    def ok(self) -> bool:
        return self.status in (OpStatus.SUCCEEDED, OpStatus.REUSED)

    def check(self, name: str) -> Optional[Check]:
        for c in self.checks:
            if c.name == name:
                return c
        return None


class SetBoxResult(OperationResult):
    operation: str = "set_box"
    atom_count: Optional[int] = None
    box_before_nm: Optional[list[float]] = None
    box_after_nm: Optional[list[float]] = None
    translation_nm: Optional[list[float]] = None
    max_internal_deviation_nm: Optional[float] = None
    membrane_normal_axis: Optional[str] = None


class SolvateResult(OperationResult):
    operation: str = "solvate"
    water_template: Optional[str] = None
    water_moleculetype: Optional[str] = None
    atoms_per_water: Optional[int] = None
    n_atoms_in: Optional[int] = None
    n_atoms_out: Optional[int] = None
    waters_added: Optional[int] = None
    topology_water_before: Optional[int] = None
    topology_water_after: Optional[int] = None


class AddIonsResult(OperationResult):
    operation: str = "add_ions"
    neutralize: Optional[bool] = None
    requested_concentration_molar: Optional[float] = None
    seed: Optional[int] = None
    cation: Optional[str] = None
    anion: Optional[str] = None
    cation_charge: Optional[int] = None
    anion_charge: Optional[int] = None
    n_cations: Optional[int] = None
    n_anions: Optional[int] = None
    n_salt_pairs: Optional[int] = None
    net_counterions: Optional[int] = None              # signed: >0 extra cations, <0 extra anions
    solvent_moleculetype: Optional[str] = None
    solvent_group_atom_range: Optional[list[int]] = None
    solvent_before: Optional[int] = None
    solvent_after: Optional[int] = None
    replaced_solvent_indices: list[int] = Field(default_factory=list)   # 0-based, within the input solvent block
    net_charge_before_e: Optional[float] = None
    net_charge_after_e: Optional[float] = None
    box_volume_nm3: Optional[float] = None
    salt_pair_molarity_from_box_volume: Optional[float] = None
    salt_pair_molarity_from_water_ratio_estimate: Optional[float] = None
    mdp_source: Optional[str] = None                     # "simforge_default_ionization_protocol" | caller path
    coulombtype: Optional[str] = None
    grompp_warning_policy: Optional[GromppWarningPolicy] = None
