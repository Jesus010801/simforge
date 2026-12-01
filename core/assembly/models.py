"""Typed contracts of the assembly reasoning layer.

Confidence is never a free-floating score.  Every ``Classification`` keeps the
``Evidence`` that produced it, and its ``Tier`` is derived deterministically by
``tier_from_evidence`` from the *strength* of that evidence:

    decisive  -> CERTAIN   (structural proof, e.g. explicit-graph isomorphism)
    strong    -> HIGH      (e.g. isomorphism on a *perceived* bond graph)
    moderate  -> MEDIUM
    weak      -> LOW       (names, filenames, titles — never more than this)

A contradiction lowers the tier by one step; a decisive contradiction rejects
the classification (``Tier.NONE``).
"""
from __future__ import annotations

from enum import Enum
from typing import Any, Optional

from pydantic import BaseModel, Field


SCHEMA_VERSION = "simforge-assembly/0.1"


# ═══════════════════════════════════════════════════════════════════════════════
# Evidence / confidence
# ═══════════════════════════════════════════════════════════════════════════════

class Strength(str, Enum):
    DECISIVE = "decisive"
    STRONG = "strong"
    MODERATE = "moderate"
    WEAK = "weak"


class Tier(str, Enum):
    CERTAIN = "CERTAIN"
    HIGH = "HIGH"
    MEDIUM = "MEDIUM"
    LOW = "LOW"
    NONE = "NONE"


_TIER_ORDER = [Tier.NONE, Tier.LOW, Tier.MEDIUM, Tier.HIGH, Tier.CERTAIN]
_STRENGTH_TIER = {Strength.DECISIVE: Tier.CERTAIN, Strength.STRONG: Tier.HIGH,
                  Strength.MODERATE: Tier.MEDIUM, Strength.WEAK: Tier.LOW}


def tier_rank(t: Tier) -> int:
    return _TIER_ORDER.index(t)


class Evidence(BaseModel):
    kind: str
    detail: str
    strength: Strength
    contradiction: bool = False
    sources: list[str] = Field(default_factory=list)     # artifact ids
    value: Any = None


def tier_from_evidence(evidence: list[Evidence]) -> Tier:
    support = [e for e in evidence if not e.contradiction]
    against = [e for e in evidence if e.contradiction]
    if any(e.strength == Strength.DECISIVE for e in against):
        return Tier.NONE
    if not support:
        return Tier.NONE
    best = max(tier_rank(_STRENGTH_TIER[e.strength]) for e in support)
    if against:
        best = max(1, best - 1)
    return _TIER_ORDER[best]


class Classification(BaseModel):
    label: str
    tier: Tier
    evidence: list[Evidence] = Field(default_factory=list)
    alternatives: list[str] = Field(default_factory=list)

    @classmethod
    def from_evidence(cls, label: str, evidence: list[Evidence],
                      alternatives: Optional[list[str]] = None) -> "Classification":
        return cls(label=label, tier=tier_from_evidence(evidence), evidence=evidence,
                   alternatives=alternatives or [])


# ═══════════════════════════════════════════════════════════════════════════════
# Artifacts
# ═══════════════════════════════════════════════════════════════════════════════

class ArtifactStatus(str, Enum):
    ACTIVE = "active"                         # part of the resolved frontier
    COMPONENT_SOURCE = "component_source"     # feeds the frontier (ITP, ligand geometry, ff)
    SUPERSEDED = "superseded"                 # older stage, kept as provenance/history
    SIMULATION_PRODUCT = "simulation_product" # produced by grompp/mdrun
    DUPLICATE = "duplicate"                   # byte-identical to another artifact
    AUXILIARY = "auxiliary"                   # recognized; not part of the molecular state (mdp, ndx, reports)
    UNUSED = "unused"                         # parsed molecular artifact not used by the frontier
    UNRESOLVED = "unresolved"                 # adapter failed / no role could be assigned
    NOT_ADAPTED = "recognized_not_adapted"    # format recognized, no S1 adapter
    UNRECOGNIZED = "unrecognized"


class ArtifactRecord(BaseModel):
    id: str                                   # content id (sha256 prefix)
    path: str                                 # relative to the project root
    sha256: str                               # content digest (see fingerprint_mode)
    fingerprint_mode: str = "strong"          # strong = full sha256 | fast = size+mtime+edges (large binaries)
    size_bytes: int
    format: str
    format_classification: Classification
    role: Optional[Classification] = None
    status: ArtifactStatus = ArtifactStatus.UNRESOLVED
    status_reason: str = ""
    duplicate_of: Optional[str] = None
    summary: dict[str, Any] = Field(default_factory=dict)
    warnings: list[str] = Field(default_factory=list)


class Relationship(BaseModel):
    id: str
    kind: str                                 # e.g. "ligand_pose_parameterization"
    subject: str
    object: str
    classification: Classification
    details: dict[str, Any] = Field(default_factory=dict)


# ═══════════════════════════════════════════════════════════════════════════════
# Decisions (scientifically meaningful ambiguity)
# ═══════════════════════════════════════════════════════════════════════════════

class DecisionOption(BaseModel):
    key: str
    label: str
    evidence: list[Evidence] = Field(default_factory=list)


class Decision(BaseModel):
    id: str
    question: str
    context: str
    options: list[DecisionOption]
    blocking: bool = True
    resolved_key: Optional[str] = None
    resolved_by: Optional[str] = None         # "user" | None


# ═══════════════════════════════════════════════════════════════════════════════
# MolecularState
# ═══════════════════════════════════════════════════════════════════════════════

class Progress(str, Enum):
    EMPTY = "empty"
    INPUTS = "inputs"
    PARTIALLY_ASSEMBLED = "partially_assembled"
    ASSEMBLED = "assembled"
    SOLVATED = "solvated"
    IONIZED = "ionized"
    SIMULATION_STARTED = "simulation_started"


class FacetStatus(str, Enum):
    SATISFIED = "satisfied"
    ABSENT = "absent"
    INCONSISTENT = "inconsistent"
    UNKNOWN = "unknown"                       # never treated as ABSENT
    NOT_APPLICABLE = "not_applicable"


class Facet(BaseModel):
    name: str
    status: FacetStatus
    detail: str = ""
    evidence: list[Evidence] = Field(default_factory=list)


class StateComponent(BaseModel):
    id: str
    kind: str                                 # protein | membrane | ligand | cofactor | water | ions | nucleic_acid | other
    label: str
    resnames: list[str] = Field(default_factory=list)
    residue_count: int = 0
    atom_count: int = 0
    heavy_atom_count: Optional[int] = None
    hydrogen_count: Optional[int] = None
    segments: Optional[int] = None            # protein chains / molecules if known
    topology_molecules: list[str] = Field(default_factory=list)
    topology_covered: Optional[bool] = None
    classification: Classification


class LigandState(BaseModel):
    component_id: str
    residue_name: str
    residue_number: int
    atom_count: int
    heavy_atoms: int
    hydrogens: int
    pose_kind: str                            # "coordinates_only" | "parameterized_geometry"
    topology_covered: bool
    parameterization: Optional[str] = None    # relationship id
    parameterization_molecule: Optional[str] = None
    #: what covers the ligand: "master" (the frontier's master topology), "inferred" (no master
    #: topology; coverage inferred from the ligand's own definition) or "none"
    topology_coverage: str = "none"
    #: inferred coverage only: integrating the covering definition into a master still needs a
    #: relationship-scoped preparation (inline [ atomtypes ] or a generic moleculetype name)
    preparation_required: bool = False


class FrontierChoice(BaseModel):
    coordinates: Optional[str] = None         # artifact id
    topology: Optional[str] = None            # artifact id (master .top) or None
    reasons: list[str] = Field(default_factory=list)
    superseded: list[dict[str, str]] = Field(default_factory=list)
    run_products: list[dict[str, str]] = Field(default_factory=list)


class MolecularState(BaseModel):
    root: str
    progress: Progress
    progress_evidence: list[Evidence] = Field(default_factory=list)
    frontier: FrontierChoice = Field(default_factory=FrontierChoice)
    components: list[StateComponent] = Field(default_factory=list)
    ligands: list[LigandState] = Field(default_factory=list)
    facets: dict[str, Facet] = Field(default_factory=dict)
    net_charge: Optional[float] = None
    forcefield: Optional[str] = None
    warnings: list[str] = Field(default_factory=list)

    def facet(self, name: str) -> Facet:
        return self.facets[name]

    def has(self, kind: str) -> bool:
        return any(c.kind == kind for c in self.components)


# ═══════════════════════════════════════════════════════════════════════════════
# Operations and plan
# ═══════════════════════════════════════════════════════════════════════════════

class OperationKind(str, Enum):
    CONSTRUCT = "construct"
    REPAIR = "repair"
    VALIDATE = "validate"
    EXTERNAL = "external"                     # cannot be automated by SimForge


class PlannedOperation(BaseModel):
    step_id: str
    operation: str
    title: str
    kind: OperationKind
    requires: list[str]
    establishes: list[str]
    invalidates: list[str]
    reason: str
    primitive: str = ""
    depends_on: list[str] = Field(default_factory=list)
    automatable: bool = True


class SkippedOperation(BaseModel):
    operation: str
    reason: str


class AssemblyPlan(BaseModel):
    target: str = "simulation_ready"
    status: str                               # ready | unsupported | blocked | decision_required | nothing_to_do
    operations: list[PlannedOperation] = Field(default_factory=list)
    skipped: list[SkippedOperation] = Field(default_factory=list)
    unmet: list[str] = Field(default_factory=list)
    blocking_reasons: list[str] = Field(default_factory=list)
    predicted_final_facets: dict[str, str] = Field(default_factory=dict)
    #: execution boundaries the plan will reach (the binding's unsupported_operation message);
    #: status "unsupported": the operations before the boundary are executable, it is not
    unsupported: list[str] = Field(default_factory=list)
    mermaid: str = ""
    #: semantic fingerprint of the MolecularState this plan was derived from; an
    #: executor may act on the plan only while the observed state still has it
    state_fingerprint: Optional[str] = None

    @property
    def assembly_operations(self) -> list[PlannedOperation]:
        return [o for o in self.operations if o.kind != OperationKind.VALIDATE]

    @property
    def validation_operations(self) -> list[PlannedOperation]:
        return [o for o in self.operations if o.kind == OperationKind.VALIDATE]


class AssemblyManifest(BaseModel):
    schema_version: str = SCHEMA_VERSION
    mode: str                                 # "dry-run" | "inspect" | "execute" (one observation)
    root: str
    options: dict[str, Any] = Field(default_factory=dict)
    artifacts: list[ArtifactRecord]
    relationships: list[Relationship]
    decisions: list[Decision]
    initial_state: MolecularState
    desired_state: dict[str, Any]
    plan: Optional[AssemblyPlan] = None
    transformations: list[dict[str, Any]] = Field(default_factory=list)   # empty in S1
    warnings: list[str] = Field(default_factory=list)
    environment: dict[str, Any] = Field(default_factory=dict)
    # ── evidence beyond the files (S5; empty when no assembly workspace exists) ──
    state_fingerprint: Optional[str] = None
    frontier_fingerprints: dict[str, Optional[str]] = Field(default_factory=dict)
    target: Optional[dict[str, Any]] = None
    #: where the planning parameters came from: assembly_target | execute_unspecified |
    #: explicit_flags | legacy_planning_defaults (S1 assumptions, not a user choice)
    target_source: Optional[str] = None
    attestations: list[dict[str, Any]] = Field(default_factory=list)
    decision_answers: list[dict[str, Any]] = Field(default_factory=list)
    lineage: list[dict[str, Any]] = Field(default_factory=list)
