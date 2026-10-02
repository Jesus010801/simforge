"""Typed requests/results of the transactional ligand primitives (S3)."""
from __future__ import annotations

from typing import Literal, Optional

from pydantic import BaseModel, Field

from core.transaction.models import OperationResult

SCHEMA_VERSION = "simforge-ligand-op/0.1"


# ═══════════════════════════════════════════════════════════════════════════════
# Mapping contract (S1 decides, S3 executes)
# ═══════════════════════════════════════════════════════════════════════════════

class ArtifactBinding(BaseModel):
    """The exact source an S1 mapping was derived from.  ``digest``/``mode``
    follow ``analysis.campaign.fingerprint.fingerprint_file`` (as in S1)."""
    path: str
    digest: str
    mode: str = "strong"


class LigandMapping(BaseModel):
    """An approved heavy-atom correspondence produced by the S1 identity resolver.

    ``reference_to_pose`` maps 0-based atom indices of the parameterized
    moleculetype to 0-based atom indices *within the pose residue*.
    S3 never recomputes it; it refuses to run if any bound source changed.
    """
    pose: ArtifactBinding
    pose_resname: str
    pose_resnum: int
    pose_atom_range: tuple[int, int]                  # 1-based inclusive range in the system file
    parameterization_topology: ArtifactBinding
    parameterization_geometry: ArtifactBinding
    moleculetype: str
    reference_to_pose: dict[int, int]
    method: str
    confidence: str                                   # S1 Tier value
    decision: Optional[str] = None                    # resolved S1 decision key, if one was needed


# ═══════════════════════════════════════════════════════════════════════════════
# Pose transfer (pure decision)
# ═══════════════════════════════════════════════════════════════════════════════

PoseDecision = Literal["no_transfer_required", "rigid_transfer", "geometry_incompatible", "mapping_invalid"]


class PoseTransferPolicy(BaseModel):
    pose_transfer_threshold_nm: float = 0.01          # direct RMSD: already in the pose
    fit_threshold_nm: float = 0.20                    # geometry compatibility (S1 semantics)
    rigid_placement_tolerance_nm: float = 0.02        # max heavy-atom displacement after a rigid transfer


class PoseTransferDecision(BaseModel):
    decision: PoseDecision
    reasons: list[str] = Field(default_factory=list)
    heavy_atoms_mapped: int = 0
    direct_pose_rmsd_nm: Optional[float] = None
    correspondence_fit_rmsd_nm: Optional[float] = None
    translation_nm: Optional[float] = None
    rotation_angle_deg: Optional[float] = None
    rotation_determinant: Optional[float] = None
    max_heavy_displacement_nm: Optional[float] = None  # placed heavy atoms vs target pose
    rotation: Optional[list[list[float]]] = None
    reference_centroid_nm: Optional[list[float]] = None
    pose_centroid_nm: Optional[list[float]] = None
    policy: PoseTransferPolicy = Field(default_factory=PoseTransferPolicy)


# ═══════════════════════════════════════════════════════════════════════════════
# Results
# ═══════════════════════════════════════════════════════════════════════════════

class LigandOpResult(OperationResult):
    schema_version: str = SCHEMA_VERSION


class PlaceLigandResult(LigandOpResult):
    operation: str = "place_ligand"
    mapping_method: Optional[str] = None
    mapping_confidence: Optional[str] = None
    transfer: Optional[PoseTransferDecision] = None
    resname_before: Optional[str] = None
    resname_after: Optional[str] = None
    resnum: Optional[int] = None
    ligand_atoms_before: Optional[int] = None
    ligand_atoms_after: Optional[int] = None
    hydrogens_transferred: Optional[int] = None
    system_atoms_before: Optional[int] = None
    system_atoms_after: Optional[int] = None
    velocity_policy: str = "reject"


class BondedTermsReport(BaseModel):
    explicit: dict[str, int] = Field(default_factory=dict)          # section -> lines with explicit parameters
    generated_pairs: int = 0                                         # [ pairs ] without parameters (gen-pairs)
    implicit_type_lookup: dict[str, int] = Field(default_factory=dict)   # unsafe after namespacing
    gen_pairs: Optional[bool] = None
    safe: bool = True


class PrepareParameterizationResult(LigandOpResult):
    operation: str = "prepare_ligand_parameterization"
    moleculetype: Optional[str] = None
    namespace_prefix: Optional[str] = None
    ns_policy: Optional[str] = None
    atomtype_renames: dict[str, str] = Field(default_factory=dict)
    reused_definitions: list[str] = Field(default_factory=list)       # generated names already defined identically
    n_atoms: Optional[int] = None
    total_charge_before_e: Optional[float] = None
    total_charge_after_e: Optional[float] = None
    bonded_terms: Optional[BondedTermsReport] = None


class IntegrateTopologyResult(LigandOpResult):
    operation: str = "integrate_ligand_topology"
    mode: Optional[str] = None                        # integrate_into_existing_master | compose_master_from_resolved_components
    moleculetype: Optional[str] = None
    molecules_entry_index: Optional[int] = None       # 0-based position in [ molecules ]
    includes_added: list[str] = Field(default_factory=list)
    ligand_charge_e: Optional[float] = None
    system_net_charge_e: Optional[float] = None
    preflight: Optional[dict] = None


class ComposeMasterRequest(BaseModel):
    """Explicitly resolved inputs for composing a master topology.  Nothing is guessed:

    * ``forcefield_include`` — e.g. ``"oplsaa_membrane.ff/forcefield.itp"``
    * ``moleculetype_includes`` — ordered includes defining the non-ligand moleculetypes
    * ``molecules`` — ``[ molecules ]`` entries for the non-ligand components, in coordinate order
    * ``solvent_ion_includes`` — only if solvent/ions are part of the current state
    """
    forcefield_include: str
    moleculetype_includes: list[str]
    molecules: list[tuple[str, int]]
    solvent_ion_includes: list[str] = Field(default_factory=list)
    system_name: str = "SimForge system"
