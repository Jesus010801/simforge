"""Typed request/results of membrane-water classification and cleanup (S4).

Every scientific threshold is an explicit request field; the fully resolved
request is recorded in results and provenance.  Two independent axes are
reported for each water:

* geometric **category** — outside_core | external_core | protein_internal_core |
  protein_excluded_core | hard_clash (``phase_dependent`` when phases disagree);
* **stability** — stable_remove | stable_preserve | boundary_sensitive.
"""
from __future__ import annotations

from typing import Any, Literal, Optional

from pydantic import BaseModel, Field, model_validator

from core.transaction.models import OperationResult

SCHEMA_VERSION = "simforge-membrane-water/0.1"
ALGORITHM_VERSIONS = {"core_exterior": "2.0", "atlas": "2.0"}

CATEGORIES = ("outside_core", "external_core", "protein_internal_core", "protein_excluded_core", "hard_clash")
REMOVE_CATEGORIES = frozenset({"external_core", "protein_excluded_core", "hard_clash"})

#: Deterministic intrinsic sub-voxel phase offsets (voxel units) for the consensus;
#: the first K are used.  Independent of file/atom ordering by construction.
PHASE_OFFSETS: tuple[tuple[float, float, float], ...] = (
    (0.0, 0.0, 0.0), (0.5, 0.5, 0.5), (0.25, 0.75, 0.5), (0.75, 0.25, 0.0),
    (0.25, 0.25, 0.25), (0.75, 0.75, 0.75), (0.5, 0.0, 0.25), (0.0, 0.5, 0.75),
)


class MembraneWaterRequest(BaseModel):
    algorithm: Literal["core_exterior", "atlas"] = "core_exterior"
    algorithm_version: str = "2.0"

    # discretization / reference frame
    grid_spacing_nm: float = 0.15
    phase_consensus: int = 4
    lattice_anchor: Literal["intrinsic", "legacy_box_origin"] = "intrinsic"
    core_boundary: Literal["continuous", "voxel"] = "continuous"
    min_frame_resultant: float = 0.05            # circular-mean resultant below which the frame is undefined

    # excluded volume / clashes
    probe_radius_nm: float = 0.14
    hard_clash_scale: float = 0.70
    oxygen_radius_nm: float = 0.152
    radius_uncertainty_nm: float = 0.02

    # membrane core geometry
    core_inset_nm: float = 0.35
    interface_margin_nm: float = 0.25
    headgroup_reference_atoms: tuple[str, ...] = ("P", "P1", "O33", "N", "O11")
    leaflet_k: int = 6
    leaflet_min_weight: float = 0.15             # minimum IDW distance (nm)
    leaflet_support_distance_nm: float = 5.0
    leaflet_variance_limit: float = 0.25         # nm^2
    leaflet_thickness_range_nm: tuple[float, float] = (0.8, 7.0)
    leaflet_max_slope: float = 1.0

    # resources / policy
    max_voxels: int = 30_000_000
    boundary_policy: Literal["preserve", "remove"] = "preserve"
    max_unsupported_fraction: float = 0.25
    residue_taxonomy: Literal["canonical", "membrane_water_v2"] = "canonical"

    model_config = {"frozen": True}

    @model_validator(mode="after")
    def _consistent(self) -> "MembraneWaterRequest":
        if self.algorithm_version != ALGORITHM_VERSIONS[self.algorithm]:
            raise ValueError(f"algorithm {self.algorithm} has version {ALGORITHM_VERSIONS[self.algorithm]}")
        if not 1 <= self.phase_consensus <= len(PHASE_OFFSETS):
            raise ValueError(f"phase_consensus must be 1..{len(PHASE_OFFSETS)}")
        if self.grid_spacing_nm <= 0 or self.probe_radius_nm < 0 or not 0 < self.hard_clash_scale <= 1:
            raise ValueError("invalid geometry parameters")
        return self

    @classmethod
    def legacy(cls, **kw) -> "MembraneWaterRequest":
        """The historical box-origin, voxel-column classifier (compatibility evidence only)."""
        return cls(lattice_anchor="legacy_box_origin", core_boundary="voxel", phase_consensus=1,
                   residue_taxonomy="membrane_water_v2", **kw)


class Binding(BaseModel):
    path: str
    sha256: str


class MembraneGeometryReport(BaseModel):
    normal_axis: Optional[str] = None
    center_fraction: Optional[float] = None
    intrinsic_origin_fraction: Optional[list[float]] = None
    frame_resultants: Optional[dict[str, float]] = None
    mean_thickness_nm: Optional[float] = None
    supported_fraction: Optional[float] = None
    grid_shape: Optional[list[int]] = None
    n_headgroup_references: Optional[int] = None


class PhaseRun(BaseModel):
    offset: tuple[float, float, float]
    phase: tuple[float, float, float]
    category_counts: dict[str, int]
    internal_components: int
    internal_component_occupancy: dict[str, int] = Field(default_factory=dict)


class WaterId(BaseModel):
    """A water instance: 0-based index among the file's waters, its residue number
    (as written, may wrap) and its 1-based atom range."""
    index: int
    resnum: int
    atom_range: tuple[int, int]


class SensitiveWater(WaterId):
    categories_per_phase: list[str]


class MembraneWaterClassification(BaseModel):
    schema_version: str = SCHEMA_VERSION
    status: Literal["valid", "precondition_failed", "capability_unavailable"]
    algorithm: str
    algorithm_version: str
    request: dict[str, Any]
    coordinates: Optional[Binding] = None
    topology: Optional[Binding] = None
    geometry: MembraneGeometryReport = Field(default_factory=MembraneGeometryReport)
    n_input_water: int = 0
    category_counts: dict[str, int] = Field(default_factory=dict)        # final category incl. phase_dependent
    stability_counts: dict[str, int] = Field(default_factory=dict)
    action_counts: dict[str, int] = Field(default_factory=dict)
    stable_remove: list[int] = Field(default_factory=list)                # water indices
    stable_preserve: list[int] = Field(default_factory=list)
    boundary_sensitive: list[SensitiveWater] = Field(default_factory=list)
    remove: list[WaterId] = Field(default_factory=list)                   # final action after boundary_policy
    preserve_count: int = 0
    internal_waters: list[WaterId] = Field(default_factory=list)          # stable protein_internal_core
    phase_runs: list[PhaseRun] = Field(default_factory=list)
    violations: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    runtime_s: Optional[float] = None
    peak_rss_mb: Optional[float] = None                                   # process peak (ru_maxrss)

    @property
    def ok(self) -> bool:
        return self.status == "valid"

    @property
    def remove_indices(self) -> list[int]:
        return [w.index for w in self.remove]


class MembraneWaterCleanupResult(OperationResult):
    schema_version: str = SCHEMA_VERSION
    operation: str = "clean_membrane_water"
    algorithm: Optional[str] = None
    algorithm_version: Optional[str] = None
    classification_summary: dict[str, Any] = Field(default_factory=dict)
    water_moleculetype: Optional[str] = None
    n_input_water: Optional[int] = None
    n_removed: Optional[int] = None
    n_preserved: Optional[int] = None
    n_output_water: Optional[int] = None
    removed: list[WaterId] = Field(default_factory=list)
    preserved_internal: list[WaterId] = Field(default_factory=list)
    boundary_sensitive_preserved: int = 0
    topology_water_before: Optional[int] = None
    topology_water_after: Optional[int] = None
    velocities_present: Optional[bool] = None
    classification_runtime_s: Optional[float] = None
