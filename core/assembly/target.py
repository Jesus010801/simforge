"""``AssemblyTarget`` — the desired values of the ``simulation_ready`` predicates.

Predicate-oriented, not workflow-oriented: a target says *what* the finished
system must satisfy (box, solvent, ions, membrane-water policy, preflight
MDP, expected force field), never *which steps* produce it.  Unknown keys are
rejected, so a target file cannot smuggle in a workflow.

Defaults mean "preserve / infer only when scientifically unambiguous": no
default box size, salt concentration, ion species, genion seed or water model
is ever invented here.  A mutating operation that needs a missing parameter
must stop with a ``Decision`` (later slices); it never falls back to a
protocol value.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Literal, Optional

from pydantic import BaseModel, ConfigDict, Field, model_validator

TARGET_SCHEMA = "simforge-assembly-target/0.1"


class _Frozen(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


class BoxTarget(_Frozen):
    """Desired box geometry — what the box must be, never how to build it.

    mode:
      preserve          (default) never mutate; NORMALIZE_BOX is not planned for a valid box
      fixed             explicit ``vectors_nm`` (rectangular, nm)
      normal_axis_only  membrane: only the observed membrane-normal length changes, to
                        ``normal_length_nm`` or (solute extent + 2 x ``normal_padding_nm``)
      padding           the solute keeps ``padding_nm`` of room (generic; for a membrane any
                        lateral change needs ``allow_lateral_change``)
    recenter: placement when the box IS mutated (none | geometric | preserve_box_center);
      required then — never defaulted — and meaningless (rejected) under ``preserve``.
      A reproducibility policy: under 3D PBC all placements are physically equivalent.
    """
    mode: Literal["preserve", "padding", "fixed", "normal_axis_only"] = "preserve"
    padding_nm: Optional[float] = None
    vectors_nm: Optional[tuple[float, float, float]] = None
    normal_length_nm: Optional[float] = None
    normal_padding_nm: Optional[float] = None
    recenter: Optional[Literal["none", "geometric", "preserve_box_center"]] = None
    allow_lateral_change: bool = False
    #: interaction cutoff for the minimum-image check; None = defer that check to grompp
    cutoff_nm: Optional[float] = None
    tolerance_nm: float = 1e-3

    @model_validator(mode="after")
    def _consistent(self):
        given = {k for k in ("padding_nm", "vectors_nm", "normal_length_nm", "normal_padding_nm")
                 if getattr(self, k) is not None}
        need = {"preserve": set(), "fixed": {"vectors_nm"}, "padding": {"padding_nm"}}.get(self.mode)
        if self.mode == "normal_axis_only":
            if len(given & {"normal_length_nm", "normal_padding_nm"}) != 1 or given - {"normal_length_nm",
                                                                                     "normal_padding_nm"}:
                raise ValueError("box.mode=normal_axis_only requires exactly one of normal_length_nm / "
                                 "normal_padding_nm (and nothing else)")
        elif given != need:
            raise ValueError(f"box.mode={self.mode} requires exactly {sorted(need) or 'no geometry fields'}; "
                             f"got {sorted(given)}")
        if self.mode == "preserve" and (self.recenter is not None or self.allow_lateral_change):
            raise ValueError("box.mode=preserve never mutates the box: recenter / allow_lateral_change contradict it")
        if self.vectors_nm is not None and any(v <= 0 for v in self.vectors_nm):
            raise ValueError("box vectors must be positive")
        for k in ("padding_nm", "normal_length_nm", "normal_padding_nm"):
            v = getattr(self, k)
            if v is not None and v <= 0:
                raise ValueError(f"box.{k} must be positive")
        return self


class SolventTarget(_Frozen):
    mode: Literal["explicit", "none"] = "explicit"
    water_model: Optional[str] = None           # descriptive expectation only (checked, never applied)
    #: water moleculetype of the topology to solvate with; None = the topology's single
    #: water moleculetype (several -> Decision)
    water_moleculetype: Optional[str] = None
    #: placement template (GROMACS library name or path relative to the root); None = the
    #: single structurally compatible GROMACS library template (none / several -> Decision)
    water_coordinates: Optional[str] = None
    #: water-model include for a *composed* master topology (e.g. "<ff>.ff/tip3p.itp",
    #: relative to the root); None -> Decision when composition needs it
    water_include: Optional[str] = None


class IonTarget(_Frozen):
    neutralize: Optional[bool] = None
    concentration_M: Optional[float] = None     # 0.0 explicitly = neutral system without salt
    #: how concentration is measured; genion -conc counts salt pairs per box volume
    concentration_basis: Optional[Literal["box_volume"]] = None
    cation: Optional[str] = None
    anion: Optional[str] = None
    seed: Optional[int] = None
    #: ionization run input: a path relative to the root, or the explicit choice
    #: ``SIMFORGE_DEFAULT_IONIZATION`` (SimForge's PME genion protocol); None -> Decision
    mdp: Optional[str] = None
    #: ion-definition include for a *composed* master topology; None -> Decision when needed
    include: Optional[str] = None
    neutral_tolerance_e: float = 0.5            # S1 reasoning heuristic only (legacy dry-run)
    #: execution semantics: neutralization means an integral ion balance of exactly 0; the
    #: remaining fractional residue (rounded partial charges) must stay within this
    #: numerical-precision bound, is reported, and is never altered
    residual_charge_tolerance_e: float = 0.01

    @property
    def explicit(self) -> bool:
        """The target states ionic requirements beyond plain charge neutrality."""
        return any(v is not None for v in (self.concentration_M, self.cation, self.anion))


SIMFORGE_DEFAULT_IONIZATION = "SIMFORGE_DEFAULT_IONIZATION"


class LigandTarget(_Frozen):
    """Ligand preparation policy (S3 conventions).  ``moleculetype_name`` is required only
    when the parameterization carries a generic name (LigParGen UNK/LIG/MOL/...).

    Stating ``moleculetype_name`` explicitly requests that ligand: it must be identified in the
    coordinates (by residue name, or by an accepted/high-confidence parameterization of that or
    a generic name) whatever its size, otherwise the plan is blocked."""
    namespace_policy: Literal["component", "colliding"] = "component"
    moleculetype_name: Optional[str] = None
    velocity_policy: Literal["reject", "drop_all"] = "reject"
    allow_order_mapping: bool = False


class ProteinTopologyTarget(_Frozen):
    """Every scientific choice ``pdb2gmx`` would otherwise make silently (S6a).

    ``None`` means "not stated": the operation asks (a Decision) only when the structure makes
    the choice arise — no histidine policy without histidines, no disulfide policy without a
    plausible SG pair, no altloc policy without alternate locations.  Nothing has a default:
    not the force field (never the first installed one, the GROMACS default or a historical
    SimForge protocol), not the termini, not the protonation states.  The water model is never
    chosen here (``-water none``); it belongs to ``solvent``.

    Residue keys are ``"<chain>:<resnum><icode>"`` (``"_"`` for a blank chain id)."""
    forcefield: Optional[str] = None
    #: project-relative ``<name>.ff`` directory when the name alone is ambiguous
    forcefield_dir: Optional[str] = None
    hydrogens: Optional[Literal["preserve", "rebuild"]] = None
    #: ``highest_occupancy`` (deterministic; a tie is a Decision) or one altloc letter
    altloc: Optional[str] = None
    termini: Optional[Literal["charged", "neutral", "explicit"]] = None
    #: chain label -> (start terminus, end terminus) entry names of the force field (explicit)
    terminus_choices: dict[str, tuple[str, str]] = Field(default_factory=dict)
    histidines: Optional[Literal["from_input_names", "hbond_network", "explicit"]] = None
    histidine_states: dict[str, str] = Field(default_factory=dict)
    titratable: Optional[Literal["standard", "explicit"]] = None
    titratable_states: dict[str, str] = Field(default_factory=dict)
    disulfides: Optional[Literal["none", "geometric", "explicit"]] = None
    disulfide_pairs: tuple[tuple[str, str], ...] = ()
    #: write position-restraint ITPs (generic heavy-atom restraints from pdb2gmx)
    posre: Optional[bool] = None


class MembraneWaterTarget(_Frozen):
    #: required classifier request (e.g. a ``MembraneWaterRequest`` dump); None = any
    #: attested production classification of the exact frontier is accepted
    request: Optional[dict[str, Any]] = None


class PreflightTarget(_Frozen):
    mdp: Optional[str] = None                   # path relative to the project root
    expected_warnings: Optional[tuple[str, ...]] = None


class AssemblyTarget(_Frozen):
    schema_version: str = TARGET_SCHEMA
    box: BoxTarget = Field(default_factory=BoxTarget)
    solvent: SolventTarget = Field(default_factory=SolventTarget)
    ions: IonTarget = Field(default_factory=IonTarget)
    ligand: LigandTarget = Field(default_factory=LigandTarget)
    protein_topology: ProteinTopologyTarget = Field(default_factory=ProteinTopologyTarget)
    membrane_water: MembraneWaterTarget = Field(default_factory=MembraneWaterTarget)
    preflight: PreflightTarget = Field(default_factory=PreflightTarget)
    forcefield: Optional[str] = None            # expectation only (checked, never applied)

    def canonical(self) -> str:
        data = self.model_dump(mode="json")
        if self.protein_topology == ProteinTopologyTarget():
            del data["protein_topology"]                # S6a addition: hashes of earlier targets unchanged
        return json.dumps(data, sort_keys=True, separators=(",", ":"))

    def target_hash(self) -> str:
        return hashlib.sha256(self.canonical().encode()).hexdigest()

    @classmethod
    def from_file(cls, path: Path) -> "AssemblyTarget":
        import yaml
        data = yaml.safe_load(Path(path).read_text()) or {}
        if not isinstance(data, dict):
            raise ValueError(f"{path}: an assembly target must be a mapping")
        return cls.model_validate(data)

    def attestation_requirements(self, facet: str) -> dict[str, Any]:
        """Request values an attestation of ``facet`` must carry to satisfy this target."""
        if facet == "membrane_core_water" and self.membrane_water.request is not None:
            return dict(self.membrane_water.request)
        if facet == "preflight" and self.preflight.expected_warnings is not None:
            return {"expected_warnings": list(self.preflight.expected_warnings)}
        if facet == "box_valid" and self.box.mode != "preserve":
            return {"box_target": self.box.model_dump(mode="json")}
        if facet == "ions" and self.ions.explicit:
            return {"target_ions": self.ions.model_dump(mode="json", exclude={"seed", "mdp"})}
        return {}
