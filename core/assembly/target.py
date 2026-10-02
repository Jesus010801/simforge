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
    #: preserve = keep the observed box (only physical validity is checked);
    #: padding  = solute must keep ``padding_nm`` of room on the non-periodic axes;
    #: fixed    = the box must equal ``vectors_nm`` (rectangular, nm)
    mode: Literal["preserve", "padding", "fixed"] = "preserve"
    padding_nm: Optional[float] = None
    vectors_nm: Optional[tuple[float, float, float]] = None
    #: interaction cutoff for the minimum-image check; None = defer that check to grompp
    cutoff_nm: Optional[float] = None
    tolerance_nm: float = 1e-3

    @model_validator(mode="after")
    def _consistent(self):
        if self.mode == "padding" and self.padding_nm is None:
            raise ValueError("box.mode=padding requires box.padding_nm")
        if self.mode == "fixed" and self.vectors_nm is None:
            raise ValueError("box.mode=fixed requires box.vectors_nm")
        return self


class SolventTarget(_Frozen):
    mode: Literal["explicit", "none"] = "explicit"
    water_model: Optional[str] = None           # None = infer from the topology, else a Decision


class IonTarget(_Frozen):
    neutralize: Optional[bool] = None
    concentration_M: Optional[float] = None     # 0.0 explicitly = neutral system without salt
    cation: Optional[str] = None
    anion: Optional[str] = None
    seed: Optional[int] = None
    neutral_tolerance_e: float = 0.5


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
    membrane_water: MembraneWaterTarget = Field(default_factory=MembraneWaterTarget)
    preflight: PreflightTarget = Field(default_factory=PreflightTarget)
    forcefield: Optional[str] = None            # expectation only (checked, never applied)

    def canonical(self) -> str:
        return json.dumps(self.model_dump(mode="json"), sort_keys=True, separators=(",", ":"))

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
        return {}
