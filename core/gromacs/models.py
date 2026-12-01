"""Typed requests and results of the GROMACS execution primitives."""
from __future__ import annotations

from enum import Enum
from typing import Any, Literal, Optional

from pydantic import BaseModel, Field, model_validator

from core.transaction.models import (  # re-exported: S2 API unchanged
    Check, FileFingerprint, OpStatus, ToolInvocation, Violation,
)
from core.transaction.models import OperationResult as _OperationResult

SCHEMA_VERSION = "simforge-gromacs-op/0.1"
GmxInvocation = ToolInvocation


# ═══════════════════════════════════════════════════════════════════════════════
# Requests (explicit scientific parameters; no hidden defaults)
# ═══════════════════════════════════════════════════════════════════════════════

class BoxRequest(BaseModel):
    """An explicit box request.  There is no default box.

    * ``mode="vectors"`` — set rectangular box lengths ``vectors_nm`` (x, y, z).
      Placement inside the new box is the explicit ``recenter`` policy, computed by
      SimForge and applied as ``-noc -translate t`` (GROMACS' implicit centring
      under ``-box`` is never relied on):

        none                 t = 0
        geometric            t = L_new/2 - centroid (all three axes; GROMACS' centre convention)
        preserve_box_center  t_a = (L_new_a - L_old_a)/2 on every axis whose length changes, 0 elsewhere

      ``center`` is the legacy spelling: ``True`` == ``geometric``, ``False`` == ``none``.
    * ``mode="distance"`` — box of ``box_type`` with at least ``distance_nm``
      between the solute and the box faces; GROMACS always centres in this mode
      (``-c`` explicit; recenter must be ``geometric``).

    Rotation is never part of this primitive (no ``-princ``).
    ``membrane_policy`` guards periodic bilayers: by default only the membrane
    normal axis may change and distance mode is rejected.
    """
    mode: Literal["vectors", "distance"]
    vectors_nm: Optional[tuple[float, float, float]] = None
    distance_nm: Optional[float] = None
    box_type: Literal["rectangular", "cubic", "dodecahedron", "octahedron"] = "rectangular"
    center: bool = False
    recenter: Optional[Literal["none", "geometric", "preserve_box_center"]] = None
    membrane_policy: Literal["normal_axis_only", "allow_lateral_change"] = "normal_axis_only"

    @property
    def placement(self) -> str:
        """The effective recenter policy (explicit ``recenter``, else derived from ``center``)."""
        return self.recenter or ("geometric" if self.center else "none")

    @model_validator(mode="after")
    def _consistent(self) -> "BoxRequest":
        if self.recenter is not None and self.center and self.recenter != "geometric":
            raise ValueError(f"center=True contradicts recenter={self.recenter!r}")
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
            if self.recenter not in (None, "geometric"):
                raise ValueError("mode='distance' places the solute at the box centre (recenter='geometric')")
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
    #: which water [ molecules ] block genion may replace.  "only": the topology must hold exactly
    #: one (unchanged behaviour).  "last": the bulk solvent is the LAST water block (the one
    #: solvation appended; genion -p updates the last line of that moleculetype); every earlier
    #: water block (structural / crystallographic water) is preserved atom for atom.
    solvent_block: Literal["only", "last"] = "only"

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


class OperationResult(_OperationResult):
    schema_version: str = SCHEMA_VERSION


class SetBoxResult(OperationResult):
    operation: str = "set_box"
    atom_count: Optional[int] = None
    box_before_nm: Optional[list[float]] = None
    box_after_nm: Optional[list[float]] = None
    translation_nm: Optional[list[float]] = None           # observed (output - input, mean)
    requested_translation_nm: Optional[list[float]] = None # computed from the recenter policy
    recenter: Optional[str] = None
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
    #: water blocks genion was not allowed to touch ([moleculetype, count, first atom, last atom])
    preserved_water_blocks: list[list] = Field(default_factory=list)
    net_charge_before_e: Optional[float] = None
    net_charge_after_e: Optional[float] = None
    box_volume_nm3: Optional[float] = None
    salt_pair_molarity_from_box_volume: Optional[float] = None
    salt_pair_molarity_from_water_ratio_estimate: Optional[float] = None
    mdp_source: Optional[str] = None                     # "simforge_default_ionization_protocol" | caller path
    coulombtype: Optional[str] = None
    grompp_warning_policy: Optional[GromppWarningPolicy] = None


# ═══════════════════════════════════════════════════════════════════════════════
# Protein topology (S6a)
# ═══════════════════════════════════════════════════════════════════════════════

class ProteinTopologyRequest(BaseModel):
    """A fully resolved, deterministic ``pdb2gmx`` request.  Every scientifically
    meaningful choice is explicit; "not_applicable" is only accepted when the structure
    proves the choice does not arise (verified by the primitive).

    * ``forcefield``           ``-ff`` name; ``forcefield_dir`` = the ``<name>.ff`` directory used
                               (a project directory is linked into the staging working directory,
                               which pdb2gmx searches first)
    * water                    ``-water none`` unless the structure holds structural waters
                               (``structural_water_model``, from the assembly target's solvent model)
    * ``hydrogens``            preserve (no ``-ignh``; input H must match the RTP) | rebuild (``-ignh``)
    * ``altloc``               None (none present) | "highest_occupancy" | a location letter
    * ``termini``              charged | neutral | explicit (``terminus_choices``: chain -> (start, end)
                               menu entry names)
    * ``histidines``           not_applicable | from_input_names | hbond_network | explicit
                               (``histidine_states``: residue key -> RTP name)
    * ``titratable``           not_applicable | standard (force-field default charged states) | explicit
                               (``titratable_states``: residue key -> RTP name of the protonation
                               menu; unlisted residues get the default)
    * ``disulfides``           not_applicable | none | geometric (GROMACS specbond rule) | explicit
                               (``disulfide_pairs``)
    * ``posre``                write the per-chain position restraints pdb2gmx generates
    * ``extra_includes``       includes appended to the protein master (e.g. the target's water /
                               ion definitions), paths as seen from the output directory
    """
    forcefield: str
    forcefield_dir: str
    hydrogens: Literal["preserve", "rebuild"]
    altloc: Optional[str] = None
    termini: Literal["charged", "neutral", "explicit"]
    terminus_choices: dict[str, tuple[str, str]] = Field(default_factory=dict)
    histidines: Literal["not_applicable", "from_input_names", "hbond_network", "explicit"]
    histidine_states: dict[str, str] = Field(default_factory=dict)
    titratable: Literal["not_applicable", "standard", "explicit"]
    titratable_states: dict[str, str] = Field(default_factory=dict)
    disulfides: Literal["not_applicable", "none", "geometric", "explicit"]
    disulfide_pairs: list[tuple[str, str]] = Field(default_factory=list)
    posre: bool
    extra_includes: list[str] = Field(default_factory=list)
    #: water model (``-water``) for structural water residues of the input (e.g. crystallographic
    #: waters kept beside the protein): pdb2gmx builds their hydrogens with this model.  Required
    #: exactly when the structure holds water; None otherwise (``-water none``).
    structural_water_model: Optional[str] = None
    #: Output/promotion role only — never a molecular-science choice: it must not change the
    #: generated protein chemistry or any pdb2gmx decision (same command, same stdin, same checks).
    #: True: the validated pdb2gmx master is promoted as the system master (no master exists yet).
    #: False: an existing system master describes the other components; the pdb2gmx master is
    #: validated in staging and kept as provenance (hash) only, while the per-chain ITPs,
    #: restraints and coordinates are promoted.  (A later cleanup may move this to an explicit
    #: output-role policy.)
    system_master: bool = True


class ProteinChainRecord(BaseModel):
    chain: str
    moleculetype: Optional[str] = None
    residues: int
    atoms_out: Optional[int] = None
    itp: Optional[str] = None
    posre: Optional[str] = None
    start_terminus: Optional[str] = None
    end_terminus: Optional[str] = None
    charge_e: Optional[float] = None


class ProteinTopologyResult(OperationResult):
    operation: str = "generate_protein_topology"
    forcefield: Optional[str] = None
    forcefield_dir: Optional[str] = None
    chains: list[ProteinChainRecord] = Field(default_factory=list)
    molecules: list[list] = Field(default_factory=list)              # [[name, count], ...]
    histidines: dict[str, str] = Field(default_factory=dict)         # residue key -> realised RTP state
    #: residue key -> realised non-default protonation state (from the generated side-chain atoms)
    titratable_renames: dict[str, str] = Field(default_factory=dict)
    disulfides: list[list[str]] = Field(default_factory=list)        # SG-SG bonded residue pairs (topology)
    disulfide_candidates: list[list] = Field(default_factory=list)   # geometric evidence
    altloc_policy: Optional[str] = None
    altloc_atoms_removed: int = 0
    hydrogens_in: Optional[int] = None
    hydrogens_out: Optional[int] = None
    heavy_atoms: Optional[int] = None
    remainder_atoms: int = 0
    #: structural waters processed by pdb2gmx: input residue key -> output residue number
    structural_waters: dict[str, int] = Field(default_factory=dict)
    #: termini source: "termini_database" (.tdb menu, answered via -ter) or "terminal_blocks"
    #: (.r2b N-/C-terminal building blocks; pdb2gmx asks and echoes nothing, verified from atoms)
    termini_source: Optional[str] = None
    net_charge_e: Optional[float] = None
    stdin: str = ""                                                  # the exact, precomputed dialogue
    echo: list[str] = Field(default_factory=list)                    # GROMACS decision lines, verbatim
    diagnostics: list[dict[str, Any]] = Field(default_factory=list)  # chain/residue level findings
    #: input residue key (chain:number+insertion code) -> output residue number, for every
    #: residue whose number is not carried over unchanged (chains with insertion codes)
    residue_numbering: dict[str, int] = Field(default_factory=dict)
    #: component mode: hash of the pdb2gmx master validated in staging and not promoted
    pdb2gmx_master_sha256: Optional[str] = None
    #: generic producer evidence binding each promoted component topology to the atom range it
    #: describes in the promoted coordinates: [{moleculetype, topology (file name), start, end}]
    component_blocks: list[dict[str, Any]] = Field(default_factory=list)
