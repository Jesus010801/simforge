"""Declarative operation catalog (S1: no callbacks, nothing executes).

Each operation states which state predicates (facet names) it ``requires``,
which it ``establishes`` and which it ``invalidates``.  The planner derives
the sequence from these declarations only — the catalog order is irrelevant
(ties are broken by operation name).  ``primitive`` names the existing
SimForge function a later slice will bind; it is documentation only — nothing
in ``core.assembly`` imports or calls it (S1 stays read-only).

``applies_to`` says which facet statuses an operation may change:
construct ops act on ABSENT facets, repair ops also on INCONSISTENT ones, and
check-only validation ops only on UNKNOWN facets (``UNKNOWN`` is never
treated as ``ABSENT``).  A facet invalidated by an earlier planned operation
counts as ABSENT (its state is then known to have changed).
"""
from __future__ import annotations

from dataclasses import dataclass, field

from core.assembly.models import FacetStatus, OperationKind

A, I, U = FacetStatus.ABSENT, FacetStatus.INCONSISTENT, FacetStatus.UNKNOWN


@dataclass(frozen=True)
class OperationSpec:
    name: str
    title: str
    kind: OperationKind
    requires: tuple[str, ...]
    establishes: tuple[str, ...]
    invalidates: tuple[str, ...] = ()
    applies_to: frozenset = field(default_factory=lambda: frozenset({A}))
    primitive: str = ""
    automatable: bool = True


CATALOG: tuple[OperationSpec, ...] = (
    OperationSpec("GENERATE_PROTEIN_TOPOLOGY", "generate protein topology", OperationKind.CONSTRUCT,
                  (), ("protein_topology",), ("master_topology", "topology_validated", "preflight"),
                  primitive="core.gromacs.protein_topology.generate_protein_topology"),
    OperationSpec("GENERATE_MEMBRANE_TOPOLOGY", "generate membrane (lipid) topology", OperationKind.CONSTRUCT,
                  (), ("membrane_topology",), ("master_topology", "topology_validated", "preflight"),
                  primitive="core.lipid_itp_builder.build_lipid_itp_from_rtp"),
    OperationSpec("PARAMETERIZE_LIGAND", "parameterize ligand (external tool)", OperationKind.EXTERNAL,
                  (), ("ligand_parameterization",), (), primitive="ligand.export (LigParGen submission)",
                  automatable=False),
    OperationSpec("NORMALIZE_LIGAND_PARAMETERIZATION", "normalize ligand parameterization",
                  OperationKind.CONSTRUCT, ("ligand_parameterization",), ("ligand_topology_normalized",),
                  primitive="core.ligand_ops.parameterization.prepare_ligand_parameterization"),
    OperationSpec("TRANSFER_LIGAND_POSE", "transfer ligand pose onto parameterized geometry",
                  OperationKind.CONSTRUCT, ("ligand_parameterization",), ("ligand_parameterized_pose",),
                  primitive="core.ligand_ops.pose.place_ligand (transfer decision)"),
    OperationSpec("REPLACE_LIGAND_COORDINATES", "replace coordinate-only ligand with parameterized pose",
                  OperationKind.CONSTRUCT, ("ligand_parameterized_pose",), ("ligand_pose_geometry",),
                  ("topology_synchronized", "preflight"),
                  primitive="core.ligand_ops.pose.place_ligand"),
    OperationSpec("RESOLVE_ATOMTYPE_NAMESPACE", "resolve atomtype namespace", OperationKind.CONSTRUCT,
                  ("ligand_topology_normalized",), ("atomtype_namespace",), ("topology_validated",),
                  primitive="core.ligand_ops.parameterization.prepare_ligand_parameterization (namespace)"),
    OperationSpec("ASSEMBLE_TOPOLOGY", "integrate component topologies into the master topology",
                  OperationKind.CONSTRUCT,
                  ("protein_topology", "membrane_topology", "ligand_topology_normalized",
                   "atomtype_namespace", "ligand_pose_geometry"),
                  ("master_topology", "topology_synchronized"), ("topology_validated", "preflight"),
                  applies_to=frozenset({A, I}),
                  primitive="core.ligand_ops.topology.integrate_into_existing_master / compose_master_from_resolved_components"),
    OperationSpec("VALIDATE_TOPOLOGY", "validate topology", OperationKind.VALIDATE,
                  ("master_topology", "topology_synchronized"), ("topology_validated",),
                  applies_to=frozenset({A, U}), primitive="core.system_validate.validate_system_dir"),
    OperationSpec("NORMALIZE_BOX", "normalize geometry / simulation box", OperationKind.REPAIR,
                  ("ligand_pose_geometry",), ("box_valid",), ("preflight",),
                  applies_to=frozenset({A, I}), primitive="core.gromacs.box.set_box"),
    OperationSpec("VALIDATE_BOX", "validate simulation box", OperationKind.VALIDATE,
                  (), ("box_valid",), applies_to=frozenset({U}), primitive="box/coordinate checks"),
    OperationSpec("SOLVATE", "solvate", OperationKind.CONSTRUCT,
                  ("box_valid", "topology_validated"), ("solvent",),
                  ("membrane_core_water", "ions", "preflight"), primitive="core.gromacs.solvate.solvate"),
    OperationSpec("CLEAN_MEMBRANE_CORE_WATER", "clean invalid membrane-core water", OperationKind.REPAIR,
                  ("solvent",), ("membrane_core_water",), ("topology_synchronized", "ions", "preflight"),
                  applies_to=frozenset({A, I}),
                  primitive="core.membrane_ops.clean.clean_membrane_water"),
    OperationSpec("VALIDATE_MEMBRANE_CORE_WATER", "classify membrane-core water (check only)",
                  OperationKind.VALIDATE, ("solvent",), ("membrane_core_water",),
                  applies_to=frozenset({U}),
                  primitive="core.membrane_ops.classify.classify_membrane_water"),
    OperationSpec("SYNCHRONIZE_TOPOLOGY", "synchronize topology molecule counts", OperationKind.REPAIR,
                  ("master_topology",), ("topology_synchronized",), ("preflight",),
                  applies_to=frozenset({A, I}),
                  primitive="validators.topology_sync.sync_topology_molecule_count"),
    OperationSpec("ADD_IONS", "add ions", OperationKind.CONSTRUCT,
                  ("solvent", "topology_synchronized", "membrane_core_water"), ("ions",), ("preflight",),
                  primitive="core.gromacs.ions.add_ions"),
    OperationSpec("VALIDATE_ION_STATE", "validate ion state / net charge", OperationKind.VALIDATE,
                  ("topology_synchronized",), ("ions",), applies_to=frozenset({U}),
                  primitive="ion conformance to the assembly target (read-only)"),
    OperationSpec("GROMPP_PREFLIGHT", "final GROMACS preflight (grompp)", OperationKind.VALIDATE,
                  ("topology_validated", "topology_synchronized", "box_valid", "solvent",
                   "membrane_core_water", "ions"), ("preflight",), applies_to=frozenset({A, U}),
                  primitive="core.gromacs.preflight.grompp_preflight"),
)


def by_name(name: str) -> OperationSpec:
    for op in CATALOG:
        if op.name == name:
            return op
    raise KeyError(name)


# ── relationship scope (S5c) ─────────────────────────────────────────────────
# The ligand bindings act on exactly one pose <-> parameterization relationship at a time.
# The planner predicts that boundary from the same rule so a dry-run reports what execution
# will report; the bindings raise the identical message.

#: planned operation -> the binding operation that enforces the one-relationship scope
RELATIONSHIP_SCOPED: dict[str, str] = {
    "NORMALIZE_LIGAND_PARAMETERIZATION": "NORMALIZE_LIGAND_PARAMETERIZATION",
    "RESOLVE_ATOMTYPE_NAMESPACE": "NORMALIZE_LIGAND_PARAMETERIZATION",
    "TRANSFER_LIGAND_POSE": "REPLACE_LIGAND_COORDINATES",
    "REPLACE_LIGAND_COORDINATES": "REPLACE_LIGAND_COORDINATES",
}
#: operations that make a newly generated component topology the system master: a ligand that
#: no master covers (coverage only inferred from its own definition) is pending afterwards
MASTER_FROM_COMPONENT = ("GENERATE_PROTEIN_TOPOLOGY", "GENERATE_MEMBRANE_TOPOLOGY")
MULTI_LIGAND = ("relationship-scoped operations are not supported yet: S5c executes exactly one ligand/cofactor "
                "relationship at a time")


def multi_ligand_message(operation: str, pending: list[str]) -> str:
    """The stop message for ``operation`` when ``pending`` (``"<resname> <resnum>"``) need preparation."""
    return f"{operation}: {len(pending)} small molecules need preparation {pending}; {MULTI_LIGAND}"
