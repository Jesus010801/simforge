"""Component-agnostic topology operations (S6a2): build a complete master topology from
an optional coherent partial master plus resolved first-class component topologies."""
from core.topology_ops.assemble import AssembleMasterRequest, AssembleMasterResult, assemble_master_topology

__all__ = ["AssembleMasterRequest", "AssembleMasterResult", "assemble_master_topology"]
