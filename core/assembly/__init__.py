"""SimForge assembly reasoning layer (``simforge assemble``).

Two state models, deliberately kept apart
=========================================

``core.assembly.models.MolecularState``
    What **physically exists** in the artifacts discovered in a project
    directory: which coordinate set is the active frontier, which molecular
    components it contains, which moleculetype definitions cover them, whether
    solvent / ions / a valid box are present, and the evidence for each claim.
    It is reconstructed from file *contents* and never from a configuration.

``core.models.SystemState``
    What the existing workflow / compiler configuration **requests** (YAML
    intent: components, force fields, environment, objectives).  It is the
    contract of ``simforge compile`` / ``run`` and is not touched here.

The two are not merged.  A later, one-way bridge
``MolecularState -> planning/compiler abstractions`` is the intended
integration point; ``MolecularState`` must never be written back into
``SystemState`` semantics (an observed fact is not a requested intent).

Pipeline (S1 is read-only — nothing in this package writes molecular files)::

    discovery -> classification -> resolution -> MolecularState -> AssemblyPlan

Operations are declarative (``requires`` / ``establishes`` / ``invalidates``);
ordering and rendering reuse ``core.execution_models.SimulationPlan`` and
``workflows.workflow_graph.WorkflowGraph``.
"""
