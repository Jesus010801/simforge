"""Shared transactional-file primitive for SimForge mutation layers.

    models.py  OperationResult / OpStatus / Check / Violation / FileFingerprint / ToolInvocation
    files.py   Staging, target_violations, commit (outputs + provenance as one unit), reuse

Dependency direction:  core.gromacs -> core.transaction <- core.ligand_ops
"""
