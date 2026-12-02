"""Transactional ligand mutations (S3) — the ligand path only.

    compute_pose_transfer            (pose.py)            pure decision, rigid transfer only
    place_ligand                     (pose.py)            transfer if required + in-place replacement
    prepare_ligand_parameterization  (parameterization.py) normalize + component atomtype namespace
    integrate_into_existing_master   (topology.py)        coordinate-ordered integration
    compose_master_from_resolved_components (topology.py) only from explicitly resolved inputs

S1 (``core.assembly``) decides identity and mapping; these primitives execute an
approved, input-bound ``LigandMapping`` and never recompute identity.  All use
the shared ``core.transaction`` (staging -> blocking validation -> outputs +
provenance promoted as one unit); NOT_REQUIRED performs no writes.
No solvation, ions, box changes or membrane-water cleanup here.
"""
