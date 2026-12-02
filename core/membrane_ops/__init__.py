"""Membrane-water classification (read-only) and transactional cleanup (S4).

    classify_membrane_water   (classify.py)  production core_exterior/2.0:
        intrinsic lattice frame + continuous core boundary + K-phase unanimity
        -> stable_remove / stable_preserve / boundary_sensitive
    clean_membrane_water      (clean.py)     whole-water deletion + topology sync,
        staged and promoted with provenance (core.transaction)

Explicit alternative modes: ``MembraneWaterRequest.legacy()`` (historical
box-origin classifier, compatibility evidence) and ``algorithm="atlas"`` (deep
diagnostic, own policy).  No automatic fallback between them.

This is a *new* primitive.  The currently wired workflow path
(``validators.pore_hydration.clean_water_channel_aware`` -> full atlas with the
'conservative' policy) is a different implementation and policy and is left
unchanged; migrating the workflow is a separate, later slice.
"""
