"""Typed, validated GROMACS execution primitives (S2).

``core.gromacs`` *executes*; ``core.assembly`` only *reasons* (read-only) and
may name these primitives symbolically but never calls them.

    set_box   (box.py)      explicit box vectors / distance, rigid translation only
    solvate   (solvate.py)  placement template separate from the water moleculetype
    add_ions  (ions.py)     semantic solvent group, explicit seed, protocol electrostatics
                            preserved (PME by default), semantic grompp warning policy

Every mutating primitive follows one transaction:

    preconditions -> staging -> gmx -> blocking postconditions
                  -> atomic promotion of requested outputs -> provenance sidecar

On any blocking failure the requested outputs never appear; the staging
directory is kept and reported for diagnosis.
"""
