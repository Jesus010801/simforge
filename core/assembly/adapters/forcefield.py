"""Force-field directory adapter (local ``*.ff/`` or the GROMACS data dir).

Unlike ``core.system_build._ff_atomtypes`` (global data prefix only), a
project-local force-field directory such as ``oplsaa_membrane.ff/`` is a
first-class source of atomtype definitions here — it is exactly where
LigParGen ``opls_8xx`` names collide in practice.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from core.assembly.adapters.topology import AtomType, MoleculeType, parse_topology

#: ff-internal parameter files that never define molecules
_NON_MOLECULE_ITPS = frozenset({"forcefield.itp", "ffbonded.itp", "ffnonbonded.itp",
                                "ffbonded_old.itp", "ffnonbonded_old.itp", "forcefield_old.itp",
                                "gbsa.itp", "pairtypes.itp", "nb_params.itp"})


@dataclass
class ForceFieldView:
    path: Path
    name: str
    atomtypes: dict[str, AtomType] = field(default_factory=dict)
    moleculetypes: list[MoleculeType] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def read_forcefield(ff_dir: Path, *, data_dir: Optional[Path] = None,
                    with_molecules: bool = True) -> ForceFieldView:
    ff_dir = Path(ff_dir).resolve()
    view = ForceFieldView(path=ff_dir, name=ff_dir.name[:-3] if ff_dir.name.endswith(".ff") else ff_dir.name)
    main = ff_dir / "forcefield.itp"
    if main.is_file():
        topo = parse_topology(main, project_root=ff_dir.parent, data_dir=data_dir)
        view.atomtypes = dict(topo.atomtypes)
        view.warnings.extend(topo.warnings)
    if with_molecules:
        for itp in sorted(ff_dir.glob("*.itp")):
            if itp.name in _NON_MOLECULE_ITPS:
                continue
            topo = parse_topology(itp, project_root=ff_dir.parent, data_dir=data_dir)
            view.moleculetypes.extend(topo.moleculetypes)
    return view


def atomtype_collisions(component_types: dict[str, AtomType],
                        reference_types: dict[str, AtomType]) -> tuple[list[dict], list[str]]:
    """Return ``(collisions, benign_duplicates)``.

    A collision is a component atomtype whose *name* is already defined by the
    reference (force field) with *different* parameters — silently merging it
    would change the physics of one of the two.  Identical redefinitions are
    benign duplicates.
    """
    collisions: list[dict] = []
    benign: list[str] = []
    for name in sorted(component_types):
        ref = reference_types.get(name)
        if ref is None:
            continue
        if ref.params == component_types[name].params:
            benign.append(name)
        else:
            collisions.append({"atomtype": name,
                               "component_params": list(component_types[name].params),
                               "reference_params": list(ref.params),
                               "reference_source": ref.source})
    return collisions, benign
