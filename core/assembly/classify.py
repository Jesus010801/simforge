"""Per-artifact classification from content.

No second taxonomy: residue classes come from
``analysis.campaign.structure.residue_classes.classify_resname`` and
ligand-candidate rules from ``analysis.campaign.structure.entities``
(``scan_residue_records`` / ``LIGAND_MIN_HEAVY_ATOMS``), exactly as the
study-campaign component detector uses them.  This module only maps those
classes onto assembly-level component kinds and records the evidence.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

from analysis.campaign.models import ComponentType
from analysis.campaign.structure.entities import LIGAND_MIN_HEAVY_ATOMS, scan_residue_records
from analysis.campaign.structure.residue_classes import classify_resname
from core.assembly.adapters.structure import StructureView
from core.assembly.adapters.topology import MoleculeType, ParsedTopology
from core.assembly.models import Classification, Evidence, Strength
from utils.atom_names import is_heavy_atom_name as _is_heavy

#: residue class -> assembly component kind.  The polymer class "amino_acid" is
#: role-agnostic "protein" here (receptor/peptide are study roles, not assembly).
KIND_OF_CLASS = {
    "amino_acid": "protein",
    "nucleotide": ComponentType.NUCLEIC_ACID,
    "lipid": ComponentType.MEMBRANE,
    "water": "water",
    "ion": "ions",
    "cofactor": ComponentType.COFACTOR,
    "other": "other",
}
SOLUTE_KINDS = ("protein", ComponentType.NUCLEIC_ACID, ComponentType.MEMBRANE,
                ComponentType.LIGAND, ComponentType.COFACTOR)

LEVEL_LABELS = {0: "single-component fragment", 1: "multi-component solute (no solvent)",
                2: "solvated", 3: "solvated + ions"}


@dataclass
class SmallMolecule:
    resname: str
    resnum: int
    chain: str
    start: int                      # 0-based atom range in the structure
    end: int
    heavy_atoms: int
    hydrogens: int
    kind: str                       # ligand | cofactor | other

    @property
    def n_atoms(self) -> int:
        return self.end - self.start


@dataclass
class Composition:
    n_atoms: int
    residues_by_class: dict[str, int] = field(default_factory=dict)
    atoms_by_class: dict[str, int] = field(default_factory=dict)
    resnames_by_class: dict[str, list[str]] = field(default_factory=dict)
    ion_counts: dict[str, int] = field(default_factory=dict)
    small_molecules: list[SmallMolecule] = field(default_factory=list)
    chain_ids: list[str] = field(default_factory=list)
    has_hydrogens: bool = False
    level: int = 0

    def kinds(self) -> list[str]:
        out = []
        for cls, n in sorted(self.residues_by_class.items()):
            if n and cls != "other":
                out.append(KIND_OF_CLASS[cls])
        for sm in self.small_molecules:
            if sm.kind not in out:
                out.append(sm.kind)
        return sorted(set(out))

    @property
    def water_molecules(self) -> int:
        return self.residues_by_class.get("water", 0)

    @property
    def ions(self) -> int:
        return sum(self.ion_counts.values())

    def to_dict(self) -> dict:
        return {
            "n_atoms": self.n_atoms, "level": self.level, "level_label": LEVEL_LABELS[self.level],
            "residues_by_class": self.residues_by_class, "atoms_by_class": self.atoms_by_class,
            "resnames_by_class": self.resnames_by_class, "ion_counts": self.ion_counts,
            "small_molecules": [{"resname": s.resname, "resnum": s.resnum, "kind": s.kind,
                                 "atoms": s.n_atoms, "heavy_atoms": s.heavy_atoms,
                                 "hydrogens": s.hydrogens, "atom_range": [s.start + 1, s.end]}
                                for s in self.small_molecules],
            "chain_ids": self.chain_ids, "has_hydrogens": self.has_hydrogens,
        }


def assembly_level(comp: Composition) -> int:
    if comp.water_molecules:
        return 3 if comp.ions else 2
    return 1 if len([k for k in comp.kinds() if k in SOLUTE_KINDS]) >= 2 else 0


def compose(view: StructureView, requested_ligand: Optional[str] = None) -> Composition:
    """``requested_ligand``: component identity the target asks for explicitly.  A non-polymer
    residue carrying that name is a ligand whatever its size: the heavy-atom threshold only
    screens residues nobody identified."""
    comp = Composition(n_atoms=view.n_atoms)
    records = []
    names: dict[str, set] = {}
    for r in view.residues():
        cls = classify_resname(r.resname)
        # heavy-atom counts only matter for non-polymer screening (entities rules)
        heavy = (sum(1 for a in view.atomname[r.start:r.end] if _is_heavy(a))
                 if cls in ("other", "cofactor") else (r.end - r.start))
        records.append(((r.chain or "_", r.resnum, r.resname), cls, list(range(r.start + 1, r.end + 1)), heavy))
        comp.residues_by_class[cls] = comp.residues_by_class.get(cls, 0) + 1
        comp.atoms_by_class[cls] = comp.atoms_by_class.get(cls, 0) + (r.end - r.start)
        names.setdefault(cls, set()).add(r.resname)
        if cls == "ion":
            comp.ion_counts[r.resname] = comp.ion_counts.get(r.resname, 0) + 1
        if heavy < (r.end - r.start) or (cls == "amino_acid" and not comp.has_hydrogens and any(
                not _is_heavy(a) for a in view.atomname[r.start:r.end])):
            comp.has_hydrogens = True
    comp.resnames_by_class = {k: sorted(v) for k, v in sorted(names.items())}
    comp.chain_ids = sorted({c for c in view.chain if c})

    scan = scan_residue_records(records)
    residue_by_first = {r.start + 1: r for r in view.residues()}
    for cand in scan.candidates:
        r = residue_by_first[cand.atom_ids[0]]
        requested = bool(requested_ligand) and r.resname == requested_ligand[:5]
        kind = ComponentType.LIGAND if requested or cand.heavy_atoms >= LIGAND_MIN_HEAVY_ATOMS else "other"
        comp.small_molecules.append(SmallMolecule(
            resname=r.resname, resnum=r.resnum, chain=r.chain, start=r.start, end=r.end,
            heavy_atoms=cand.heavy_atoms, hydrogens=(r.end - r.start) - cand.heavy_atoms, kind=kind))
    for r in view.residues():
        if classify_resname(r.resname) == "cofactor":
            heavy = sum(1 for a in view.atomname[r.start:r.end] if _is_heavy(a))
            comp.small_molecules.append(SmallMolecule(
                resname=r.resname, resnum=r.resnum, chain=r.chain, start=r.start, end=r.end,
                heavy_atoms=heavy, hydrogens=(r.end - r.start) - heavy, kind=ComponentType.COFACTOR))
    comp.small_molecules.sort(key=lambda s: s.start)

    comp.level = assembly_level(comp)
    return comp


def classify_structure(view: StructureView, comp: Composition) -> Classification:
    ev: list[Evidence] = []
    kinds = comp.kinds()
    tax = "canonical residue-class taxonomy (analysis.campaign.structure.residue_classes)"
    if comp.residues_by_class.get("amino_acid"):
        n = comp.residues_by_class["amino_acid"]
        ev.append(Evidence(kind="polymer_residues", detail=f"{n} amino-acid residues by {tax}",
                           strength=Strength.STRONG if n >= 20 else Strength.MODERATE, value=n))
    for cls in ("lipid", "water", "ion", "nucleotide", "cofactor"):
        n = comp.residues_by_class.get(cls)
        if n:
            ev.append(Evidence(kind=f"{cls}_residues", detail=f"{n} {cls} residue(s) "
                               f"{comp.resnames_by_class.get(cls)}", strength=Strength.MODERATE, value=n))
    for sm in comp.small_molecules:
        ev.append(Evidence(kind="non_polymer_entity",
                           detail=f"{sm.resname} {sm.resnum}: {sm.n_atoms} atoms ({sm.heavy_atoms} heavy, "
                                  f"{sm.hydrogens} H) — {sm.kind}",
                           strength=Strength.MODERATE))
    if comp.level >= 2:
        label = "ionized_system" if comp.level == 3 else "solvated_system"
    elif comp.level == 1:
        label = "assembled_solute_system"
    elif kinds == [ComponentType.LIGAND] or kinds == [ComponentType.COFACTOR]:
        label = "small_molecule_coordinates"
    elif kinds == ["protein"]:
        label = "protein_coordinates"
    elif kinds == [ComponentType.MEMBRANE]:
        label = "membrane_coordinates"
    else:
        label = "coordinates"
    if view.has_velocities:
        ev.append(Evidence(kind="velocities", detail="coordinate file carries velocities "
                           "(typical of an MD engine output)", strength=Strength.MODERATE))
    return Classification.from_evidence(label, ev)


def moleculetype_kind(mt: MoleculeType) -> str:
    classes = {classify_resname(r) for r in mt.residue_names()}
    if not classes:
        return "empty"
    if classes == {"amino_acid"}:
        return "protein"
    if classes == {"nucleotide"}:
        return ComponentType.NUCLEIC_ACID
    if classes == {"lipid"}:
        return ComponentType.MEMBRANE
    if classes == {"water"}:
        return "water"
    if classes == {"ion"}:
        return "ions"
    if classes <= {"other", "cofactor"} and len(mt.residue_names()) == 1:
        return "small_molecule"
    if "amino_acid" in classes:
        return "protein"          # e.g. protein + caps / modified residues
    return "mixed"


def classify_topology_file(topo: ParsedTopology) -> Classification:
    ev: list[Evidence] = []
    if topo.molecules:
        ev.append(Evidence(kind="molecules_section", detail=f"[ molecules ] with {len(topo.molecules)} "
                           "entries — a master topology", strength=Strength.DECISIVE))
        label = "master_topology"
    elif topo.moleculetypes:
        kinds = sorted({moleculetype_kind(m) for m in topo.moleculetypes})
        ev.append(Evidence(kind="moleculetypes", detail=f"defines moleculetype(s) "
                           f"{[m.name for m in topo.moleculetypes][:6]} of kind {kinds}",
                           strength=Strength.DECISIVE))
        label = "small_molecule_parameterization" if kinds == ["small_molecule"] else "molecule_definitions"
    elif topo.atomtypes:
        ev.append(Evidence(kind="atomtypes_only", detail=f"{len(topo.atomtypes)} [ atomtypes ] only",
                           strength=Strength.DECISIVE))
        label = "atomtypes_include"
    elif "position_restraints" in topo.sections:
        ev.append(Evidence(kind="position_restraints", detail="[ position_restraints ] only",
                           strength=Strength.DECISIVE))
        label = "position_restraints"
    else:
        label = "topology_fragment"
        ev.append(Evidence(kind="sections", detail=f"sections {sorted(topo.sections)}", strength=Strength.WEAK))
    if any("ligpargen" in c.lower() for c in topo.title_comments):
        ev.append(Evidence(kind="generator_comment", detail="header comment: generated by LigParGen",
                           strength=Strength.WEAK))
    if topo.missing_includes:
        ev.append(Evidence(kind="missing_includes", detail=f"unresolved #include {topo.missing_includes}",
                           strength=Strength.MODERATE, contradiction=True))
    return Classification.from_evidence(label, ev)


def generic_name(name: str) -> bool:
    from ligand.normalization import GENERIC_LIGPARGEN_NAMES
    return name.upper() in GENERIC_LIGPARGEN_NAMES
