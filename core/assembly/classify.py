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

import numpy as np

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

#: water molecules per nm^3 of box at or above which the frontier's water is bulk solvent.  Liquid
#: water is ~33.4 nm^-3 and a solvated simulation box (protein or membrane) stays well above 10;
#: structural (crystallographic) waters kept beside a solute are orders of magnitude sparser
#: (3PTB with all 62 crystal waters in its crystal cell: ~0.3 nm^-3).
BULK_WATER_MIN_DENSITY_NM3 = 5.0
#: below that density, a complete water molecule (with hydrogens) whose oxygen is farther than this
#: from every solute N/O/S atom and every ion is read as (sparse) bulk solvent — legacy reading,
#: reported as ambiguous; identified structural waters never count (``partition_solvent``)
STRUCTURAL_WATER_CONTACT_NM = 0.35


@dataclass
class StructuralResidue:
    """A water or ion residue that belongs to the solute, not to the bulk solvent/electrolyte."""
    cls: str                        # "ion" | "water"
    resname: str
    resnum: int
    chain: str
    start: int                      # 0-based atom range
    end: int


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
    # ── structural vs bulk water / ions (``partition_solvent``) ──
    #: bulk solvent present (water number density over the box >= BULK_WATER_MIN_DENSITY_NM3)
    solvated: bool = False
    water_density_nm3: Optional[float] = None
    #: 0-based atom range of the bulk solvent block (None: no bulk solvent)
    bulk_solvent_range: Optional[tuple[int, int]] = None
    bulk_water_count: int = 0
    bulk_ion_counts: dict[str, int] = field(default_factory=dict)
    structural: list[StructuralResidue] = field(default_factory=list)
    #: ions of a solvated frontier listed before the bulk solvent whose role no evidence (assembly
    #: provenance, a solute moleculetype) establishes: counted as bulk electrolyte (atom order alone
    #: never makes an ion structural) and reported as ambiguous
    unresolved_ions: list[StructuralResidue] = field(default_factory=list)
    #: set when sparse water (below BULK_WATER_MIN_DENSITY_NM3) is read as bulk solvent only because
    #: some of it is unbound, with no evidence of its role: the reading decides whether SOLVATE runs
    solvent_role_ambiguity: str = ""
    partition_basis: str = ""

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
        """BULK solvent water molecules (structural waters are part of the solute)."""
        return self.bulk_water_count

    @property
    def ions(self) -> int:
        """BULK ions (structural ions are part of the solute; their charge still counts)."""
        return sum(self.bulk_ion_counts.values())

    @property
    def structural_waters(self) -> list[StructuralResidue]:
        return [r for r in self.structural if r.cls == "water"]

    @property
    def structural_ions(self) -> list[StructuralResidue]:
        return [r for r in self.structural if r.cls == "ion"]

    def structural_ion_counts(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for r in self.structural_ions:
            out[r.resname] = out.get(r.resname, 0) + 1
        return dict(sorted(out.items()))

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
            "solvent_partition": {
                "solvated": self.solvated, "water_density_nm3": self.water_density_nm3,
                "bulk_solvent_atom_range": None if self.bulk_solvent_range is None else
                [self.bulk_solvent_range[0] + 1, self.bulk_solvent_range[1]],
                "bulk_waters": self.bulk_water_count, "bulk_ions": self.bulk_ion_counts,
                "structural_waters": len(self.structural_waters),
                "structural_ions": self.structural_ion_counts(),
                "unresolved_ions": [[r.resname, r.resnum, r.start + 1] for r in self.unresolved_ions],
                "solvent_role_ambiguity": self.solvent_role_ambiguity,
                "basis": self.partition_basis},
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

    partition_solvent(comp, view)
    return comp


def partition_solvent(comp: Composition, view: StructureView, water_blocks=None, *,
                      solute_blocks=None, presolvation_ions: Optional[list[str]] = None,
                      provenance: str = "", structural_water_resnums: Optional[list[int]] = None,
                      water_provenance: str = "") -> Composition:
    """Split water and ion residues into bulk solvent/electrolyte and structural (solute) ones.

    * Identified structural waters are never bulk solvent: below bulk density, hydrogen-free water
      residues (experimental positions, e.g. crystallographic HOH; atomistic water models carry
      their hydrogens) and
      the waters pdb2gmx processed as structural (``structural_water_resnums``: verified
      GENERATE_PROTEIN_TOPOLOGY provenance, matched as the frontier's first water residues).
    * Bulk solvent exists when the water fills the box: number density over the box volume
      >= ``BULK_WATER_MIN_DENSITY_NM3``.  A cell far smaller than the coordinates (a placeholder
      CRYST1) is no simulation box: the coordinates' bounding box bounds the volume instead.
      Below that density the legacy reading stays — some complete, unidentified water farther than
      ``STRUCTURAL_WATER_CONTACT_NM`` from the solute means (sparse) bulk solvent — but it decides
      whether SOLVATE runs on no evidence, so it is reported (``solvent_role_ambiguity``).
      Otherwise every water and ion is structural (e.g. crystallographic waters and a bound Ca2+
      beside an unsolvated protein).
    * With it, the bulk solvent is the LAST water block: solvation appends solvent after the
      solute and genion replaces solvent there (ions written after it).  ``water_blocks`` are the
      frontier topology's water [ molecules ] blocks as (start, end) atom ranges — they separate a
      structural water entry (``SOL 2``) from the bulk one (``SOL 7590``) even when both are
      contiguous in the coordinates.  Without a topology the block is the last run of consecutive
      water residues sharing one residue name.  Water before the bulk block is structural.
    * Ions from the bulk block on are bulk.  An ion before it is structural only on evidence, never
      by atom order alone (externally prepared systems often list bulk ions before the water):
      it lies inside a non-ion, non-water moleculetype (``solute_blocks``), or verified assembly
      provenance shows it was already present before solvation (``presolvation_ions``: the ion
      residue names of the unsolvated SOLVATE input, in order, matched against the frontier's
      pre-bulk ions in order).  Otherwise it stays bulk electrolyte and is listed in
      ``unresolved_ions``.

    Structural residues stay distinct components: they count in the system charge but never as
    bulk solvent or bulk ions."""
    res = view.residues()
    waters = [r for r in res if classify_resname(r.resname) == "water"]
    ions = [r for r in res if classify_resname(r.resname) == "ion"]
    L = view.box_lengths()
    ext = view.coords.max(0) - view.coords.min(0) if view.n_atoms else None
    # a placeholder cell (CRYST1 1 A) is far smaller than the coordinates; a real box, even with
    # molecules unwrapped across it, is not
    box_ok = L is not None and (L > 0).all() and (ext is None or (L >= 0.25 * ext).all())
    vol = float(np.prod(L)) if box_ok else None
    if vol is None and waters and view.n_atoms:
        # no box (e.g. a PDB without CRYST1, or a placeholder cell): the bounding box bounds the volume
        vol = float(np.prod(np.maximum(ext, 0.3)))
    comp.water_density_nm3 = None if vol is None else round(len(waters) / vol, 4)
    dense = bool(waters) and vol is not None and len(waters) / vol >= BULK_WATER_MIN_DENSITY_NM3
    # identified structural waters: hydrogen-free (experimental) + pdb2gmx-processed (provenance).
    # Hydrogen-free only below bulk density: a dense box of one-bead water (coarse grained) is solvent
    identified = set() if dense else {w.start for w in waters
                                      if all(_is_heavy(a) for a in view.atomname[w.start:w.end])}
    water_note = f"{len(identified)} hydrogen-free (experimental) water(s)" if identified else ""
    if structural_water_resnums:
        k = len(structural_water_resnums)
        first = waters[:k]
        if len(first) == k and sorted(w.resnum for w in first) == sorted(structural_water_resnums):
            identified |= {w.start for w in first}
            water_note = "; ".join(x for x in (water_note, f"{k} structural water(s) from {water_provenance}") if x)
        else:
            water_note = "; ".join(x for x in (water_note, f"{water_provenance}: residues "
                                   f"{sorted(structural_water_resnums)[:8]} are not the frontier's first waters "
                                   "(provenance not applied)") if x)
    rest = [w for w in waters if w.start not in identified]
    unbound = 0 if (dense or not rest) else _unbound_waters(view, res, rest)
    comp.solvated = dense or unbound > 0
    comp.solvent_role_ambiguity = "" if dense or not unbound else (
        f"solvent role ambiguous: {len(rest)} water molecule(s) at {comp.water_density_nm3} nm^-3 (a solvated box "
        f"holds >= {BULK_WATER_MIN_DENSITY_NM3}) read as bulk solvent because {unbound}+ lie farther than "
        f"{STRUCTURAL_WATER_CONTACT_NM} nm from the solute; no evidence (density, hydrogen-free experimental "
        "water, assembly provenance) tells bulk solvent from retained structural water — as structural water "
        "SOLVATE would run")
    comp.structural, comp.bulk_ion_counts, comp.bulk_water_count, comp.bulk_solvent_range = [], {}, 0, None
    comp.unresolved_ions = []
    if comp.solvated:
        if water_blocks:
            s0, e0 = max(water_blocks, key=lambda b: b[0])
            comp.partition_basis = (f"bulk solvent = last water [ molecules ] block (atoms {s0 + 1}-{e0}); water "
                                    f"density {comp.water_density_nm3} nm^-3")
        else:
            last = waters[-1]
            k = res.index(last)
            j = k
            while j > 0 and classify_resname(res[j - 1].resname) == "water" and res[j - 1].resname == last.resname:
                j -= 1
            s0, e0 = res[j].start, last.end
            comp.partition_basis = (f"bulk solvent = last run of {last.resname} residues (atoms {s0 + 1}-{e0}); "
                                    f"water density {comp.water_density_nm3} nm^-3")
        comp.bulk_solvent_range = (s0, e0)
    else:
        s0 = e0 = None
        comp.partition_basis = ("no bulk solvent (" + ("no water" if not waters else
                                f"water density {comp.water_density_nm3} nm^-3 < {BULK_WATER_MIN_DENSITY_NM3}"
                                + (" and every unidentified water oxygen within "
                                   f"{STRUCTURAL_WATER_CONTACT_NM} nm of a solute N/O/S atom or an ion" if rest else
                                   "")) + "): every water and ion belongs to the solute")
    if water_note:
        comp.partition_basis += f"; identified structural waters: {water_note}"
    if comp.solvent_role_ambiguity:
        comp.partition_basis += f"; {comp.solvent_role_ambiguity}"
    for r in waters:
        if s0 is not None and s0 <= r.start < e0 and r.start not in identified:
            comp.bulk_water_count += 1
        else:
            comp.structural.append(StructuralResidue("water", r.resname, r.resnum, r.chain, r.start, r.end))
    pre = [r for r in ions if s0 is not None and r.start < s0]
    in_solute = {r.start for r in pre if any(a <= r.start < b for a, b in (solute_blocks or []))}
    by_provenance: set[int] = set()        # structural: present before solvation
    after_solvation: set[int] = set()      # bulk: provenance shows they came with/after solvation
    if pre and presolvation_ions is not None:
        names, n = [r.resname for r in pre], len(presolvation_ions)
        if names[:n] == list(presolvation_ions):
            by_provenance = {r.start for r in pre[:n]}
            after_solvation = {r.start for r in pre[n:]}
        else:
            provenance += (f"; the frontier's pre-solvent ions {names[:8]} do not continue the "
                           f"pre-solvation ions {list(presolvation_ions)[:8]}: provenance not applied")
    for r in ions:
        sr = StructuralResidue("ion", r.resname, r.resnum, r.chain, r.start, r.end)
        if s0 is None or r.start in in_solute or r.start in by_provenance:
            comp.structural.append(sr)
            continue
        comp.bulk_ion_counts[r.resname] = comp.bulk_ion_counts.get(r.resname, 0) + 1
        if r.start < s0 and r.start not in after_solvation:
            comp.unresolved_ions.append(sr)
    if s0 is not None and (in_solute or by_provenance or comp.unresolved_ions):
        comp.partition_basis += "; ions before the bulk solvent: " + "; ".join(x for x in (
            f"{len(in_solute)} inside solute moleculetypes (structural)" if in_solute else "",
            f"{len(by_provenance)} present before solvation (structural; {provenance})" if by_provenance else "",
            (f"{len(comp.unresolved_ions)} with no role evidence (no assembly provenance or solute moleculetype"
             + (f"; {provenance}" if provenance and not by_provenance else "")
             + "): counted as bulk electrolyte, role ambiguous") if comp.unresolved_ions else "") if x)
    comp.structural.sort(key=lambda r: r.start)
    comp.level = assembly_level(comp)
    return comp


def _unbound_waters(view: StructureView, res, waters) -> int:
    """Water oxygens farther than STRUCTURAL_WATER_CONTACT_NM from every solute N/O/S atom and every
    ion (0 when the water is all bound, e.g. crystallographic waters coordinating a Ca2+)."""
    anchors = []
    for r in res:
        cls = classify_resname(r.resname)
        if cls == "water":
            continue
        for i in range(r.start, r.end):
            nm = view.atomname[i].lstrip("0123456789").upper()
            if cls == "ion" or (_is_heavy(view.atomname[i]) and nm[:1] in ("N", "O", "S")):
                anchors.append(i)
    if not anchors:
        return len(waters)
    A = view.coords[anchors]
    O = np.array([view.coords[next((i for i in range(w.start, w.end) if _is_heavy(view.atomname[i])), w.start)]
                  for w in waters])
    unbound = 0
    for k in range(0, len(O), 256):
        d = np.linalg.norm(O[k:k + 256, None, :] - A[None, :, :], axis=-1).min(1)
        unbound += int((d > STRUCTURAL_WATER_CONTACT_NM).sum())
        if unbound:
            break                                    # one unbound water already proves the reading
    return unbound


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
