"""Pure, read-only inspection of a PDB protein structure against a force-field library.

Everything ``pdb2gmx`` would otherwise decide silently or interactively is made
visible here *before* GROMACS runs: alternate locations, MODEL records, chain
partition (chain id / TER), internal chain breaks, protein / non-protein layout,
residues unknown to the force field (RTP + .r2b), missing / unexpected heavy
atoms, generic vs state-encoding histidine and titratable residue names, and
disulfide candidates (the ``specbond.dat`` geometry GROMACS itself uses).

Nothing is written; nothing is guessed.  Units: nm.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

ANG = 0.1
#: C(i)-N(i+1) peptide bond; anything longer is a chain break
PEPTIDE_BOND_MAX_NM = 0.20
#: GROMACS specbond tolerance: |d - d_ref| <= 10 % of d_ref
SPECBOND_TOLERANCE = 0.10
#: closest protein/non-protein heavy-atom contact that could be a covalent bond
COVALENT_CONTACT_NM = 0.20
#: generic residue names whose protonation state the force field chooses by default
TITRATABLE_GENERIC = ("LYS", "ARG", "ASP", "GLU")
HISTIDINE_GENERIC = "HIS"


# ═══════════════════════════════════════════════════════════════════════════════
# PDB
# ═══════════════════════════════════════════════════════════════════════════════

@dataclass
class PdbAtom:
    line: str                 # the original record (verbatim)
    record: str               # ATOM | HETATM
    name: str
    altloc: str
    resname: str
    chain: str
    resnum: int
    icode: str
    xyz: np.ndarray           # nm
    occupancy: Optional[float]
    element: str

    @property
    def is_hydrogen(self) -> bool:
        return is_hydrogen_name(self.name, self.element)


@dataclass
class PdbResidue:
    chain: str
    resnum: int
    icode: str
    resname: str
    atoms: list[int]          # indices into PdbStructure.atoms
    ter_after: bool = False   # a TER record follows this residue

    @property
    def key(self) -> str:
        return f"{self.chain or '_'}:{self.resnum}{self.icode}"


@dataclass
class PdbStructure:
    path: Path
    atoms: list[PdbAtom] = field(default_factory=list)
    residues: list[PdbResidue] = field(default_factory=list)
    n_models: int = 1
    cryst1: Optional[str] = None
    conect: list[tuple[int, int]] = field(default_factory=list)     # atom-index pairs

    @property
    def altloc_atoms(self) -> list[int]:
        return [i for i, a in enumerate(self.atoms) if a.altloc]


def is_hydrogen_name(name: str, element: str = "") -> bool:
    if element:
        return element.upper() in ("H", "D")
    return name.lstrip("0123456789").upper().startswith("H")


def read_pdb(path: Path) -> PdbStructure:
    st = PdbStructure(path=Path(path))
    models = 0
    serial_idx: dict[int, int] = {}
    in_first = True
    conect: set[tuple[int, int]] = set()
    for line in Path(path).read_text(errors="replace").splitlines():
        rec = line[:6]
        if rec.strip() == "MODEL":
            models += 1
        elif rec.strip() == "ENDMDL":
            in_first = False
        elif rec == "CRYST1":
            st.cryst1 = line
        elif rec.strip() == "TER" and in_first and st.residues:
            st.residues[-1].ter_after = True
        elif rec in ("ATOM  ", "HETATM") and in_first:
            a = PdbAtom(line=line, record=rec.strip(), name=line[12:16].strip(), altloc=line[16:17].strip(),
                        resname=line[17:21].strip(), chain=line[21:22].strip(), resnum=int(line[22:26]),
                        icode=line[26:27].strip(),
                        xyz=np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]) * ANG,
                        occupancy=_float(line[54:60]),
                        element=line[76:78].strip().capitalize() if len(line) >= 78 else "")
            try:
                serial_idx[int(line[6:11])] = len(st.atoms)
            except ValueError:
                pass
            st.atoms.append(a)
            r = st.residues[-1] if st.residues else None
            if r is None or (r.chain, r.resnum, r.icode, r.resname) != (a.chain, a.resnum, a.icode, a.resname) \
                    or r.ter_after:
                st.residues.append(PdbResidue(a.chain, a.resnum, a.icode, a.resname, []))
            st.residues[-1].atoms.append(len(st.atoms) - 1)
        elif rec == "CONECT":
            ids = [int(line[i:i + 5]) for i in range(6, min(len(line), 31), 5) if line[i:i + 5].strip().isdigit()]
            for other in ids[1:]:
                if ids[0] in serial_idx and other in serial_idx:
                    p, q = serial_idx[ids[0]], serial_idx[other]
                    conect.add((min(p, q), max(p, q)))
    st.n_models = max(models, 1)
    st.conect = sorted(conect)
    return st


def _float(text: str) -> Optional[float]:
    try:
        return float(text)
    except ValueError:
        return None


# ═══════════════════════════════════════════════════════════════════════════════
# force-field library
# ═══════════════════════════════════════════════════════════════════════════════

_RTP_SUBSECTIONS = {"atoms", "bonds", "angles", "dihedrals", "impropers", "cmap", "exclusions", "bondedtypes"}


@dataclass
class ForceFieldLibrary:
    name: str
    directory: Path
    rtp: dict[str, list[str]] = field(default_factory=dict)        # residue -> atom names (rtp order)
    #: RTP entries defined by the force field's amino-acid database (``aminoacids*.rtp``)
    protein_blocks: set[str] = field(default_factory=set)
    r2b: dict[str, str] = field(default_factory=dict)              # input name -> building block
    #: .r2b terminal columns: input name -> (N-terminal block, C-terminal block); None for "-"
    r2b_termini: dict[str, tuple[Optional[str], Optional[str]]] = field(default_factory=dict)
    rtp_charge: dict[str, float] = field(default_factory=dict)     # building block -> total charge
    n_termini: list[str] = field(default_factory=list)             # .n.tdb entry names, file order
    c_termini: list[str] = field(default_factory=list)
    #: pdb2gmx input-name translation (``xlateat.dat``): residue (or "protein") -> {input: gromacs}
    xlateat: dict[str, dict[str, str]] = field(default_factory=dict)
    #: force-field output renaming (``*.arn``): building block -> {gromacs: force field}
    arn: dict[str, dict[str, str]] = field(default_factory=dict)

    def translate(self, resname: str, name: str) -> str:
        """The name pdb2gmx gives an input atom of a (non-terminal) residue: xlateat (residue
        entry, else the generic "protein" one) then the force field's .arn renaming."""
        bb = self.building_block(resname) or resname
        for key in (resname, bb, "protein"):
            if name in self.xlateat.get(key, {}):
                name = self.xlateat[key][name]
                break
        return self.arn.get(bb, {}).get(name, name)

    def building_block(self, resname: str) -> Optional[str]:
        """The RTP entry an input residue name resolves to (None: unknown to this force field)."""
        if resname in self.r2b:
            bb = self.r2b[resname]
            return bb if bb in self.rtp else None
        return resname if resname in self.rtp else None

    @property
    def terminal_blocks(self) -> bool:
        """Termini come from terminal residue building blocks (``.r2b`` N-/C-terminal columns,
        e.g. AMBER's NALA/CALA), not from a termini database: the ``.tdb`` files define no
        entry, so pdb2gmx asks no terminus question and prints no terminus echo."""
        return not self.n_termini and not self.c_termini and bool(self.r2b_termini)

    def terminal_block(self, resname: str, kind: str) -> Optional[str]:
        """The building block pdb2gmx uses for ``resname`` at a chain start/end (terminal-block
        force fields); None when the force field has none (the main block is used)."""
        key = resname if resname in self.r2b_termini else next(
            (k for k, v in self.r2b.items() if v == resname and k in self.r2b_termini), None)
        if key is None:
            return None
        bb = self.r2b_termini[key][0 if kind == "start" else 1]
        return bb if bb in self.rtp else None

    def terminal_charge_delta(self, resname: str, kind: str) -> Optional[float]:
        """Charge the terminal block adds to the residue's main block (+1: NH3+, -1: COO-)."""
        tb = self.terminal_block(resname, kind)
        main = self.building_block(resname)
        if tb is None or main is None or tb not in self.rtp_charge or main not in self.rtp_charge:
            return None
        return round(self.rtp_charge[tb] - self.rtp_charge[main], 3)

    def histidine_states(self) -> list[str]:
        return sorted(n for n in self.rtp if n.startswith("HI") and n != HISTIDINE_GENERIC)

    def residue_specific_prefixes(self) -> set[str]:
        return set(self.rtp) | set(self.r2b) | {"PGLU"}

    def terminus_menu(self, resname: str, kind: str) -> list[str]:
        """Replicates pdb2gmx's terminus menu for one residue (verified afterwards by the echo):
        residue-specific entries ("PRO-COO-") when the residue has any, else the generic ones,
        in file order, with "None" last."""
        entries = self.n_termini if kind == "start" else self.c_termini
        prefixes = self.residue_specific_prefixes()

        def owner(name: str) -> Optional[str]:
            head = name.split("-", 1)[0]
            return head if "-" in name and head in prefixes and name != head + "-" else None

        bb = self.building_block(resname) or resname
        specific = [e for e in entries if owner(e) in (resname, bb)]
        generic = [e for e in entries if owner(e) is None and e != "None"]
        return (specific or generic) + ["None"]


def resolve_forcefield_dir(name: str, project_dirs: list[Path], data_dir: Optional[Path]) -> list[Path]:
    """Every directory that would satisfy ``-ff name`` (project dirs first, then the library)."""
    want = name[:-3] if name.endswith(".ff") else name
    out = [d for d in project_dirs if d.name == f"{want}.ff" and (d / "forcefield.itp").is_file()]
    if data_dir is not None and (Path(data_dir) / f"{want}.ff" / "forcefield.itp").is_file():
        out.append(Path(data_dir) / f"{want}.ff")
    return out


def _read_renames(path: Path, into: dict[str, dict[str, str]]) -> None:
    for raw in path.read_text(errors="replace").splitlines():
        parts = raw.split(";", 1)[0].split()
        if len(parts) == 3:
            into.setdefault(parts[0], {})[parts[1]] = parts[2]


def load_forcefield(ff_dir: Path, data_dir: Optional[Path] = None) -> ForceFieldLibrary:
    """``data_dir``: the GROMACS library ``top`` directory (source of the global ``xlateat.dat``
    pdb2gmx applies to every input; a copy next to the force field takes precedence)."""
    ff_dir = Path(ff_dir)
    lib = ForceFieldLibrary(name=ff_dir.name[:-3] if ff_dir.name.endswith(".ff") else ff_dir.name, directory=ff_dir)
    for rtp in sorted(ff_dir.glob("*.rtp")):
        cur, sub = None, None
        for raw in rtp.read_text(errors="replace").splitlines():
            line = raw.split(";", 1)[0].strip()
            m = re.match(r"^\[\s*([^\]]+?)\s*\]", line)
            if m:
                tag = m.group(1)
                if tag.lower() in _RTP_SUBSECTIONS:
                    sub = tag.lower()
                else:
                    cur, sub = tag, None
                    lib.rtp.setdefault(cur, [])
                    if rtp.stem.startswith("aminoacids"):
                        lib.protein_blocks.add(cur)
                continue
            if cur and sub == "atoms" and line:
                tok = line.split()
                lib.rtp[cur].append(tok[0])
                try:
                    lib.rtp_charge[cur] = lib.rtp_charge.get(cur, 0.0) + float(tok[2])
                except (IndexError, ValueError):
                    pass
    for r2b in sorted(ff_dir.glob("*.r2b")):
        for raw in r2b.read_text(errors="replace").splitlines():
            parts = raw.split(";", 1)[0].split()
            if len(parts) >= 2:
                lib.r2b[parts[0]] = parts[1]
            if len(parts) >= 4:
                lib.r2b_termini[parts[0]] = tuple(None if x == "-" else x for x in parts[2:4])
    for attr, pattern in (("n_termini", "*.n.tdb"), ("c_termini", "*.c.tdb")):
        names: list[str] = []
        for tdb in sorted(ff_dir.glob(pattern)):
            for raw in tdb.read_text(errors="replace").splitlines():
                m = re.match(r"^\[\s*([^\]]+?)\s*\]", raw.split(";", 1)[0].strip())
                if m and m.group(1).lower() not in ("replace", "add", "delete", "impropers"):
                    names.append(m.group(1))
        setattr(lib, attr, names)
    for cand in ([ff_dir.parent / "xlateat.dat"] + ([Path(data_dir) / "xlateat.dat"] if data_dir else [])):
        if cand.is_file():
            _read_renames(cand, lib.xlateat)
            break
    for arn in sorted(ff_dir.glob("*.arn")):
        _read_renames(arn, lib.arn)
    return lib


# ═══════════════════════════════════════════════════════════════════════════════
# structural analysis
# ═══════════════════════════════════════════════════════════════════════════════

@dataclass
class Chain:
    label: str                       # chain id ("_" if blank) + ordinal when repeated
    residues: list[int]              # indices into PdbStructure.residues


@dataclass
class Layout:
    protein: list[int]               # residue indices (in file order)
    remainder: list[int]             # non-protein, non-water residues (copied unchanged)
    contiguous: bool                 # [protein][non-protein tail]
    problems: list[str] = field(default_factory=list)
    #: structural (e.g. crystallographic) water residues of the non-protein tail: they need
    #: hydrogens, so they go through pdb2gmx with the target water model
    waters: list[int] = field(default_factory=list)


def classify_layout(st: PdbStructure, ff: ForceFieldLibrary, keep: Optional[set[int]] = None) -> Layout:
    from analysis.campaign.structure.residue_classes import classify_resname
    prot, rest, waters = [], [], []
    for k, r in enumerate(st.residues):
        if keep is not None and not any(i in keep for i in r.atoms):
            continue
        # an amino-acid building block of this force field (HISD, ASPH, CYX, ...) or a residue
        # name SimForge knows as an amino acid (unknown ones are refused later, never guessed).
        # Force fields also keep ions and water in their amino-acid database (AMBER's
        # aminoacids.rtp defines CA, NA, CL, HOH, ...): a residue whose canonical class is ion or
        # water is never protein, whatever database defines its building block.
        cls = classify_resname(r.resname)
        is_protein = cls not in ("ion", "water") and (
            ff.building_block(r.resname) in ff.protein_blocks or cls == "amino_acid")
        if is_protein:
            prot.append(k)
        elif cls == "water":
            waters.append(k)
        else:
            rest.append(k)
    order = sorted(prot + rest + waters)
    pset = set(prot)
    first_rest = next((j for j, k in enumerate(order) if k not in pset), len(order))
    contiguous = all(k in pset for k in order[:first_rest]) and all(k not in pset for k in order[first_rest:])
    lay = Layout(prot, rest, contiguous, waters=waters)
    if not contiguous:
        lay.problems.append("protein and non-protein residues are interleaved")
    return lay


def chains(st: PdbStructure, protein: list[int]) -> list[Chain]:
    out: list[Chain] = []
    seen: dict[str, int] = {}
    prev = None
    for k in protein:
        r = st.residues[k]
        new = prev is None or r.chain != st.residues[prev].chain or st.residues[prev].ter_after
        if new:
            base = r.chain or "_"
            seen[base] = seen.get(base, 0) + 1
            out.append(Chain(base if seen[base] == 1 else f"{base}{seen[base]}", []))
        out[-1].residues.append(k)
        prev = k
    return out


def _atom(st: PdbStructure, r: PdbResidue, name: str, keep: Optional[set[int]]) -> Optional[PdbAtom]:
    for i in r.atoms:
        if st.atoms[i].name == name and (keep is None or i in keep):
            return st.atoms[i]
    return None


def chain_breaks(st: PdbStructure, ch: Chain, keep: Optional[set[int]] = None) -> list[str]:
    out = []
    for a, b in zip(ch.residues, ch.residues[1:]):
        ra, rb = st.residues[a], st.residues[b]
        c, n = _atom(st, ra, "C", keep), _atom(st, rb, "N", keep)
        if c is None or n is None:
            out.append(f"{ra.key}-{rb.key}: backbone C/N missing, continuity unprovable")
            continue
        d = float(np.linalg.norm(c.xyz - n.xyz))
        if d > PEPTIDE_BOND_MAX_NM:
            out.append(f"{ra.key}-{rb.key}: C-N {d:.3f} nm > {PEPTIDE_BOND_MAX_NM} nm (chain break)")
    return out


def resolve_altloc(st: PdbStructure, policy: Optional[str]) -> tuple[Optional[set[int]], list[str]]:
    """Atom indices kept under ``policy`` (None when altlocs exist but no policy is given).

    ``highest_occupancy``: per residue, the alternate location with the highest mean
    occupancy; a tie is unresolved (never broken arbitrarily).  A letter keeps that
    location wherever a residue has alternates (missing in a residue -> unresolved)."""
    problems: list[str] = []
    keep: set[int] = set(range(len(st.atoms)))
    groups = [r for r in st.residues if any(st.atoms[i].altloc for i in r.atoms)]
    if not groups:
        return keep, problems
    if policy is None:
        return None, [f"{len(st.altloc_atoms)} atoms in {len(groups)} residue(s) carry alternate locations"]
    for r in groups:
        alts: dict[str, list[float]] = {}
        for i in r.atoms:
            a = st.atoms[i]
            if a.altloc:
                alts.setdefault(a.altloc, []).append(a.occupancy if a.occupancy is not None else float("nan"))
        if policy == "highest_occupancy":
            means = {k: float(np.mean(v)) for k, v in alts.items()}
            if any(np.isnan(v) for v in means.values()):
                problems.append(f"{r.key}: occupancy missing for an alternate location")
                continue
            best = max(means.values())
            winners = sorted(k for k, v in means.items() if abs(v - best) < 1e-9)
            if len(winners) != 1:
                problems.append(f"{r.key}: alternate locations {winners} tie at occupancy {best:.2f}")
                continue
            chosen = winners[0]
        else:
            if policy not in alts:
                problems.append(f"{r.key}: alternate location {policy!r} absent (has {sorted(alts)})")
                continue
            chosen = policy
        for i in r.atoms:
            if st.atoms[i].altloc and st.atoms[i].altloc != chosen:
                keep.discard(i)
    return (None if problems else keep), problems


def heavy_atom_problems(st: PdbStructure, r: PdbResidue, bb: str, ff: ForceFieldLibrary, keep: set[int], *,
                        c_terminal: bool) -> tuple[list[str], list[str]]:
    """(missing, unexpected) heavy atom names of residue ``r`` against RTP entry ``bb``."""
    rtp_heavy = {n for n in ff.rtp.get(bb, []) if not is_hydrogen_name(n)}
    have = {ff.translate(r.resname, st.atoms[i].name) for i in r.atoms if i in keep and not st.atoms[i].is_hydrogen}
    allowed_extra = {"OXT", "OT1", "OT2", "O1", "O2"} if c_terminal else set()
    if c_terminal and have & {"OT1", "O1"}:
        have = have | {"O"}                      # terminal oxygen naming conventions
    return sorted(rtp_heavy - have), sorted(have - rtp_heavy - allowed_extra)


def disulfide_candidates(st: PdbStructure, protein: list[int], chain_of: dict[int, str],
                         keep: set[int]) -> list[tuple[str, str, float, bool]]:
    """(key_a, key_b, distance_nm, same_chain) for every CYS SG pair within the specbond window."""
    sg = []
    for k in protein:
        r = st.residues[k]
        if r.resname.startswith("CY"):
            a = _atom(st, r, "SG", keep)
            if a is not None:
                sg.append((k, a.xyz))
    out = []
    lo, hi = 0.2 * (1 - SPECBOND_TOLERANCE), 0.2 * (1 + SPECBOND_TOLERANCE)
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            d = float(np.linalg.norm(sg[i][1] - sg[j][1]))
            if lo <= d <= hi:
                ka, kb = sg[i][0], sg[j][0]
                out.append((st.residues[ka].key, st.residues[kb].key, round(d, 4), chain_of[ka] == chain_of[kb]))
    return out


def covalent_contacts(st: PdbStructure, protein: list[int], remainder: list[int], keep: set[int]) -> list[str]:
    out = []
    p_idx = [i for k in protein for i in st.residues[k].atoms if i in keep and not st.atoms[i].is_hydrogen]
    r_idx = [i for k in remainder for i in st.residues[k].atoms if i in keep and not st.atoms[i].is_hydrogen]
    pset, rset = set(p_idx), set(r_idx)
    for a, b in st.conect:
        if (a in pset and b in rset) or (a in rset and b in pset):
            out.append(f"CONECT bond between protein atom {st.atoms[a].name} and {st.atoms[b].resname} "
                       f"{st.atoms[b].name}")
    if p_idx and r_idx:
        P = np.array([st.atoms[i].xyz for i in p_idx])
        for i in r_idx:
            d = np.linalg.norm(P - st.atoms[i].xyz, axis=1)
            j = int(np.argmin(d))
            if d[j] < COVALENT_CONTACT_NM:
                a = st.atoms[p_idx[j]]
                out.append(f"{st.atoms[i].resname} {st.atoms[i].name} is {d[j]:.3f} nm from protein "
                           f"{a.resname}{a.resnum} {a.name} (possible covalent link)")
    return out
