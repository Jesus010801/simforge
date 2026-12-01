"""GROMACS topology adapter (.top / .itp, any extension) -> ``ParsedTopology``.

Unlike ``utils.itp_parser.parse_itp`` (single moleculetype, no preprocessor),
this adapter is moleculetype-aware and follows the GROMACS preprocessor:

* ``#include`` is resolved like ``grompp`` does: directory of the including
  file, then the project root, then the GROMACS data directory.  Unresolved
  includes are recorded, never guessed.
* ``#define`` / ``#undef`` / ``#ifdef`` / ``#ifndef`` / ``#else`` / ``#endif``
  are honoured (no ``-D`` flags are assumed, so ``POSRES`` / ``FLEXIBLE`` blocks
  are inactive exactly as in a default ``grompp`` run).
* Several ``[ moleculetype ]`` blocks per file are kept apart.

Only the sections the reasoning layer needs are interpreted (atomtypes,
moleculetype, atoms, bonds, constraints, settles, molecules, system,
defaults); bonded parameters are skipped.  Nothing is written.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

_SECTION_RE = re.compile(r"^\[\s*([^\]]+?)\s*\]")
_INCLUDE_RE = re.compile(r'^#include\s+["<](.+?)[">]')
_PTYPES = frozenset({"A", "S", "V", "D"})
#: ``[ atoms ]`` residue number, optionally followed by a PDB insertion code (``184A``): pdb2gmx
#: writes the code there when it keeps the input numbering, and grompp accepts it
_RESNR_RE = re.compile(r"^(-?\d+)([A-Za-z]?)$")


@dataclass
class TopAtom:
    atype: str
    resnr: int
    resname: str
    name: str
    charge: float
    mass: Optional[float]
    #: PDB insertion code carried by the residue number ("" when none); residue identity is
    #: (resnr, icode), so 184 and 184A are two residues
    icode: str = ""


@dataclass
class MoleculeType:
    name: str
    nrexcl: int
    source: str                                     # file that defined it
    atoms: list[TopAtom] = field(default_factory=list)
    bonds: list[tuple[int, int]] = field(default_factory=list)   # 0-based, chemical bonds
    has_explicit_bonds: bool = False

    @property
    def n_atoms(self) -> int:
        return len(self.atoms)

    @property
    def total_charge(self) -> float:
        return sum(a.charge for a in self.atoms)

    def sequence_signature(self) -> tuple:
        return tuple((a.resname, a.name) for a in self.atoms)

    def residue_names(self) -> list[str]:
        out: list[str] = []
        last = None
        for a in self.atoms:
            key = (a.resnr, a.icode, a.resname)
            if key != last:
                out.append(a.resname)
                last = key
        return out


@dataclass
class AtomType:
    name: str
    mass: Optional[float]
    params: tuple                                   # (bond_type, mass, ptype, sigma/c6, eps/c12)
    source: str


@dataclass
class ParsedTopology:
    path: Path
    moleculetypes: list[MoleculeType] = field(default_factory=list)
    atomtypes: dict[str, AtomType] = field(default_factory=dict)
    atomtype_redefinitions: list[dict] = field(default_factory=list)
    molecules: list[tuple[str, int]] = field(default_factory=list)
    system_name: str = ""
    has_defaults: bool = False
    includes: list[dict] = field(default_factory=list)          # {spec, resolved, from}
    files_read: list[str] = field(default_factory=list)
    forcefield_dirs: list[str] = field(default_factory=list)
    title_comments: list[str] = field(default_factory=list)
    sections: set[str] = field(default_factory=set)
    #: atomtype names defined in the *root* file itself (inline [ atomtypes ])
    inline_atomtypes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def missing_includes(self) -> list[str]:
        return [i["spec"] for i in self.includes if i["resolved"] is None]

    def moleculetype(self, name: str) -> Optional[MoleculeType]:
        for m in self.moleculetypes:
            if m.name == name:
                return m
        return None

    @property
    def is_master(self) -> bool:
        return bool(self.molecules)


_TEXT_CACHE: dict[str, list[str]] = {}


def _lines(path: Path) -> list[str]:
    key = str(path)
    if key not in _TEXT_CACHE:
        _TEXT_CACHE[key] = path.read_text(errors="replace").splitlines()
    return _TEXT_CACHE[key]


def clear_cache() -> None:
    _TEXT_CACHE.clear()


def _parse_atomtype(tokens: list[str]) -> Optional[tuple[Optional[float], tuple]]:
    # name [at.num] [bond_type] mass charge ptype V W  — locate ptype from the right
    idx = None
    for k in range(len(tokens) - 3, 0, -1):
        if tokens[k] in _PTYPES:
            idx = k
            break
    if idx is None or idx < 3:
        return None
    try:
        mass = float(tokens[idx - 2])
        v = float(tokens[idx + 1]); w = float(tokens[idx + 2])
        charge = float(tokens[idx - 1])
    except (ValueError, IndexError):
        return None
    bond_type = tokens[1] if idx - 2 > 1 and not _is_number(tokens[1]) else tokens[0]
    return mass, (bond_type, round(mass, 4), round(charge, 6), tokens[idx], round(v, 8), round(w, 10))


def _is_number(tok: str) -> bool:
    try:
        float(tok)
        return True
    except ValueError:
        return False


def parse_topology(path: Path, *, project_root: Optional[Path] = None,
                   data_dir: Optional[Path] = None) -> ParsedTopology:
    """Parse ``path`` and everything it includes (preprocessor-aware)."""
    path = Path(path).resolve()
    topo = ParsedTopology(path=path)
    state = {"section": None, "mol": None}
    defines: set[str] = set()
    _process(path, topo, state, defines, project_root, data_dir, depth=0)
    return topo


def _resolve_include(spec: str, here: Path, project_root: Optional[Path],
                     data_dir: Optional[Path]) -> Optional[Path]:
    candidates = [here.parent / spec]
    if project_root is not None:
        candidates.append(project_root / spec)
    if data_dir is not None:
        candidates.append(data_dir / spec)
    for c in candidates:
        if c.is_file():
            return c.resolve()
    return None


def _process(path: Path, topo: ParsedTopology, state: dict, defines: set[str],
             project_root: Optional[Path], data_dir: Optional[Path], depth: int) -> None:
    if depth > 30:
        topo.warnings.append(f"include depth limit reached at {path}")
        return
    topo.files_read.append(str(path))
    if (path.parent / "forcefield.itp").is_file() and str(path.parent) not in topo.forcefield_dirs:
        topo.forcefield_dirs.append(str(path.parent))
    active_stack: list[bool] = []
    try:
        lines = _lines(path)
    except OSError as exc:
        topo.warnings.append(f"cannot read {path}: {exc}")
        return
    for raw in lines:
        s = raw.strip()
        if not s:
            continue
        if s[0] == ";":
            if depth == 0 and len(topo.title_comments) < 12:
                topo.title_comments.append(s.lstrip("; ").strip())
            continue
        if s[0] == "#":
            directive = s.split()[0]
            arg = s.split()[1] if len(s.split()) > 1 else ""
            if directive == "#ifdef":
                active_stack.append(arg in defines); continue
            if directive == "#ifndef":
                active_stack.append(arg not in defines); continue
            if directive == "#else":
                if active_stack:
                    active_stack[-1] = not active_stack[-1]
                continue
            if directive == "#endif":
                if active_stack:
                    active_stack.pop()
                continue
            if not all(active_stack):
                continue
            if directive == "#define":
                defines.add(arg); continue
            if directive == "#undef":
                defines.discard(arg); continue
            if directive == "#include":
                m = _INCLUDE_RE.match(s)
                if not m:
                    continue
                spec = m.group(1)
                resolved = _resolve_include(spec, path, project_root, data_dir)
                topo.includes.append({"spec": spec, "resolved": str(resolved) if resolved else None,
                                      "from": str(path)})
                if resolved is not None:
                    _process(resolved, topo, state, defines, project_root, data_dir, depth + 1)
                continue
            continue
        if not all(active_stack):
            continue
        line = s.split(";", 1)[0].strip()
        if not line:
            continue
        m = _SECTION_RE.match(line)
        if m:
            state["section"] = m.group(1).strip().lower()
            topo.sections.add(state["section"])
            if state["section"] == "defaults":
                topo.has_defaults = True
            continue
        sec = state["section"]
        tok = line.split()
        if sec == "moleculetype":
            mol = MoleculeType(name=tok[0], nrexcl=int(tok[1]) if len(tok) > 1 and tok[1].isdigit() else 3,
                               source=str(path))
            topo.moleculetypes.append(mol)
            state["mol"] = mol
        elif sec == "atoms" and state["mol"] is not None:
            if len(tok) < 7:
                continue
            rm = _RESNR_RE.match(tok[2])
            try:
                if rm is None:
                    raise ValueError(tok[2])
                state["mol"].atoms.append(TopAtom(
                    atype=tok[1], resnr=int(rm.group(1)), resname=tok[3], name=tok[4],
                    charge=float(tok[6]), mass=float(tok[7]) if len(tok) > 7 and _is_number(tok[7]) else None,
                    icode=rm.group(2)))
            except ValueError:
                topo.warnings.append(f"unparseable [ atoms ] line in {path.name}: {line!r}")
        elif sec in ("bonds", "constraints") and state["mol"] is not None:
            if len(tok) >= 2 and tok[0].isdigit() and tok[1].isdigit():
                ftype = tok[2] if len(tok) > 2 else "1"
                if sec == "constraints" and ftype == "2":
                    continue          # type-2 constraints do not create connectivity
                i, j = int(tok[0]) - 1, int(tok[1]) - 1
                state["mol"].bonds.append((min(i, j), max(i, j)))
                state["mol"].has_explicit_bonds = True
        elif sec == "settles" and state["mol"] is not None:
            if tok and tok[0].isdigit():
                o = int(tok[0]) - 1
                state["mol"].bonds.extend([(o, o + 1), (o, o + 2)])
                state["mol"].has_explicit_bonds = True
        elif sec == "atomtypes":
            parsed = _parse_atomtype(tok)
            if parsed is None:
                continue
            mass, params = parsed
            prev = topo.atomtypes.get(tok[0])
            if prev is not None and prev.params != params:
                topo.atomtype_redefinitions.append(
                    {"name": tok[0], "first": prev.source, "second": str(path)})
            topo.atomtypes[tok[0]] = AtomType(name=tok[0], mass=mass, params=params, source=str(path))
            if depth == 0:
                topo.inline_atomtypes.append(tok[0])
        elif sec == "molecules":
            if len(tok) >= 2:
                try:
                    topo.molecules.append((tok[0], int(tok[1])))
                except ValueError:
                    topo.warnings.append(f"unparseable [ molecules ] line: {line!r}")
        elif sec == "system":
            topo.system_name = (topo.system_name + " " + line).strip()


def atom_mass(atom: TopAtom, atomtypes: dict[str, AtomType]) -> Optional[float]:
    if atom.mass is not None:
        return atom.mass
    at = atomtypes.get(atom.atype)
    return at.mass if at else None
