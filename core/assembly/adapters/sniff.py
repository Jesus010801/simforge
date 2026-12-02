"""Content-based format detection.

The extension and file name are *weak* hints only.  The decisive evidence is
the content: a GRO atom-count line plus fixed-column atom records, ``[ section ]``
headers of a GROMACS topology, XDR magic numbers of binary GROMACS files, etc.
A file whose content cannot be confirmed is reported as such rather than being
assigned a format from its extension.
"""
from __future__ import annotations

import re
import struct
from pathlib import Path

from core.assembly.models import Classification, Evidence, Strength

#: Formats with an S1 adapter (actually parsed).
ADAPTED = frozenset({"gro", "pdb", "top", "itp", "ff_dir"})
#: Formats recognized from content but deliberately not adapted in S1.
RECOGNIZED_NOT_ADAPTED = frozenset({"cif", "sdf", "mol2"})
#: GROMACS auxiliary / run formats (recognized; used as evidence only).
AUXILIARY = frozenset({"ndx", "mdp", "tpr", "cpt", "edr", "trr", "xtc", "gmx_log", "json", "yaml"})

_HEAD_BYTES = 65536

_EXT_HINT = {
    ".gro": "gro", ".pdb": "pdb", ".ent": "pdb", ".top": "top", ".itp": "itp",
    ".cif": "cif", ".mmcif": "cif", ".sdf": "sdf", ".mol": "sdf", ".mol2": "mol2",
    ".ndx": "ndx", ".mdp": "mdp", ".tpr": "tpr", ".cpt": "cpt", ".edr": "edr",
    ".trr": "trr", ".xtc": "xtc", ".log": "gmx_log", ".json": "json",
    ".yaml": "yaml", ".yml": "yaml",
}

_TOP_SECTIONS = frozenset({
    "defaults", "atomtypes", "bondtypes", "constrainttypes", "pairtypes", "angletypes",
    "dihedraltypes", "nonbond_params", "cmaptypes", "moleculetype", "atoms", "bonds",
    "pairs", "pairs_nb", "angles", "dihedrals", "exclusions", "constraints", "settles",
    "position_restraints", "distance_restraints", "dihedral_restraints",
    "orientation_restraints", "virtual_sites2", "virtual_sites3", "virtual_sites4",
    "virtual_sitesn", "cmap", "system", "molecules", "implicit_genborn_params",
})
_SECTION_RE = re.compile(r"^\s*\[\s*([^\]]+?)\s*\]")
_MDP_KEYS = frozenset({"integrator", "nsteps", "dt", "emtol", "nstxout", "coulombtype",
                       "rcoulomb", "rvdw", "tcoupl", "pcoupl", "cutoff-scheme", "cutoff_scheme",
                       "constraints", "nstlist", "ref_t", "ref-t", "tc-grps", "tc_grps"})

# XDR magic numbers (big-endian int32 at offset 0)
_MAGIC = {1995: "xtc", 1993: "trr", 171817: "cpt", -55555: "edr"}


def _ev(kind: str, detail: str, strength: Strength, contradiction: bool = False) -> Evidence:
    return Evidence(kind=kind, detail=detail, strength=strength, contradiction=contradiction)


def _ext_hint(path: Path) -> list[Evidence]:
    fmt = _EXT_HINT.get(path.suffix.lower())
    if fmt is None:
        return []
    return [_ev("extension_hint", f"extension {path.suffix!r} suggests {fmt}", Strength.WEAK)]


def _is_gro(lines: list[str]) -> str | None:
    if len(lines) < 3:
        return None
    try:
        n = int(lines[1].strip())
    except ValueError:
        return None
    if n < 0:
        return None
    if n == 0:
        box = lines[2].split()
        return "empty GRO (0 atoms) with box line" if len(box) in (3, 9) else None
    probe = lines[2:2 + min(n, 5)]
    for line in probe:
        if len(line) < 44:
            return None
        try:
            int(line[0:5])
            float(line[20:28]); float(line[28:36]); float(line[36:44])
        except ValueError:
            return None
    return f"atom-count line ({n}) followed by fixed-column GRO atom records"


def _is_pdb(lines: list[str]) -> str | None:
    n = 0
    for line in lines:
        rec = line[:6]
        if rec in ("ATOM  ", "HETATM"):
            try:
                float(line[30:38]); float(line[38:46]); float(line[46:54])
            except ValueError:
                return None
            n += 1
            if n >= 3:
                break
    if n:
        return f"{n}+ ATOM/HETATM records with fixed-column coordinates"
    return None


def _topology_kind(lines: list[str]) -> tuple[str, str] | None:
    sections: list[str] = []
    for line in lines:
        m = _SECTION_RE.match(line.split(";", 1)[0])
        if m:
            sections.append(m.group(1).strip().lower())
    if not sections:
        return None
    known = [s for s in sections if s in _TOP_SECTIONS]
    if not known:
        return None
    if "system" in known or "molecules" in known:
        return "top", f"GROMACS topology sections {sorted(set(known))[:6]} incl. [ system ]/[ molecules ]"
    return "itp", f"GROMACS include-topology sections {sorted(set(known))[:6]}"


def _is_ndx(lines: list[str]) -> str | None:
    headers: list[str] = []
    for line in lines[:400]:
        s = line.strip()
        if not s:
            continue
        m = _SECTION_RE.match(s)
        if m:
            headers.append(m.group(1).strip().lower())
            continue
        if not headers or not all(tok.isdigit() for tok in s.split()):
            return None
    # Integer-only data under headers.  [ position_restraints ] include files are
    # also integer-only, so require at least one non-topology group name (make_ndx
    # always writes [ System ] first).
    if headers and any(h not in _TOP_SECTIONS or h == "system" for h in headers):
        return "index groups: [ name ] headers followed by integer atom ids"
    return None


def _is_mdp(lines: list[str]) -> str | None:
    keys = set()
    for line in lines[:400]:
        s = line.split(";", 1)[0].strip()
        if "=" in s:
            keys.add(s.split("=", 1)[0].strip().lower())
    hit = keys & _MDP_KEYS
    return f"MD parameter keys {sorted(hit)[:4]}" if len(hit) >= 2 else None


def sniff_file(path: Path) -> tuple[str, Classification]:
    """Return ``(format, classification)`` for one regular file."""
    hints = _ext_hint(path)
    try:
        with path.open("rb") as fh:
            head = fh.read(_HEAD_BYTES)
    except OSError as exc:
        return "unreadable", Classification.from_evidence(
            "unreadable", [_ev("io_error", str(exc), Strength.DECISIVE)] + hints)

    if len(head) >= 4:
        magic = struct.unpack(">i", head[:4])[0]
        if magic in _MAGIC:
            fmt = _MAGIC[magic]
            ev = [_ev("xdr_magic", f"XDR magic number {magic} identifies {fmt}", Strength.DECISIVE)]
            return fmt, Classification.from_evidence(fmt, ev + hints)
    if b"VERSION " in head[:64] and b"\x00" in head[:64]:
        ev = [_ev("tpr_header", "XDR header string 'VERSION ...' of a GROMACS run input", Strength.DECISIVE)]
        return "tpr", Classification.from_evidence("tpr", ev + hints)
    if b"\x00" in head[:4096]:
        return "binary_unknown", Classification.from_evidence(
            "binary_unknown", [_ev("binary", "binary content with no known magic", Strength.MODERATE)] + hints)

    text = head.decode("utf-8", errors="replace")
    lines = text.splitlines()
    stripped = text.lstrip()

    checks: list[tuple[str, str | None]] = []
    if "@<TRIPOS>MOLECULE" in text:
        checks.append(("mol2", "@<TRIPOS>MOLECULE record"))
    if ("V2000" in text or "V3000" in text) and ("M  END" in text or "$$$$" in text):
        checks.append(("sdf", "MDL connection-table counts line and M  END/$$$$ terminator"))
    if stripped.startswith("data_") and ("_atom_site." in text or "loop_" in text):
        checks.append(("cif", "data_ block with loop_/_atom_site categories"))
    for fmt, why in checks:
        return fmt, Classification.from_evidence(
            fmt, [_ev("content_signature", why, Strength.DECISIVE)] + hints)

    if stripped.startswith("{"):
        return "json", Classification.from_evidence(
            "json", [_ev("content_signature", "JSON object", Strength.MODERATE)] + hints)
    why = _is_gro(lines)
    if why:
        return "gro", Classification.from_evidence(
            "gro", [_ev("content_signature", why, Strength.DECISIVE)] + hints)
    why = _is_ndx(lines)
    if why:
        return "ndx", Classification.from_evidence(
            "ndx", [_ev("content_signature", why, Strength.DECISIVE)] + hints)
    tk = _topology_kind(lines)
    if tk:
        fmt, why = tk
        return fmt, Classification.from_evidence(
            fmt, [_ev("content_signature", why, Strength.DECISIVE)] + hints)
    why = _is_pdb(lines)
    if why:
        return "pdb", Classification.from_evidence(
            "pdb", [_ev("content_signature", why, Strength.DECISIVE)] + hints)
    uncommented = [ln for ln in lines[:400] if not ln.lstrip().startswith(";")]
    if any("GROMACS" in ln for ln in uncommented) and any(
            ln.strip() in ("Command line:", "Log file opened") or ln.startswith("Log file opened")
            for ln in uncommented):
        return "gmx_log", Classification.from_evidence(
            "gmx_log", [_ev("content_signature", "GROMACS log header (Command line:)", Strength.DECISIVE)] + hints)
    why = _is_mdp(lines)
    if why:
        return "mdp", Classification.from_evidence(
            "mdp", [_ev("content_signature", why, Strength.STRONG)] + hints)
    if path.suffix.lower() in (".yaml", ".yml"):
        return "yaml", Classification.from_evidence("yaml", hints)
    return "unknown_text", Classification.from_evidence(
        "unknown_text", [_ev("no_signature", "no known content signature", Strength.MODERATE)] + hints)


def is_forcefield_dir(path: Path) -> bool:
    return path.is_dir() and (path / "forcefield.itp").is_file()
