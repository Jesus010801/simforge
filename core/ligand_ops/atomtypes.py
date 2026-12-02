"""Atomtype namespace planning and section-aware reference rewriting.

Rewritten fields (supported GROMACS/LigParGen-OPLS grammar)::

    [ atomtypes ]       name (field 1)
    [ atoms ]           type (field 2), typeB (field 9) when present
    [ pairtypes ]       atomtype references (fields 1-2)
    [ nonbond_params ]  atomtype references (fields 1-2)

Never touched: comments, atom/residue names, ``bond_type``, index-based
``[ bonds ] [ angles ] [ dihedrals ] [ pairs ]`` and preprocessor lines.  No
whole-file regex is used.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, Optional

from core.assembly.adapters.topology import AtomType

_REWRITE_FIELDS: dict[str, tuple[int, ...]] = {
    "atomtypes": (0,), "atoms": (1, 8), "pairtypes": (0, 1), "nonbond_params": (0, 1),
}
_SECTION = re.compile(r"^\s*\[\s*([^\]]+?)\s*\]")
_SANITIZE = re.compile(r"[^A-Za-z0-9_]")


def sanitize_prefix(raw: str) -> str:
    s = _SANITIZE.sub("_", raw.strip()) or "MOL"
    return f"C_{s}" if s[0].isdigit() else s


def _is_number(tok: str) -> bool:
    try:
        float(tok)
        return True
    except ValueError:
        return False


def rewrite_atomtype_references(text: str, renames: dict[str, str]) -> str:
    if not renames:
        return text
    out: list[str] = []
    section: Optional[str] = None
    for line in text.splitlines(keepends=True):
        body = line.rstrip("\r\n")
        eol = line[len(body):]
        stripped = body.strip()
        if not stripped or stripped.startswith(";") or stripped.startswith("#"):
            out.append(line)
            continue
        m = _SECTION.match(body.split(";", 1)[0])
        if m:
            section = m.group(1).strip().lower()
            out.append(line)
            continue
        fields = _REWRITE_FIELDS.get(section or "")
        if not fields:
            out.append(line)
            continue
        cut = body.find(";")
        code, comment = (body, "") if cut < 0 else (body[:cut], body[cut:])
        tokens = re.split(r"(\s+)", code)
        data_idx = [i for i, t in enumerate(tokens) if t and not t[0].isspace()]
        for f in fields:
            if f < len(data_idx):
                tok = tokens[data_idx[f]]
                if section == "atoms" and f == 8 and _is_number(tok):
                    continue
                if tok in renames:
                    tokens[data_idx[f]] = renames[tok]
        out.append("".join(tokens) + comment + eol)
    return "".join(out)


def atomtype_references(text: str) -> set[str]:
    """Every atomtype name referenced by ``[ atoms ]`` (type/typeB) in ``text``."""
    refs: set[str] = set()
    section = None
    for raw in text.splitlines():
        code = raw.split(";", 1)[0].strip()
        if not code or code.startswith("#"):
            continue
        m = _SECTION.match(code)
        if m:
            section = m.group(1).strip().lower()
            continue
        if section == "atoms":
            tok = code.split()
            if len(tok) >= 2:
                refs.add(tok[1])
            if len(tok) >= 9 and not _is_number(tok[8]):
                refs.add(tok[8])
    return refs


@dataclass
class NamespacePlan:
    prefix: str
    policy: str
    renames: dict[str, str] = field(default_factory=dict)
    reused: list[str] = field(default_factory=list)
    violations: list[str] = field(default_factory=list)


def plan_namespace(component: dict[str, AtomType], reference: dict[str, AtomType], prefix: str,
                   policy: Literal["component", "colliding"] = "component") -> NamespacePlan:
    """Deterministic rename plan for the component's own atomtypes.

    ``component``: names -> parameters (``component`` policy renames all,
    ``colliding`` only names defined in ``reference`` with different
    parameters).  A name already carrying ``<prefix>_`` is never prefixed
    again.  A generated name already in ``reference`` is reused only with
    identical parameters; otherwise the plan is invalid.
    """
    plan = NamespacePlan(prefix=prefix, policy=policy)
    tag = f"{prefix}_"
    for name in sorted(component):
        own = component[name]
        if name.startswith(tag):
            new = name
        elif policy == "component":
            new = tag + name
        else:
            ref = reference.get(name)
            new = tag + name if (ref is not None and ref.params != own.params) else name
        ref_new = reference.get(new)
        if ref_new is not None:
            if ref_new.params == own.params:
                plan.reused.append(new)
            else:
                plan.violations.append(f"{new!r} is already defined in {ref_new.source} with different parameters")
        if new != name:
            plan.renames[name] = new
    return plan


# ── bonded-term dependency on (bond) type lookup ───────────────────────────

_MIN_TOKENS_WITH_PARAMS = {"bonds": 4, "angles": 5, "dihedrals": 6, "constraints": 4, "pairs": 4}


def forcefield_gen_pairs(ff_dir: Optional[Path]) -> Optional[bool]:
    """``gen-pairs`` from the force field's ``[ defaults ]`` (None if unknown)."""
    if ff_dir is None or not (Path(ff_dir) / "forcefield.itp").is_file():
        return None
    section = None
    for raw in (Path(ff_dir) / "forcefield.itp").read_text(errors="replace").splitlines():
        code = raw.split(";", 1)[0].strip()
        if not code or code.startswith("#"):
            continue
        m = _SECTION.match(code)
        if m:
            section = m.group(1).strip().lower()
            continue
        if section == "defaults":
            tok = code.split()
            return len(tok) >= 3 and tok[2].lower() in ("yes", "y", "1")
    return None


def classify_bonded_terms(itp_text: str, gen_pairs: Optional[bool]):
    """Explicit-parameter bonded lines are safe under namespacing; lines relying
    on type lookup are not (their lookup would no longer match).  ``[ pairs ]``
    without parameters are generated from atomtype LJ parameters, which
    namespacing preserves — safe only with ``gen-pairs = yes``."""
    from core.ligand_ops.models import BondedTermsReport
    rep = BondedTermsReport(gen_pairs=gen_pairs)
    section = None
    for raw in itp_text.splitlines():
        code = raw.split(";", 1)[0].strip()
        if not code or code.startswith("#"):
            continue
        m = _SECTION.match(code)
        if m:
            section = m.group(1).strip().lower()
            continue
        if section == "cmap":
            rep.implicit_type_lookup["cmap"] = rep.implicit_type_lookup.get("cmap", 0) + 1
            continue
        need = _MIN_TOKENS_WITH_PARAMS.get(section or "")
        if need is None:
            continue
        tok = code.split()
        if len(tok) >= need:
            rep.explicit[section] = rep.explicit.get(section, 0) + 1
        elif section == "pairs":
            rep.generated_pairs += 1
        else:
            rep.implicit_type_lookup[section] = rep.implicit_type_lookup.get(section, 0) + 1
    rep.safe = not rep.implicit_type_lookup and (rep.generated_pairs == 0 or gen_pairs is True)
    return rep
