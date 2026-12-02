"""``assemble_master_topology`` — one transactional, component-agnostic master builder.

Two modes, one validation:

* ``extend_existing_master`` — the active master is an immutable input (already relocated
  next to the output by the caller).  Its text is kept: new atomtype companions are inserted
  right after the force-field include (atomtypes must precede every moleculetype), new
  component ITPs and then the solvent / ion definitions the master lacks for the target
  right before ``[ system ]`` (top level), and only ``[ molecules ]`` is
  reconstructed — from the caller's complete frontier alignment, never by appending.
* ``compose_from_components`` — no master exists: force field, companions, component ITPs
  (frontier order), solvent/ion definitions, ``[ system ]``, ``[ molecules ]``.

Inline ``[ atomtypes ]``: a component ITP may define its atomtypes inline only while no
moleculetype precedes it.  When one would follow a moleculetype (a second such component, or
any in extend mode), the inline sections of all such components are merged into one
``[ atomtypes ]`` section right after the force-field include (identical definitions once;
conflicting ones refused) and the master includes a derived copy of each of those components
without its ``[ atomtypes ]`` section (``<master stem>_<file name>``, written beside the master
and recorded as an output).  The component files themselves are never modified.

Postconditions (blocking): the active include closure resolves (everything the preprocessor
reads with the current defines, including the components' own active includes), every moleculetype is defined
exactly once, every atomtype resolves, no conflicting atomtype redefinition, no include
twice, one force-field context, ``[ molecules ]`` reproduces every coordinate atom exactly
once, ``[ atomtypes ]`` never follows a ``[ moleculetype ]`` in the active include closure, and
(extend) everything of the old master outside ``[ molecules ]`` is preserved line for line.  Includes inside inactive conditional blocks of the integrated components
(e.g. ``#ifdef POSRES``) are reported, not blocking.  Component files and the old master are
never modified.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Literal, Optional

from pydantic import BaseModel, Field

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import ParsedTopology, clear_cache, parse_topology
from core.assembly.topology_alignment import align_declared, net_charge
from core.provenance import gromacs_data_prefix, simforge_version
from core.transaction.files import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.transaction.models import Check, OpStatus, OperationResult, Violation

OPERATION = "assemble_master_topology"
STAGED_TOP = "topol.top"
_INCLUDE = re.compile(r'^\s*#include\s+(["<])(.+?)[">]')
_SECTION = re.compile(r"^\s*\[\s*([^\]]+?)\s*\]")
_COND_OPEN = re.compile(r"^\s*#\s*(ifdef|ifndef|if)\b")
_COND_CLOSE = re.compile(r"^\s*#\s*endif\b")


class AssembleMasterRequest(BaseModel):
    """Everything explicit; paths are include specs as seen from the output directory.

    * ``atomtype_includes``     companions to add (provenance-proven), dependency order
    * ``moleculetype_includes`` component ITPs to add, in order of first frontier appearance
    * ``molecules``             the COMPLETE ordered [ molecules ] derived from the frontier alignment
    * ``forcefield_include`` / ``system_name``  compose mode only
    * ``solvent_ion_includes``  explicit target water / ion definitions (compose: always; extend: only
                                those the master lacks — the caller never repeats one it includes)
    * ``component_assignments`` evidence for non-unique block assignments (recorded, not rendered)
    """
    mode: Literal["extend_existing_master", "compose_from_components"]
    atomtype_includes: list[str] = Field(default_factory=list)
    moleculetype_includes: list[str] = Field(default_factory=list)
    molecules: list[tuple[str, int]]
    forcefield_include: Optional[str] = None
    solvent_ion_includes: list[str] = Field(default_factory=list)
    system_name: str = "SimForge system"
    #: how each new block got its definition (verified relationship / equivalent assignment); provenance
    component_assignments: list[dict] = Field(default_factory=list)


class AssembleMasterResult(OperationResult):
    operation: str = OPERATION
    mode: Optional[str] = None
    molecules_before: list[list] = Field(default_factory=list)      # extend: the old master's entries
    molecules_after: list[list] = Field(default_factory=list)
    molecules_reconstructed: bool = False
    includes_added: list[str] = Field(default_factory=list)
    #: component include -> derived include (inline [ atomtypes ] moved into the master)
    atomtypes_hoisted_from: dict[str, str] = Field(default_factory=dict)
    n_atoms: Optional[int] = None
    covered_atoms: Optional[int] = None
    component_charges_e: dict[str, float] = Field(default_factory=dict)
    system_net_charge_e: Optional[float] = None


def _top_level_includes(lines: list[str]) -> list[tuple[int, str, str]]:
    """(line index, quote char, spec) of includes outside any conditional block."""
    out, depth = [], 0
    for i, line in enumerate(lines):
        if _COND_OPEN.match(line):
            depth += 1
        elif _COND_CLOSE.match(line):
            depth = max(0, depth - 1)
        elif depth == 0 and (m := _INCLUDE.match(line)):
            out.append((i, m.group(1), m.group(2)))
    return out


def _depth_at(lines: list[str], idx: int) -> int:
    depth = 0
    for line in lines[:idx]:
        if _COND_OPEN.match(line):
            depth += 1
        elif _COND_CLOSE.match(line):
            depth = max(0, depth - 1)
    return depth


def _section_line(lines: list[str], name: str) -> Optional[int]:
    return next((i for i, l in enumerate(lines)
                 if (m := _SECTION.match(l.split(";", 1)[0])) and m.group(1).strip().lower() == name), None)


def _molecules_block(molecules: list[tuple[str, int]]) -> list[str]:
    w = max([16] + [len(n) + 2 for n, _ in molecules])
    return ["[ molecules ]", "; Compound" + " " * (w - 10) + "#mols"] + [f"{n:<{w}s}{c}" for n, c in molecules]


def _resolve(spec: str, here: Path) -> Optional[Path]:
    for base in (here, gromacs_data_prefix()):
        if base is not None and (Path(base) / spec).is_file():
            return (Path(base) / spec).resolve()
    return None


def _split_atomtypes(path: Path) -> tuple[list[str], str, list[str]]:
    """(inline ``[ atomtypes ]`` rows, the file text without those sections, problems)."""
    rows, keep, problems, depth, inside = [], [], [], 0, False
    for line in path.read_text(errors="replace").splitlines():
        if _COND_OPEN.match(line):
            depth += 1
        elif _COND_CLOSE.match(line):
            depth = max(0, depth - 1)
        m = _SECTION.match(line.split(";", 1)[0])
        if m:
            inside = m.group(1).strip().lower() == "atomtypes"
            if inside and depth:
                problems.append(f"{path.name}: [ atomtypes ] inside a conditional block")
            if inside:
                continue
        if inside:
            if line.split(";", 1)[0].strip():
                rows.append(line)
            continue
        if _INCLUDE.match(line):
            problems.append(f"{path.name}: includes {_INCLUDE.match(line).group(2)!r}; a copy beside the master "
                            "would resolve it from another directory")
        keep.append(line)
    return rows, "\n".join(keep) + "\n", problems


def _hoist_atomtypes(req: AssembleMasterRequest, root: Path, stem: str, extend: bool
                     ) -> tuple[dict[str, tuple[str, str]], list[str], list[str]]:
    """({component spec: (derived name, derived text)}, merged [ atomtypes ] lines, problems).

    Empty unless a component with inline [ atomtypes ] would follow a moleculetype."""
    split = {spec: _split_atomtypes(_resolve(spec, root)) for spec in req.moleculetype_includes}
    defining = [spec for spec in req.moleculetype_includes if split[spec][0]]
    if not defining or (not extend and defining == req.moleculetype_includes[:1]):
        return {}, [], []                      # in place they precede every moleculetype: valid as is
    problems, seen, merged, derived, used = [], {}, [], {}, set()
    for spec in defining:
        rows, text, probs = split[spec]
        problems += probs
        for row in rows:
            tok = row.split(";", 1)[0].split()
            if tok[0] in seen:
                if seen[tok[0]][1] != tok:
                    problems.append(f"atomtype {tok[0]} is defined differently in {seen[tok[0]][0]} and {spec}")
                continue
            seen[tok[0]] = (spec, tok)
            merged.append(row)
        name = f"{stem}_{Path(spec).name}"
        k = 1
        while name in used:
            k += 1
            name = f"{stem}_{k}_{Path(spec).name}"
        used.add(name)
        derived[spec] = (name, text)
    block = ["; [ atomtypes ] of the integrated components (moved here: atomtypes precede every moleculetype)",
             "[ atomtypes ]"] + merged + [""]
    return derived, block, problems


def _render_extend(text: str, req: AssembleMasterRequest, hoisted: Optional[list[str]] = None
                   ) -> tuple[Optional[str], list[int], list[str]]:
    """(rendered text, indices of inserted lines in the part before [ molecules ], problems)."""
    lines = text.splitlines()
    problems: list[str] = []
    incs = _top_level_includes(lines)
    ff = [i for i, _, s in incs if s.endswith("forcefield.itp")]
    sys_i = _section_line(lines, "system")
    mol_i = _section_line(lines, "molecules")
    if len(ff) != 1:
        problems.append(f"the master has {len(ff)} top-level force-field includes (exactly one required)")
    if sys_i is None or mol_i is None or mol_i < sys_i:
        problems.append("the master has no [ system ] followed by [ molecules ]")
    elif _depth_at(lines, sys_i):
        problems.append("[ system ] lies inside a conditional block")
    if problems:
        return None, [], problems
    after_mol = next((i for i in range(mol_i + 1, len(lines)) if _SECTION.match(lines[i].split(";", 1)[0])), len(lines))
    head = lines[:mol_i]
    out, inserted = [], []
    for i, line in enumerate(head):
        if i == sys_i and req.moleculetype_includes:
            out.append("; component topologies integrated by simforge assemble")
            inserted.append(len(out) - 1)
            for spec in req.moleculetype_includes:
                out.append(f'#include "{spec}"')
                inserted.append(len(out) - 1)
            out.append("")
            inserted.append(len(out) - 1)
        if i == sys_i and req.solvent_ion_includes:
            out.append("; solvent / ion definitions required by the assembly target")
            inserted.append(len(out) - 1)
            for spec in req.solvent_ion_includes:
                out.append(f'#include "{spec}"')
                inserted.append(len(out) - 1)
            out.append("")
            inserted.append(len(out) - 1)
        out.append(line)
        if i == ff[0]:
            for spec in req.atomtype_includes:
                out.append(f'#include "{spec}"')
                inserted.append(len(out) - 1)
            for hl in hoisted or []:
                out.append(hl)
                inserted.append(len(out) - 1)
    out += _molecules_block(req.molecules) + lines[after_mol:]
    return "\n".join(out) + "\n", inserted, []


def _render_compose(req: AssembleMasterRequest, hoisted: Optional[list[str]] = None) -> str:
    out = ["; composed by simforge assemble from resolved component topologies", "",
           f'#include "{req.forcefield_include}"']
    out += [f'#include "{s}"' for s in req.atomtype_includes]
    if hoisted:
        out += [""] + hoisted[:-1]
    out += [""] + [f'#include "{s}"' for s in req.moleculetype_includes]
    if req.solvent_ion_includes:
        out += [""] + [f'#include "{s}"' for s in req.solvent_ion_includes]
    out += ["", "[ system ]", req.system_name, ""] + _molecules_block(req.molecules)
    return "\n".join(out) + "\n"


def _parse(top: Path, root: Path) -> ParsedTopology:
    clear_cache()
    return parse_topology(top, project_root=root, data_dir=gromacs_data_prefix())


def assemble_master_topology(system_gro: Path, request: AssembleMasterRequest, master_out: Path, *,
                             base_master: Optional[Path] = None, component_files: Optional[dict[str, Path]] = None,
                             reuse: bool = False, overwrite: bool = False, execute: bool = True,
                             provenance_path: Optional[Path] = None) -> AssembleMasterResult:
    system_gro, master_out = Path(system_gro), Path(master_out)
    root = master_out.parent
    prov = Path(provenance_path) if provenance_path else default_provenance_path(master_out)
    res = AssembleMasterResult(status=OpStatus.PRECONDITION_FAILED, mode=request.mode,
                               request=request.model_dump(mode="json"), simforge_version=simforge_version(),
                               staged_files={STAGED_TOP: "assembled master topology"})
    V = res.preconditions
    inputs: dict[str, Path] = {"system_coordinates": system_gro}
    if request.mode == "extend_existing_master":
        if base_master is None:
            V.append(Violation(field="base_master", message="extend mode needs the active master"))
            return res
        base_master = Path(base_master)
        inputs["base_master"] = base_master
        if base_master.parent.resolve() != root.resolve():
            V.append(Violation(field="base_master", message="the base master must be relocated next to the output "
                               "(its quoted includes are resolved from there)"))
    elif not request.forcefield_include:
        V.append(Violation(field="forcefield_include", message="compose mode needs the force-field include"))
    for k, p in (component_files or {}).items():
        inputs[k] = Path(p)
    for role, p in inputs.items():
        if not Path(p).is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    for spec in request.atomtype_includes + request.moleculetype_includes + request.solvent_ion_includes + (
            [request.forcefield_include] if request.forcefield_include else []):
        if _resolve(spec, root) is None:
            V.append(Violation(field="includes", message=f"{spec!r} does not resolve from {root}"))
    if V:
        return res
    base_text = base_master.read_text() if base_master is not None else None
    derived, hoisted, problems = _hoist_atomtypes(request, root, master_out.stem, base_text is not None)
    for p in problems:
        V.append(Violation(field="component_atomtypes", message=p))
    if V:
        return res
    rendered = request
    if derived:
        res.atomtypes_hoisted_from = {spec: name for spec, (name, _) in derived.items()}
        rendered = request.model_copy(update={"moleculetype_includes": [
            derived[s][0] if s in derived else s for s in request.moleculetype_includes]})
    if base_text is not None:
        res.molecules_before = [list(e) for e in _parse(base_master, root).molecules]
    if base_text is not None:
        text, inserted, problems = _render_extend(base_text, rendered, hoisted)
        for p in problems:
            V.append(Violation(field="base_master", message=p))
        if V:
            return res
    else:
        text, inserted = _render_compose(rendered, hoisted), []
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    outputs = {"output_topology": master_out,
               **{f"component_topology:{spec}": root / name for spec, (name, _) in derived.items()}}
    if reuse:
        doc, why = try_reuse(OPERATION, res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(AssembleMasterResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]
    st = Staging(root, "assemble_master")
    res.staging_dir = str(st.path)
    staged = st.write(STAGED_TOP, text)
    for name, dtext in derived.values():
        st.write(name, dtext)
    components = [st.path / derived[s][0] if s in derived else _resolve(s, root) for s in request.moleculetype_includes]
    _postconditions(res, staged, root, read_gro(system_gro), request, base_text, inserted, components)
    for f in res.inputs:                                         # inputs are immutable
        if fingerprint(f.role, Path(f.path)).sha256 != f.sha256:
            res.checks.append(Check(name=f"input_unchanged:{f.role}", passed=False))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    res.molecules_after = [list(e) for e in request.molecules]
    res.molecules_reconstructed = True
    res.includes_added = rendered.atomtype_includes + rendered.moleculetype_includes + (
        [request.forcefield_include] if base_text is None else []) + request.solvent_ion_includes
    return commit(res, st, {STAGED_TOP: ("output_topology", master_out),
                            **{name: (f"component_topology:{spec}", root / name)
                               for spec, (name, _) in derived.items()}}, prov)


def _directive_order(top: Path, root: Path) -> list[str]:
    """Places where [ atomtypes ] follows a [ moleculetype ] in the active include closure
    (conditional blocks are skipped: inactive by default, and never used for these here)."""
    bad: list[str] = []
    state = {"moleculetype": None}
    data = gromacs_data_prefix()

    def walk(path: Path, depth: int) -> None:
        if depth > 30:
            return
        cond = 0
        for k, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
            if _COND_OPEN.match(line):
                cond += 1
                continue
            if _COND_CLOSE.match(line):
                cond = max(0, cond - 1)
                continue
            if cond:
                continue
            if (m := _INCLUDE.match(line)):
                spec = m.group(2)
                local = [root / spec, path.parent / spec] if depth == 0 else [path.parent / spec, root / spec]
                cands = (local if m.group(1) == '"' else []) + ([Path(data) / spec] if data is not None else [])
                hit = next((c for c in cands if c.is_file()), None)
                if hit is not None:
                    walk(hit, depth + 1)
                continue
            sec = _SECTION.match(line.split(";", 1)[0])
            if not sec:
                continue
            name = sec.group(1).strip().lower()
            if name == "moleculetype" and state["moleculetype"] is None:
                state["moleculetype"] = f"{path.name}:{k}"
            elif name == "atomtypes" and state["moleculetype"] is not None:
                bad.append(f"{path.name}:{k} (after the [ moleculetype ] at {state['moleculetype']})")

    walk(top, 0)
    return bad


def _postconditions(res: AssembleMasterResult, staged: Path, root: Path, view, req: AssembleMasterRequest,
                    base_text: Optional[str], inserted: list[int], components: list[Path]) -> None:
    C = res.checks.append
    top = _parse(staged, root)
    C(Check(name="includes_resolve", passed=not top.missing_includes, values={"missing": top.missing_includes}))
    lines = staged.read_text().splitlines()
    incs = _top_level_includes(lines)
    # specs are written as seen from the output directory; derived component copies are staged
    # beside the staged master until commit
    resolved = [(_resolve(s, root) or _resolve(s, staged.parent)) if q == '"' else s for _, q, s in incs]
    dup = sorted({str(p) for p in resolved if resolved.count(p) > 1})
    C(Check(name="no_duplicate_includes", passed=not dup, values={"duplicates": dup}))
    # Include semantics, explicit:
    #  * active closure (what grompp reads with the current defines, followed by the parser,
    #    including #include lines inside the integrated components) -> ``includes_resolve``, blocking;
    #  * includes inside conditional blocks of the integrated components (e.g. #ifdef POSRES)
    #    -> diagnostic only: inactive by default, and components are included in place, so
    #    integration cannot change whether they resolve.
    order = _directive_order(staged, root)
    C(Check(name="atomtypes_precede_moleculetypes", passed=not order,
            detail="grompp refuses an [ atomtypes ] directive after a [ moleculetype ] (invalid directive order)",
            values={"atomtypes_after_moleculetype": order[:5]}))
    conditional: list[str] = []
    for spec, itp in zip(req.moleculetype_includes, components):
        depth = 0
        for line in itp.read_text(errors="replace").splitlines():
            if _COND_OPEN.match(line):
                depth += 1
            elif _COND_CLOSE.match(line):
                depth = max(0, depth - 1)
            elif depth and (m := _INCLUDE.match(line)) and m.group(1) == '"' and \
                    _resolve(m.group(2), itp.parent) is None:
                conditional.append(f"{spec}: {m.group(2)}")
    C(Check(name="conditional_component_includes", passed=not conditional, severity="advisory",
            detail="includes inside inactive conditional blocks of integrated components (diagnostic; the "
                   "active include closure is checked by includes_resolve)", values={"unresolved": conditional}))
    names = [mt.name for mt in top.moleculetypes]
    multiply = sorted({n for n, _ in req.molecules if names.count(n) != 1})
    C(Check(name="moleculetypes_defined_once", passed=not multiply, values={"not_exactly_once": multiply}))
    used = {a.atype for n, _ in top.molecules if top.moleculetype(n) for a in top.moleculetype(n).atoms}
    undefined = sorted(t for t in used if t not in top.atomtypes)
    C(Check(name="atomtypes_resolve", passed=not undefined, values={"undefined": undefined[:8]}))
    C(Check(name="no_conflicting_atomtype_definitions", passed=not top.atomtype_redefinitions,
            values={"redefinitions": top.atomtype_redefinitions[:5]}))
    C(Check(name="single_forcefield_context", passed=len(top.forcefield_dirs) == 1,
            values={"forcefield_dirs": top.forcefield_dirs}))
    C(Check(name="molecules_as_derived", passed=[tuple(e) for e in top.molecules] == [tuple(e) for e in req.molecules],
            values={"topology": [list(e) for e in top.molecules], "requested": [list(e) for e in req.molecules]}))
    al = align_declared(top, view)
    res.n_atoms, res.covered_atoms = view.n_atoms, al.covered_atoms
    C(Check(name="topology_reproduces_every_coordinate_atom", passed=al.consistent and al.covered_atoms == view.n_atoms,
            detail=f"{al.status}: {al.detail}", values={"n_atoms": view.n_atoms, "covered": al.covered_atoms}))
    if al.consistent:
        q = net_charge(top, al.blocks)
        res.system_net_charge_e = None if q is None else round(q, 4)
    res.component_charges_e = {n: round(top.moleculetype(n).total_charge, 6) for n, _ in req.molecules
                               if top.moleculetype(n) is not None}
    if base_text is not None:
        old = base_text.splitlines()
        cut_old, cut_new = _section_line(old, "molecules"), _section_line(lines, "molecules")
        kept = [l for i, l in enumerate(lines[:cut_new]) if i not in set(inserted)]
        C(Check(name="existing_master_preserved", passed=kept == old[:cut_old],
                detail="every line of the old master outside [ molecules ] is kept, in order"))
