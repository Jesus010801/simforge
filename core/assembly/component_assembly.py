"""Generic component tiling for topology assembly (read-only, pure).

    frontier coordinates
        -> which molecular blocks does the active (partial) master already represent?
        -> which blocks are missing?
        -> does each missing block have exactly one compatible first-class topology component?
        -> the complete ordered [ molecules ] of the system

Nothing here knows about proteins, ligands or membranes.  A block is a run of coordinate
atoms whose (residue name, atom name) sequence is exactly a moleculetype's; the
moleculetype's own atom count decides how many atoms one molecule is (so a single DPP
moleculetype holding 128 lipid residues is ONE molecule — residue counts are never used).

Precedence at each coordinate position (the coordinates must match exactly in every case):

1. a moleculetype the active master already declares (the existing representation is kept);
2. a verified component relationship: the frontier coordinates are the verified output of a
   provenance sidecar that records which of its topology outputs describes which atom range
   (``result.component_blocks``) — the producer's identity binding wins;
3. the unique (longest) matching component definition;
4. several definitions that are *semantically* equivalent (``semantic_signature``: every
   parsed line of the moleculetype — atoms with types, charges, masses, all bonded and
   exclusion sections with their parameters, virtual sites, conditional blocks with the
   content of what they include — identical up to the moleculetype name, comments and number
   formatting) and differently named -> interchangeable: consumed once each in name order,
   recorded as ``equivalent_component_assignment`` (every assignment is the same model);
5. anything else (any difference, or equivalence not establishable) -> ambiguous: a Decision —
   except when equivalence cannot be established because an ``#include`` of a candidate (in any
   preprocessor branch, nested includes too) names a file that does not exist: that is a missing
   input, recorded with the file and the include that references it (``unresolved_includes``),
   never a choice between the candidates.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from core.assembly.adapters.topology import MoleculeType, ParsedTopology
from core.assembly.topology_alignment import _Matcher


@dataclass
class Candidate:
    mt: MoleculeType
    source: Path                       # the file defining the moleculetype
    from_master: bool
    aid: Optional[str] = None          # discovered artifact id of ``source`` (None: library file)


@dataclass
class Block:
    start: int
    end: int                           # exclusive
    name: str
    source: Path
    from_master: bool


@dataclass
class ComponentTiling:
    blocks: list[Block] = field(default_factory=list)
    uncovered: list[dict] = field(default_factory=list)          # {resname, resnum, atom_range}
    ambiguous: list[dict] = field(default_factory=list)          # {atom, candidates: [(name, source)], equivalence,
    #                                                              unresolved_includes?}
    equivalent_choices: list[dict] = field(default_factory=list)
    relationship_assignments: list[dict] = field(default_factory=list)
    master_incoherent: Optional[str] = None
    name_conflicts: list[str] = field(default_factory=list)

    @property
    def molecules(self) -> list[tuple[str, int]]:
        """Consecutive molecules of one moleculetype form one [ molecules ] entry."""
        out: list[tuple[str, int]] = []
        for b in self.blocks:
            if out and out[-1][0] == b.name:
                out[-1] = (b.name, out[-1][1] + 1)
            else:
                out.append((b.name, 1))
        return out

    @property
    def covered_atoms(self) -> int:
        return sum(b.end - b.start for b in self.blocks)

    @property
    def new_sources(self) -> list[Path]:
        """Component files the master does not include yet, in order of first frontier appearance."""
        out: list[Path] = []
        for b in self.blocks:
            if not b.from_master and b.source not in out:
                out.append(b.source)
        return out


_DIRECTIVE = __import__("re").compile(r'^\s*#\s*include\s+["<](.+?)[">]')


def _num(tok: str) -> str:
    try:
        return repr(round(float(tok), 6))
    except ValueError:
        return tok


def _block(text: str, name: str) -> Optional[list[str]]:
    """Lines of the ``[ moleculetype ]`` block named ``name`` (until the next moleculetype /
    system section)."""
    span = _block_span(text, name)
    return None if span is None else span[1]


def _block_span(text: str, name: str) -> Optional[tuple[int, list[str]]]:
    """(0-based index of the first line, lines) of the moleculetype block named ``name``."""
    import re
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines) if re.match(r"^\s*\[\s*moleculetype\s*\]", l.split(";", 1)[0], re.I)]
    for k, st in enumerate(starts):
        first = next((l.split(";", 1)[0].split() for l in lines[st + 1:] if l.split(";", 1)[0].strip()), [])
        if first and first[0] == name:
            end = starts[k + 1] if k + 1 < len(starts) else next(
                (i for i in range(st + 1, len(lines))
                 if re.match(r"^\s*\[\s*(system|molecules)\s*\]", lines[i].split(";", 1)[0], re.I)), len(lines))
            return st, lines[st:end]
    return None


def semantic_signature(mt: MoleculeType, _depth: int = 0) -> Optional[tuple]:
    """Everything that defines the molecule's Hamiltonian, from its source file; ``None`` when it
    cannot be established (unreadable source, unresolvable include)."""
    try:
        text = Path(mt.source).read_text(errors="replace")
    except OSError:
        return None
    lines = _block(text, mt.name)
    if lines is None:
        return None
    return _normalize(lines, Path(mt.source).parent, _depth, skip_name=True)


def _normalize(lines: list[str], here: Path, depth: int, skip_name: bool) -> Optional[tuple]:
    out: list[tuple] = []
    section, named = None, not skip_name
    for raw in lines:
        code = raw.split(";", 1)[0].strip()
        if not code:
            continue
        m = _DIRECTIVE.match(code)
        if m:
            target = here / m.group(1)
            if depth > 8 or not target.is_file():
                return None
            inc = _normalize(target.read_text(errors="replace").splitlines(), target.parent, depth + 1, False)
            if inc is None:
                return None
            out.append(("include", inc))
            continue
        if code.startswith("#"):
            out.append(("directive", " ".join(code.split())))
            continue
        if code.startswith("["):
            section = code.strip("[] ").lower()
            out.append(("section", section))
            continue
        tok = code.split()
        if section == "moleculetype" and not named:
            tok, named = ["<name>"] + tok[1:], True
        out.append((section, tuple(_num(t) for t in tok)))
    return tuple(out)


def unresolved_includes(mt: MoleculeType) -> list[dict]:
    """Every ``#include`` reachable from the moleculetype's block — in any preprocessor branch,
    following nested includes — whose target file does not exist (exactly the includes that make
    ``semantic_signature`` unestablishable).  Each record names the missing file and the include
    that references it: ``{include, missing, referenced_by, line}`` (1-based line)."""
    try:
        text = Path(mt.source).read_text(errors="replace")
    except OSError:
        return []
    span = _block_span(text, mt.name)
    if span is None:
        return []
    out: list[dict] = []
    seen: set[Path] = set()

    def walk(lines: list[str], first: int, src: Path, depth: int) -> None:
        for k, raw in enumerate(lines):
            m = _DIRECTIVE.match(raw.split(";", 1)[0].strip())
            if not m:
                continue
            target = src.parent / m.group(1)
            if not target.is_file():
                rec = {"include": m.group(1), "missing": str(target), "referenced_by": str(src),
                       "line": first + k + 1}
                if rec not in out:
                    out.append(rec)
            elif depth < 8 and target.resolve() not in seen:
                seen.add(target.resolve())
                walk(target.read_text(errors="replace").splitlines(), 0, target, depth + 1)

    walk(span[1], span[0], Path(mt.source), 0)
    return out


def missing_include_message(ambs: list[dict], rel=str) -> str:
    """One blocking input error for ambiguities whose equivalence the same unresolved includes
    prevent (e.g. every chain block of a multi-chain protein)."""
    recs: list[dict] = []
    for a in ambs:
        recs += [r for r in a["unresolved_includes"] if r not in recs]
    files = "; ".join(f"{rel(r['missing'])} (#include \"{r['include']}\" at {rel(r['referenced_by'])}:{r['line']})"
                      for r in recs)
    blocks = ", ".join(f"{a['atom']} ({a['resname']})" for a in ambs)
    names = ", ".join(dict.fromkeys(n for a in ambs for n, _ in a["candidates"]))
    return (f"missing input file(s): {files} — topology equivalence of the components [{names}] describing "
            f"the coordinate block(s) at atom {blocks} cannot be established without them; provide the "
            "file(s) (no component is chosen, nothing is guessed)")


def verified_component_pins(res, coordinates_aid: Optional[str]) -> dict[int, Path]:
    """Atom start -> topology file, from the verified sidecar whose output IS the frontier
    coordinates and which records ``result.component_blocks`` (generic producer evidence)."""
    import json
    lin = res.options.lineage
    if lin is None or coordinates_aid is None:
        return {}
    from core.assembly.fingerprint import full_sha
    a = res.discovery.by_id(coordinates_aid)
    sha = full_sha(a.record, a.abspath)
    pins: dict[int, Path] = {}
    for e in lin.verified:
        if e.source != "sidecar" or sha not in e.output_shas:
            continue
        side = Path(e.origin) if Path(e.origin).is_absolute() else res.discovery.root / e.origin
        try:
            blocks = (json.loads(side.read_text()).get("result") or {}).get("component_blocks") or []
        except (OSError, ValueError):
            continue
        from core.provenance import sha256_file
        for b in blocks:
            p = (side.parent / b["topology"]).resolve()
            if sha256_file(p) in e.output_shas:          # the recorded component itself is unchanged
                pins[int(b["start"])] = p
    return pins


def component_candidates(res, master: Optional[ParsedTopology]) -> list[Candidate]:
    """First-class component definitions of a resolution: moleculetypes defined in non-master
    topology files (or force-field library files), minus definitions superseded by verified
    identity-preserving lineage (policy B), minus the master's own definitions."""
    from core.assembly.resolve import current_definitions
    by_path: dict[Path, str] = {}
    for a in res.discovery.artifacts:
        if a.record.status.value != "duplicate":
            by_path.setdefault(Path(a.abspath).resolve(), a.record.id)
    masters = {Path(res.discovery.by_id(aid).abspath).resolve() for aid, t in res.topologies.items() if t.is_master}
    declared = {n for n, _ in master.molecules} if master is not None else set()
    master_files = {Path(f).resolve() for f in master.files_read} if master is not None else set()
    out: list[Candidate] = []
    seen: set[tuple[str, str]] = set()
    for aid, mt in res.library:
        src = Path(mt.source).resolve()
        if src in masters or (src in master_files and mt.name in declared):
            continue
        src_aid = by_path.get(src)
        if aid in res.superseded_components or src_aid in res.superseded_components:
            continue
        if res.record(aid).status.value in ("duplicate", "simulation_product"):
            continue
        if (mt.name, str(src)) in seen:
            continue
        seen.add((mt.name, str(src)))
        out.append(Candidate(mt, src, False, src_aid))
    for n in {c.mt.name for c in out}:              # one name, several files: policy B decides what is current
        same = [c for c in out if c.mt.name == n]
        if len(same) > 1:
            current = set(current_definitions(res, n))
            kept = [c for c in same if c.aid in current]
            if 0 < len(kept) < len(same):
                out = [c for c in out if c.mt.name != n or c in kept]
    return out


def ambiguity_id(aids: list[str]) -> str:
    import hashlib
    return "component_topology:" + hashlib.sha1("|".join(sorted(aids)).encode()).hexdigest()[:10]


def _merge(entries: list[tuple[str, int]]) -> list[tuple[str, int]]:
    out: list[tuple[str, int]] = []
    for n, c in entries:
        if c <= 0:
            continue
        if out and out[-1][0] == n:
            out[-1] = (n, out[-1][1] + c)
        else:
            out.append((n, c))
    return out


def tile_components(view, master: Optional[ParsedTopology], components: list[Candidate],
                    pins: Optional[dict[int, Path]] = None) -> ComponentTiling:
    m = _Matcher(view)
    out = ComponentTiling()
    pins = pins or {}
    sig_cache: dict[int, Optional[tuple]] = {}

    def sig(c: Candidate):
        if id(c) not in sig_cache:
            sig_cache[id(c)] = semantic_signature(c.mt)
        return sig_cache[id(c)]
    master_mts: list[Candidate] = []
    if master is not None:
        for name in dict.fromkeys(n for n, _ in master.molecules):
            mt = master.moleculetype(name)
            if mt is not None:
                master_mts.append(Candidate(mt, Path(mt.source).resolve(), True))
    master_names = {c.mt.name for c in master_mts}
    comps: list[Candidate] = []
    for c in components:
        if c.mt.name in master_names:
            own = next(x for x in master_mts if x.mt.name == c.mt.name)
            if c.source == own.source:
                continue                                        # the master's own definition
            if sig(c) is None or sig(c) != sig(own):
                out.name_conflicts.append(f"{c.mt.name}: {c.source} differs from the master's definition "
                                          f"({own.source})")
            continue
        comps.append(c)
    use: dict[str, int] = {}
    pos = 0
    while pos < m.n:
        hit = [c for c in master_mts if m.matches(c.mt, pos)]
        if not hit:
            hit = [c for c in comps if m.matches(c.mt, pos)]
        if not hit:
            s, e = m.residue_span(pos)
            if out.uncovered and out.uncovered[-1]["atom_range"][1] == s:
                out.uncovered[-1]["atom_range"][1] = e          # one record per contiguous gap
                out.uncovered[-1]["residues"] += 1
            else:
                rec = m.uncovered_record(s, e)
                rec["residues"] = 1
                out.uncovered.append(rec)
            pos = e
            continue
        pinned = [c for c in hit if not c.from_master and pins.get(pos) == c.source]
        if pinned:
            hit = pinned[:1]
            out.relationship_assignments.append({"atom": pos + 1, "chosen": hit[0].mt.name,
                                                 "topology": str(hit[0].source),
                                                 "evidence": "verified_component_relationship"})
        longest = max(c.mt.n_atoms for c in hit)
        hit = [c for c in hit if c.mt.n_atoms == longest]
        if len(hit) > 1:
            names = {c.mt.name for c in hit}
            sigs = {sig(c) for c in hit}
            if None not in sigs and len(sigs) == 1 and len(names) == len(hit):
                hit.sort(key=lambda c: (use.get(c.mt.name, 0), c.mt.name, str(c.source)))
                out.equivalent_choices.append({
                    "atom": pos + 1, "chosen": hit[0].mt.name, "evidence": "equivalent_component_assignment",
                    "candidates": sorted((c.mt.name, c.aid or str(c.source)) for c in hit),
                    "ordering_rule": "least-used first, then moleculetype name, then source path"})
            else:
                trip = sorted((c.mt.name, str(c.source), c.aid or str(c.source)) for c in hit)
                missing: list[dict] = []
                for c in sorted(hit, key=lambda c: str(c.source)):
                    if sig(c) is None:
                        missing += [r for r in unresolved_includes(c.mt) if r not in missing]
                rec = {"atom": pos + 1, "resname": view.resname[pos],
                       "candidates": [(n, s_) for n, s_, _ in trip], "aids": [a for _, _, a in trip],
                       "equivalence": "not established" if None in sigs else "different definitions"}
                if missing:
                    rec["unresolved_includes"] = missing
                out.ambiguous.append(rec)
        c = hit[0]
        use[c.mt.name] = use.get(c.mt.name, 0) + 1
        out.blocks.append(Block(pos, pos + c.mt.n_atoms, c.mt.name, c.source, c.from_master))
        pos += c.mt.n_atoms
    if master is not None:
        declared = _merge(list(master.molecules))
        observed = _merge([(b.name, 1) for b in out.blocks if b.from_master])
        if declared != observed:
            out.master_incoherent = (f"the master declares {declared[:8]} but the coordinates hold "
                                     f"{observed[:8]} of its own moleculetypes")
    return out
