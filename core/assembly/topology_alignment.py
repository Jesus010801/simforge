"""The single rule for topology <-> coordinate consistency.

    moleculetype -> atoms per molecule definition -> [ molecules ] multiplicity
                 -> expected coordinate atom sequence / count

A ``[ molecules ]`` count is a count of *moleculetype instances*, never of
residues: ``DPP 1`` may legitimately be one moleculetype holding 500 lipid
residues.  Consistency is therefore established by walking the coordinate atom
sequence and matching every expected molecule's full atom sequence
(residue name + atom name, truncated to the coordinate format's field width).

Two modes share the same matcher:

* ``align_declared`` — a master ``.top`` declares the sequence; the walk
  reports uncovered coordinate residues (e.g. a coordinate-only ligand) and
  per-block count discrepancies (e.g. a stale ``SOL`` count).
* ``align_inferred`` — no master topology: the coordinate sequence is tiled
  with a library of known moleculetypes (from ITP files), inferring the
  ``[ molecules ]`` table that *would* describe it.

Every validator in the assembly layer must use this module instead of
re-deriving counts from residues.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

from core.assembly.adapters.structure import StructureView
from core.assembly.adapters.topology import MoleculeType, ParsedTopology

#: residue lookahead when a declared molecule does not match at the cursor (None: to the end).
#: Unbounded so a partial master (e.g. membrane only) is recognised behind a protein of any
#: size; skipped residues are still reported as uncovered, never silently absorbed.
_MAX_SKIP_RESIDUES = None


@dataclass
class AlignedBlock:
    moleculetype: str
    declared_count: Optional[int]
    matched_count: int
    atoms_per_molecule: int
    start: int                       # 0-based first coordinate atom
    end: int                         # exclusive
    source: str = ""

    def to_dict(self) -> dict:
        return {"moleculetype": self.moleculetype, "declared_count": self.declared_count,
                "matched_count": self.matched_count, "atoms_per_molecule": self.atoms_per_molecule,
                "atom_range": [self.start + 1, self.end], "source": self.source}


@dataclass
class AlignmentResult:
    mode: str                                        # "declared" | "inferred"
    coordinate_atoms: int
    expected_atoms: Optional[int] = None
    status: str = "unresolved"                       # consistent | partial | count_mismatch | sequence_mismatch | unresolved
    blocks: list[AlignedBlock] = field(default_factory=list)
    uncovered: list[dict] = field(default_factory=list)
    count_discrepancies: list[dict] = field(default_factory=list)
    missing_moleculetypes: list[str] = field(default_factory=list)
    equivalent_choices: list[dict] = field(default_factory=list)
    detail: str = ""

    @property
    def covered_atoms(self) -> int:
        return sum(b.end - b.start for b in self.blocks)

    @property
    def consistent(self) -> bool:
        return self.status == "consistent"

    def block_for_atom(self, idx: int) -> Optional[AlignedBlock]:
        for b in self.blocks:
            if b.start <= idx < b.end:
                return b
        return None

    def to_dict(self) -> dict:
        return {"mode": self.mode, "status": self.status, "coordinate_atoms": self.coordinate_atoms,
                "expected_atoms": self.expected_atoms, "covered_atoms": self.covered_atoms,
                "blocks": [b.to_dict() for b in self.blocks], "uncovered_residues": self.uncovered,
                "count_discrepancies": self.count_discrepancies,
                "missing_moleculetypes": self.missing_moleculetypes,
                "equivalent_choices": self.equivalent_choices, "detail": self.detail}


def _width(view: StructureView) -> tuple[int, int]:
    """(residue-name width, atom-name width) of the coordinate format."""
    return (4, 4) if view.format == "pdb" else (5, 5)


class _Matcher:
    def __init__(self, view: StructureView):
        self.view = view
        rw, aw = _width(view)
        self.rw, self.aw = rw, aw
        self.res = [r[:rw] for r in view.resname]
        self.names = [a[:aw] for a in view.atomname]
        self.n = view.n_atoms
        residues = view.residues()
        self.residue_end = {r.start: r.end for r in residues}
        self.residue_at = {r.start: r for r in residues}
        self._sig_cache: dict[int, tuple[list[str], list[str]]] = {}

    def _sig(self, mt: MoleculeType) -> tuple[list[str], list[str]]:
        key = id(mt)
        if key not in self._sig_cache:
            self._sig_cache[key] = ([a.resname[:self.rw] for a in mt.atoms],
                                    [a.name[:self.aw] for a in mt.atoms])
        return self._sig_cache[key]

    def matches(self, mt: MoleculeType, pos: int) -> bool:
        n = mt.n_atoms
        if n == 0 or pos + n > self.n:
            return False
        rs, ns = self._sig(mt)
        if self.res[pos] != rs[0] or self.names[pos] != ns[0]:          # cheap reject before slicing
            return False
        return self.res[pos:pos + n] == rs and self.names[pos:pos + n] == ns

    def residue_span(self, pos: int) -> tuple[int, int]:
        end = self.residue_end.get(pos)
        if end is None:                               # mid-residue cursor: advance one atom
            return pos, pos + 1
        return pos, end

    def uncovered_record(self, start: int, end: int) -> dict:
        r = self.residue_at.get(start)
        return {"resname": self.view.resname[start], "resnum": self.view.resnum[start],
                "atom_range": [start + 1, end], "n_atoms": end - start,
                "residue_index": r.index if r else None}


def expected_atom_count(topo: ParsedTopology) -> tuple[Optional[int], list[str]]:
    total = 0
    missing: list[str] = []
    for name, count in topo.molecules:
        mt = topo.moleculetype(name)
        if mt is None:
            missing.append(name)
            continue
        total += mt.n_atoms * count
    return (None if missing else total), sorted(set(missing))


def align_declared(topo: ParsedTopology, view: StructureView) -> AlignmentResult:
    res = AlignmentResult(mode="declared", coordinate_atoms=view.n_atoms)
    expected, missing = expected_atom_count(topo)
    res.expected_atoms = expected
    res.missing_moleculetypes = missing
    if missing:
        res.status = "unresolved"
        res.detail = f"[ molecules ] references undefined moleculetype(s) {missing}"
        return res
    if not topo.molecules:
        res.detail = "no [ molecules ] section"
        return res

    m = _Matcher(view)
    pos = 0
    all_blocks: list[AlignedBlock] = []
    prev_block: Optional[AlignedBlock] = None
    prev_mt: Optional[MoleculeType] = None
    for name, count in topo.molecules:
        mt = topo.moleculetype(name)
        block = AlignedBlock(name, count, 0, mt.n_atoms, pos, pos, mt.source)
        all_blocks.append(block)
        k = 0
        while k < count and pos < m.n:
            if m.matches(mt, pos):
                pos += mt.n_atoms
                k += 1
                continue
            # overflow of the previous block (coordinates hold more of it than declared)
            if k == 0 and prev_mt is not None and prev_block.end == pos and m.matches(prev_mt, pos):
                prev_block.matched_count += 1
                pos += prev_mt.n_atoms
                prev_block.end = pos
                block.start = pos
                continue
            # skip uncovered whole residues (bounded lookahead), only before the block starts
            probe = pos
            skipped: list[tuple[int, int]] = []
            found = False
            if k == 0:
                for _ in range(_MAX_SKIP_RESIDUES if _MAX_SKIP_RESIDUES is not None else m.n):
                    s_, e_ = m.residue_span(probe)
                    skipped.append((s_, e_))
                    probe = e_
                    if probe >= m.n:
                        break
                    if m.matches(mt, probe):
                        found = True
                        break
            if found:
                for s_, e_ in skipped:
                    res.uncovered.append(m.uncovered_record(s_, e_))
                pos = probe
                block.start = pos
                continue
            break                      # block ends short; continue with the next declared block
        block.matched_count = k
        block.end = pos
        if k:
            prev_block, prev_mt = block, mt
    # trailing overflow of the last matched block
    while prev_mt is not None and pos < m.n and prev_block.end == pos and m.matches(prev_mt, pos):
        prev_block.matched_count += 1
        pos += prev_mt.n_atoms
        prev_block.end = pos
    res.blocks = [b for b in all_blocks if b.matched_count]
    res.count_discrepancies = [
        {"moleculetype": b.moleculetype, "declared": b.declared_count, "observed": b.matched_count}
        for b in all_blocks if b.declared_count != b.matched_count]
    while pos < m.n:
        s_, e_ = m.residue_span(pos)
        res.uncovered.append(m.uncovered_record(s_, e_))
        pos = e_
        if len(res.uncovered) > 200:
            res.detail = "more than 200 uncovered residues; truncated"
            break

    if not res.uncovered and not res.count_discrepancies:
        res.status = "consistent"
    elif res.count_discrepancies and not res.uncovered:
        res.status = "count_mismatch"
    elif res.count_discrepancies:
        res.status = "sequence_mismatch"
    else:
        res.status = "partial"
    if not res.detail:
        res.detail = (f"{res.covered_atoms}/{view.n_atoms} coordinate atoms covered by "
                      f"{len(res.blocks)} [ molecules ] block(s)")
    return res


def equivalence_key(mt: MoleculeType) -> tuple:
    return tuple((a.resname, a.name, a.atype, round(a.charge, 5)) for a in mt.atoms)


def align_inferred(library: list[MoleculeType], view: StructureView) -> AlignmentResult:
    """Tile the coordinate sequence with library moleculetypes (deterministic)."""
    res = AlignmentResult(mode="inferred", coordinate_atoms=view.n_atoms)
    m = _Matcher(view)
    by_first: dict[tuple[str, str], list[MoleculeType]] = {}
    for mt in sorted(library, key=lambda x: (-x.n_atoms, x.name, x.source)):
        if not mt.atoms:
            continue
        rs, ns = m._sig(mt)
        by_first.setdefault((rs[0], ns[0]), []).append(mt)
    use_count: dict[str, int] = {}
    pos = 0
    current: Optional[AlignedBlock] = None
    while pos < m.n:
        cands = [mt for mt in by_first.get((m.res[pos], m.names[pos]), []) if m.matches(mt, pos)]
        if not cands:
            s, e = m.residue_span(pos)
            res.uncovered.append(m.uncovered_record(s, e))
            pos = e
            current = None
            continue
        longest = max(c.n_atoms for c in cands)
        cands = [c for c in cands if c.n_atoms == longest]
        if len(cands) > 1:
            keys = {equivalence_key(c) for c in cands}
            # Equivalent definitions (e.g. identical homo-oligomer chains A..E):
            # consume them in name order so each definition is used once first.
            cands.sort(key=lambda c: (use_count.get(c.name, 0), c.name, c.source))
            res.equivalent_choices.append({
                "atom": pos + 1, "candidates": sorted({c.name for c in cands}),
                "chosen": cands[0].name, "parameter_equivalent": len(keys) == 1})
        mt = cands[0]
        use_count[mt.name] = use_count.get(mt.name, 0) + 1
        if current is not None and current.moleculetype == mt.name and current.end == pos:
            current.matched_count += 1
            current.end = pos + mt.n_atoms
        else:
            current = AlignedBlock(mt.name, None, 1, mt.n_atoms, pos, pos + mt.n_atoms, mt.source)
            res.blocks.append(current)
        pos += mt.n_atoms
    res.expected_atoms = res.covered_atoms
    res.status = "consistent" if not res.uncovered else "partial"
    res.detail = (f"{res.covered_atoms}/{view.n_atoms} coordinate atoms tiled by known "
                  f"moleculetypes; {len(res.uncovered)} uncovered residue(s)")
    # compress equivalent-choice records (one per distinct candidate set)
    seen: dict[tuple, dict] = {}
    for rec in res.equivalent_choices:
        key = tuple(rec["candidates"])
        if key in seen:
            seen[key]["occurrences"] += 1
        else:
            seen[key] = dict(rec, occurrences=1)
    res.equivalent_choices = list(seen.values())
    return res


def net_charge(topo: ParsedTopology, blocks: list[AlignedBlock],
               library: Optional[dict[str, MoleculeType]] = None) -> Optional[float]:
    total = 0.0
    for b in blocks:
        mt = topo.moleculetype(b.moleculetype) if topo is not None else None
        if mt is None and library is not None:
            mt = library.get(b.moleculetype)
        if mt is None:
            return None
        total += mt.total_charge * b.matched_count
    return total
