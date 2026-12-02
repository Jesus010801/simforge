"""Artifact resolution: parse, classify, relate, and choose the active frontier.

Frontier rule — the most scientifically advanced *coherent* state wins:

1. Coordinate sets produced by ``mdrun`` (identified from the log's own
   ``Command line:``) are simulation products, never assembly frontiers; their
   presence is evidence that a simulation has started.
2. Remaining coordinate sets are ranked by assembly level
   (fragment < multi-component solute < solvated < solvated+ions), then by
   topology consistency, then by ligand completeness (parameterized geometry
   with hydrogens beats coordinate-only poses).  File names and dates are
   never used.
3. Small-molecule-only coordinates never become the frontier when a larger
   scaffold exists; they are component sources (e.g. a parameterized geometry).
4. Among equally ranked candidates, a *verified* lineage descendant (validated
   provenance sidecar, or the journal fallback, whose recorded output hashes
   still match the files) supersedes its ancestor.
5. Two distinct, equally ranked candidates not ordered by verified lineage are
   a ``Decision`` — not a guess.

Older candidates are kept and labelled ``superseded`` with the reason.
"""
from __future__ import annotations

import re
import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from analysis.campaign.models import ComponentType
from analysis.campaign.structure.entities import LIGAND_MIN_HEAVY_ATOMS
from core.assembly.adapters.forcefield import ForceFieldView, read_forcefield
from core.assembly.adapters.sniff import RECOGNIZED_NOT_ADAPTED
from core.assembly.adapters.structure import StructureView, read_structure
from core.assembly.adapters.topology import MoleculeType, ParsedTopology, atom_mass, parse_topology
from core.assembly.chemistry import element_from_mass, graph_from_coordinates, graph_from_topology, stretched_bonds
from core.assembly.classify import (
    Composition, SmallMolecule, assembly_level, classify_structure, classify_topology_file, compose, generic_name,
    moleculetype_kind,
)
from core.assembly.discovery import DiscoveredArtifact, Discovery
from core.assembly.ligand_identity import (
    DEFAULT_FIT_THRESHOLD_NM, DEFAULT_POSE_TRANSFER_THRESHOLD_NM, MappingReport, match_ligand,
)
from core.assembly.models import (
    ArtifactStatus, Classification, Decision, DecisionOption, Evidence, FrontierChoice,
    Relationship, Strength, Tier, tier_rank,
)
from core.assembly.topology_alignment import (
    AlignmentResult, equivalence_key, align_declared, align_inferred, expected_atom_count,
)

_AUX_ROLES = {"tpr": "run_input", "cpt": "checkpoint", "edr": "energy_file", "trr": "trajectory",
              "xtc": "trajectory", "mdp": "md_parameters", "ndx": "index_groups",
              "json": "report", "yaml": "report", "gmx_log": "gromacs_log"}
_ATOMS_RE = re.compile(r"There are:\s+(\d+)\s+Atoms")
_MDRUN_OUT_FLAGS = {"-c": ".gro", "-o": ".trr", "-x": ".xtc", "-e": ".edr", "-g": ".log", "-cpo": ".cpt"}


@dataclass
class ResolverOptions:
    allow_order_mapping: bool = False
    fit_threshold_nm: float = DEFAULT_FIT_THRESHOLD_NM
    pose_transfer_threshold_nm: float = DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    decisions: dict[str, str] = field(default_factory=dict)
    data_dir: Optional[Path] = None
    lineage: Optional[object] = None            # core.assembly.lineage.Lineage
    #: ligand identity the target requests explicitly (target.ligand.moleculetype_name)
    requested_ligand: Optional[str] = None
    #: force field the target names (target.forcefield / protein_topology.forcefield); used only
    #: as the atomtype reference when neither a master topology nor a project force field exists
    target_forcefield: Optional[str] = None


@dataclass
class LigandResolution:
    molecule: SmallMolecule
    covered: bool
    covering_moleculetype: Optional[str] = None
    accepted: Optional[str] = None                 # relationship id
    accepted_moleculetype: Optional[MoleculeType] = None
    accepted_artifact: Optional[str] = None
    reports: dict[str, MappingReport] = field(default_factory=dict)
    decision: Optional[str] = None


@dataclass
class Resolution:
    discovery: Discovery
    options: ResolverOptions
    views: dict[str, StructureView] = field(default_factory=dict)
    comps: dict[str, Composition] = field(default_factory=dict)
    topologies: dict[str, ParsedTopology] = field(default_factory=dict)
    forcefields: dict[str, ForceFieldView] = field(default_factory=dict)
    library: list[tuple[str, MoleculeType]] = field(default_factory=list)     # (artifact id, mt)
    alignments: dict[tuple[str, str], AlignmentResult] = field(default_factory=dict)
    mdrun_logs: list[dict] = field(default_factory=list)
    frontier: FrontierChoice = field(default_factory=FrontierChoice)
    frontier_alignment: Optional[AlignmentResult] = None
    simulation_evidence: list[Evidence] = field(default_factory=list)
    relationships: list[Relationship] = field(default_factory=list)
    decisions: list[Decision] = field(default_factory=list)
    ligands: list[LigandResolution] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    #: blocking input errors (a file the inputs reference does not exist); never a Decision
    input_errors: list[str] = field(default_factory=list)
    #: component artifact id -> companion artifact id (e.g. ligand ITP -> its atomtypes ITP),
    #: proven by the outputs of one verified provenance sidecar — never by file names
    companions: dict[str, str] = field(default_factory=dict)
    #: superseded component artifact id -> reason (identity-preserving verified lineage)
    superseded_components: dict[str, str] = field(default_factory=dict)
    #: the installed GROMACS force field the target names (atomtypes only), loaded when the
    #: project has no force-field directory of its own; see ``system_forcefield``
    installed_forcefield: Optional[ForceFieldView] = None

    def record(self, aid: str):
        return self.discovery.by_id(aid).record

    @property
    def frontier_view(self) -> Optional[StructureView]:
        return self.views.get(self.frontier.coordinates) if self.frontier.coordinates else None

    @property
    def frontier_comp(self) -> Optional[Composition]:
        return self.comps.get(self.frontier.coordinates) if self.frontier.coordinates else None

    @property
    def frontier_topology(self) -> Optional[ParsedTopology]:
        return self.topologies.get(self.frontier.topology) if self.frontier.topology else None

    def decision(self, did: str) -> Optional[Decision]:
        for d in self.decisions:
            if d.id == did:
                return d
        return None


def _active(a: DiscoveredArtifact) -> bool:
    return a.record.status not in (ArtifactStatus.DUPLICATE,) and not a.record.summary.get("gromacs_backup")


# ═══════════════════════════════════════════════════════════════════════════════
# 1. parse + classify every artifact
# ═══════════════════════════════════════════════════════════════════════════════

def _parse_all(res: Resolution) -> None:
    root = res.discovery.root
    data_dir = res.options.data_dir
    for a in res.discovery.artifacts:
        rec = a.record
        if not _active(a):
            continue
        fmt = rec.format
        try:
            if fmt in ("gro", "pdb"):
                view = read_structure(a.abspath, fmt)
                comp = compose(view, res.options.requested_ligand)
                res.views[rec.id], res.comps[rec.id] = view, comp
                rec.role = classify_structure(view, comp)
                rec.summary.update(comp.to_dict())
                rec.summary["title"] = view.title
                rec.summary["box"] = view.box
                rec.summary["has_velocities"] = view.has_velocities
                if fmt == "pdb":
                    rec.summary["altloc_atoms"] = sum(1 for a in view.altloc if a)
                    rec.summary["models"] = view.n_models
                    rec.warnings.extend(w for w in view.warnings if "altloc" in w or "MODEL" in w)
            elif fmt in ("top", "itp"):
                # generated topologies must resolve their includes on their own (no
                # project-root fallback): they may never work only by location accident
                topo = parse_topology(a.abspath, project_root=None if a.in_workspace else root,
                                      data_dir=data_dir)
                res.topologies[rec.id] = topo
                rec.role = classify_topology_file(topo)
                rec.summary.update({
                    "moleculetypes": [{"name": m.name, "atoms": m.n_atoms, "kind": moleculetype_kind(m),
                                       "charge": round(m.total_charge, 4)}
                                      for m in topo.moleculetypes if Path(m.source) == a.abspath.resolve()],
                    "molecules": [list(x) for x in topo.molecules],
                    "missing_includes": topo.missing_includes,
                    "inline_atomtypes": len(topo.inline_atomtypes),
                    "forcefield_dirs": [str(Path(p).relative_to(root)) if Path(p).is_relative_to(root) else p
                                        for p in topo.forcefield_dirs],
                })
                rec.warnings.extend(topo.warnings[:5])
            elif fmt == "ff_dir":
                ff = read_forcefield(a.abspath, data_dir=data_dir)
                res.forcefields[rec.id] = ff
                rec.role = Classification.from_evidence("forcefield", rec.format_classification.evidence)
                rec.summary.update({"atomtypes": len(ff.atomtypes),
                                    "moleculetypes": sorted({m.name for m in ff.moleculetypes})[:40]})
                rec.status = ArtifactStatus.COMPONENT_SOURCE
                rec.status_reason = "force-field directory"
            elif fmt in RECOGNIZED_NOT_ADAPTED:
                rec.status = ArtifactStatus.NOT_ADAPTED
                rec.status_reason = f"{fmt} recognized from content; adapter not available in S1"
                rec.role = Classification.from_evidence("recognized_not_adapted", rec.format_classification.evidence)
            elif fmt == "gmx_log":
                info = _parse_log(a.abspath)
                rec.summary.update(info)
                rec.role = Classification.from_evidence(
                    "mdrun_log" if info.get("program") == "mdrun" else "gromacs_log",
                    rec.format_classification.evidence)
                if info.get("program") == "mdrun":
                    res.mdrun_logs.append(dict(info, artifact=rec.id, path=rec.path))
            elif fmt == "xtc":
                rec.summary["natoms"] = _xtc_natoms(a.abspath)
                rec.role = Classification.from_evidence("trajectory", rec.format_classification.evidence)
            elif fmt in _AUX_ROLES:
                rec.role = Classification.from_evidence(_AUX_ROLES[fmt], rec.format_classification.evidence)
            else:
                rec.status = ArtifactStatus.UNRECOGNIZED
                rec.status_reason = "no known content signature"
        except Exception as exc:          # a broken file must never abort discovery
            rec.status = ArtifactStatus.UNRESOLVED
            rec.status_reason = f"adapter failed: {exc}"
            rec.warnings.append(str(exc))


def _installed_forcefield(res: Resolution) -> None:
    """No project force-field directory: the installed GROMACS force field the target names (if it
    exists in the library) is the system's atomtype context — read once, atomtypes only."""
    name = res.options.target_forcefield
    data = res.options.data_dir
    if res.forcefields or not name or data is None:
        return
    d = Path(data) / f"{name.removesuffix('.ff')}.ff"
    if (d / "forcefield.itp").is_file():
        res.installed_forcefield = read_forcefield(d, data_dir=data, with_molecules=False)


def system_forcefield(res: Resolution):
    """(force-field directory, atomtypes, evidence) of the system, or (None, None, why).

    Precedence: the frontier master's single force field; else the single project force-field
    directory; else (neither exists) the installed force field the target names."""
    topo = res.frontier_topology
    if topo is not None:
        if len(topo.forcefield_dirs) == 1:
            return Path(topo.forcefield_dirs[0]), topo.atomtypes, f"the frontier master ({res.record(res.frontier.topology).path})"
        return None, None, f"the frontier master uses {len(topo.forcefield_dirs)} force-field contexts"
    if len(res.forcefields) == 1:
        aid, ff = next(iter(res.forcefields.items()))
        return Path(ff.path), ff.atomtypes, f"the project force field {res.record(aid).path}"
    if not res.forcefields and res.installed_forcefield is not None:
        ff = res.installed_forcefield
        return Path(ff.path), ff.atomtypes, f"the installed GROMACS force field {ff.name} named by the assembly target"
    return None, None, (f"{len(res.forcefields)} force-field directories found; cannot tell which one the system "
                        "uses" if res.forcefields else "no master topology, no project force field and no installed "
                        "force field named by the assembly target")


def _parse_log(path: Path) -> dict:
    with path.open("rb") as fh:
        text = fh.read(512 * 1024).decode("utf-8", errors="replace")
    info: dict = {}
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == "Command line:" and i + 1 < len(lines):
            cmd = lines[i + 1].split()
            info["command_line"] = " ".join(cmd)
            if len(cmd) >= 2:
                info["program"] = cmd[1] if cmd[0].endswith("gmx") or cmd[0].startswith("gmx") else cmd[0]
            info["options"] = cmd[2:]
            break
    m = _ATOMS_RE.search(text)
    if m:
        info["natoms"] = int(m.group(1))
    opts = info.get("options", [])
    outputs, inputs = [], []
    deffnm = None
    for k, tok in enumerate(opts):
        nxt = opts[k + 1] if k + 1 < len(opts) else None
        if tok == "-deffnm" and nxt:
            deffnm = nxt
        elif tok in _MDRUN_OUT_FLAGS and nxt:
            outputs.append(nxt)
        elif tok == "-s" and nxt:
            inputs.append(nxt)
    if deffnm:
        outputs += [deffnm + ext for ext in (".gro", ".trr", ".xtc", ".edr", ".log", ".cpt")]
        if not inputs:
            inputs.append(deffnm + ".tpr")
    info["outputs"] = sorted(set(outputs))
    info["inputs"] = sorted(set(inputs))
    return info


def _xtc_natoms(path: Path) -> Optional[int]:
    with path.open("rb") as fh:
        head = fh.read(8)
    if len(head) < 8:
        return None
    return struct.unpack(">i", head[4:8])[0]


# ═══════════════════════════════════════════════════════════════════════════════
# 2. moleculetype library
# ═══════════════════════════════════════════════════════════════════════════════

def _build_library(res: Resolution) -> None:
    seen: set[tuple] = set()
    for a in sorted(res.discovery.artifacts, key=lambda x: x.record.id):
        topo = res.topologies.get(a.record.id)
        if topo is None:
            continue
        for mt in topo.moleculetypes:
            key = (mt.name, mt.source, equivalence_key(mt))
            if key in seen:
                continue
            seen.add(key)
            res.library.append((a.record.id, mt))
    for aid, ff in sorted(res.forcefields.items()):
        for mt in ff.moleculetypes:
            key = (mt.name, mt.source, equivalence_key(mt))
            if key not in seen:
                seen.add(key)
                res.library.append((aid, mt))


# ═══════════════════════════════════════════════════════════════════════════════
# 3. simulation products
# ═══════════════════════════════════════════════════════════════════════════════

def _mark_simulation_products(res: Resolution) -> None:
    by_path = {a.record.path: a for a in res.discovery.artifacts}
    for log in sorted(res.mdrun_logs, key=lambda x: x["path"]):
        for out in log.get("outputs", []) + log.get("inputs", []):
            a = by_path.get(Path(out).name)
            if a is None or a.record.status == ArtifactStatus.DUPLICATE:
                continue
            a.record.status = ArtifactStatus.SIMULATION_PRODUCT
            a.record.status_reason = (f"named by mdrun in {log['path']} "
                                      f"(Command line: {log.get('command_line', '')})")


# ═══════════════════════════════════════════════════════════════════════════════
# 4. frontier
# ═══════════════════════════════════════════════════════════════════════════════

def _master_tops(res: Resolution) -> list[str]:
    return sorted(aid for aid, t in res.topologies.items()
                  if t.is_master and _active(res.discovery.by_id(aid)))


def _align_with_masters(res: Resolution, cid: str, *, allow_partial: bool) -> list[tuple[str, AlignmentResult]]:
    view = res.views[cid]
    out = []
    for tid in _master_tops(res):
        topo = res.topologies[tid]
        key = (cid, tid)
        if key not in res.alignments:
            expected, missing = expected_atom_count(topo)
            if expected is None:
                res.alignments[key] = align_declared(topo, view)       # records unresolved
            elif expected == view.n_atoms or allow_partial:
                res.alignments[key] = align_declared(topo, view)
            else:
                continue
        out.append((tid, res.alignments[key]))
    return out


def _ligand_completeness(comp: Composition) -> float:
    ligs = [s for s in comp.small_molecules if s.kind in ("ligand", "cofactor")]
    if not ligs:
        return 1.0
    return sum(1 for s in ligs if s.hydrogens > 0) / len(ligs)


def _score(res: Resolution, cid: str) -> tuple:
    comp = res.comps[cid]
    consistent = any(a.consistent for _, a in _align_with_masters(res, cid, allow_partial=False))
    solute_kinds = [k for k in comp.kinds() if k not in ("water", "ions", "other")]
    scaffold = any(k in solute_kinds for k in ("protein", "nucleic_acid", "membrane"))
    return (comp.level, int(scaffold), int(consistent), round(_ligand_completeness(comp), 3),
            len(solute_kinds))


def _select_frontier(res: Resolution) -> None:
    candidates = [aid for aid in sorted(res.views)
                  if res.record(aid).status not in (ArtifactStatus.SIMULATION_PRODUCT,
                                                    ArtifactStatus.DUPLICATE)]
    fr = res.frontier
    if not candidates:
        fr.reasons.append("no coordinate artifacts available")
        return
    scored = sorted(((_score(res, c), c) for c in candidates), key=lambda t: (t[0], t[1]), reverse=True)
    best_score, best = scored[0]
    ties = [c for s, c in scored if s == best_score and c != best]
    lineage_superseded: dict[str, str] = {}
    if ties and res.options.lineage is not None:
        group = [best] + ties
        remaining = _lineage_order(res, group, lineage_superseded)
        best, ties = remaining[0], remaining[1:]
    if ties:
        did = "frontier_coordinates"
        options = [DecisionOption(key=c, label=res.record(c).path, evidence=[Evidence(
            kind="rank", detail=f"rank {best_score}", strength=Strength.WEAK)]) for c in [best] + ties]
        chosen = res.options.decisions.get(did)
        dec = Decision(id=did, question="Several distinct coordinate sets are equally advanced; "
                       "which one is the active system?",
                       context="They have the same assembly level, topology consistency and ligand "
                               "completeness but different content.",
                       options=sorted(options, key=lambda o: o.label))
        if chosen in [best] + ties:
            dec.resolved_key, dec.resolved_by = chosen, "user"
            best = chosen
        res.decisions.append(dec)
    level_names = {0: "fragment", 1: "multi-component solute", 2: "solvated", 3: "solvated + ions"}
    comp = res.comps[best]
    fr.coordinates = best
    fr.reasons.append(f"{res.record(best).path}: assembly level {comp.level} "
                      f"({level_names[comp.level]}), rank {best_score} = (level, scaffold, "
                      "topology-consistent, ligand completeness, solute kinds)")
    for s, c in scored:
        if c == best:
            continue
        rec = res.record(c)
        ccomp = res.comps[c]
        if s[1] == 0 and ccomp.small_molecules and not any(
                k in ccomp.kinds() for k in ("protein", "nucleic_acid", "membrane")):
            rec.status = ArtifactStatus.COMPONENT_SOURCE
            rec.status_reason = "small-molecule coordinates (component source, not a system frontier)"
            continue
        why = [f"rank {s} < frontier rank {best_score}"]
        if c in lineage_superseded:
            why = [lineage_superseded[c]]
        elif ccomp.level < comp.level:
            why = [f"assembly level {ccomp.level} ({level_names[ccomp.level]}) < frontier level "
                   f"{comp.level} ({level_names[comp.level]})"]
        elif s[3] < best_score[3]:
            why = ["ligand coordinates less complete than the frontier (coordinate-only pose)"]
        elif s[2] < best_score[2]:
            why = ["not consistent with any master topology, unlike the frontier"]
        if c not in lineage_superseded and res.options.lineage is not None:
            chain = res.options.lineage.path_between(_sha(res, c), _sha(res, best))
            if chain:                    # e.g. a source PDB and the coordinates generated from it
                why.append(f"verified lineage ancestor of {res.record(best).path} via "
                           + " -> ".join(f"{e.operation} [{e.source}: {e.origin}]" for e in chain))
        rec.status = ArtifactStatus.SUPERSEDED
        rec.status_reason = "; ".join(why)
        fr.superseded.append({"artifact": c, "path": rec.path, "reason": rec.status_reason})
    res.record(best).status = ArtifactStatus.ACTIVE
    res.record(best).status_reason = "active frontier coordinates"
    for a in res.discovery.artifacts:
        if a.record.status == ArtifactStatus.SIMULATION_PRODUCT:
            fr.run_products.append({"artifact": a.record.id, "path": a.record.path,
                                    "reason": a.record.status_reason})


def _sha(res: Resolution, aid: str) -> str:
    from core.assembly.fingerprint import full_sha
    a = res.discovery.by_id(aid)
    return full_sha(a.record, a.abspath)


def _lineage_order(res: Resolution, group: list[str], superseded: dict[str, str]) -> list[str]:
    """Drop every candidate that is a verified lineage ancestor of another candidate."""
    lin = res.options.lineage
    shas = {c: _sha(res, c) for c in group}
    keep = []
    for c in group:
        chain_to = None
        for d in group:
            if d == c or shas[d] == shas[c]:
                continue
            chain = lin.path_between(shas[c], shas[d])
            if chain:
                chain_to = (d, chain)
                break
        if chain_to is None:
            keep.append(c)
        else:
            d, chain = chain_to
            superseded[c] = (f"verified lineage ancestor of {res.record(d).path} via "
                             + " -> ".join(f"{e.operation} [{e.source}: {e.origin}]" for e in chain))
    if not keep:                                 # cyclic provenance: never guess
        superseded.clear()
        return group
    if len(keep) == 1 and superseded:
        res.frontier.reasons.append(f"{res.record(keep[0]).path}: verified lineage descendant of "
                                    + ", ".join(res.record(c).path for c in sorted(superseded)))
    return keep


def _select_topology(res: Resolution) -> None:
    cid = res.frontier.coordinates
    if cid is None:
        return
    view = res.views[cid]
    aligned = _align_with_masters(res, cid, allow_partial=True)
    consistent = [(t, a) for t, a in aligned if a.consistent]
    if consistent:
        groups: dict[tuple, list[str]] = {}
        for tid, _ in consistent:
            topo = res.topologies[tid]
            sig = (tuple(topo.molecules),
                   tuple(equivalence_key(topo.moleculetype(n)) for n, _ in topo.molecules),
                   tuple(sorted((k, v.params) for k, v in topo.atomtypes.items())))
            groups.setdefault(sig, []).append(tid)
        produced = _lineage_topology(res, cid, [t for t, _ in consistent]) if len(groups) > 1 else None
        if produced is not None:
            tid = produced
            res.frontier.reasons.append(f"{res.record(produced).path}: produced together with the frontier "
                                        "coordinates by one verified operation (provenance lineage)")
        elif len(groups) > 1:
            did = "frontier_topology"
            ids = sorted(t for t, _ in consistent)
            dec = Decision(id=did, question="Several non-equivalent master topologies describe the "
                           "frontier coordinates; which one is authoritative?",
                           context="They cover the same atom sequence but differ in parameters/atomtypes.",
                           options=[DecisionOption(key=t, label=res.record(t).path) for t in ids])
            chosen = res.options.decisions.get(did)
            if chosen in ids:
                dec.resolved_key, dec.resolved_by = chosen, "user"
            res.decisions.append(dec)
            tid = chosen if chosen in ids else ids[0]
        else:
            members = sorted(next(iter(groups.values())))
            tid = members[0]
            desc = _verified_descendant(res, members)
            if desc is not None:
                # e.g. a master extended with the target's water / ion definitions: it describes the
                # same molecules and is the verified descendant of the others — it supersedes them
                tid = desc
                res.frontier.reasons.append(f"{len(members)} equivalent master topologies; using "
                                            f"{res.record(tid).path}, the verified lineage descendant of the others")
            elif len(members) > 1:
                res.frontier.reasons.append(
                    f"{len(members)} equivalent master topologies; using {res.record(tid).path}")
        res.frontier.topology = tid
        res.frontier_alignment = dict(consistent)[tid]
        res.frontier.reasons.append(f"{res.record(tid).path}: [ molecules ] reproduces the full "
                                    f"coordinate atom sequence ({view.n_atoms} atoms)")
    else:
        # best partial master topology (only uncovered residues or solvent/ion count drift)
        usable = [(t, a) for t, a in aligned if a.status in ("partial", "count_mismatch")]
        if usable:
            tid, al = max(usable, key=lambda ta: (ta[1].covered_atoms, ta[0]))
            groups: dict[tuple, list[str]] = {}
            for t, _ in usable:
                topo = res.topologies[t]
                groups.setdefault((tuple(topo.molecules), tuple(
                    equivalence_key(topo.moleculetype(n)) for n, _ in topo.molecules if topo.moleculetype(n))),
                    []).append(t)
            if len(groups) > 1:
                # several partial masters describe different subsets / parameters: which one owns
                # the system topology is not decidable from coverage size alone
                produced = _lineage_topology(res, cid, [t for t, _ in usable])
                ids = sorted(t for t, _ in usable)
                did = "frontier_topology"
                chosen = res.options.decisions.get(did)
                if produced is not None:
                    tid = produced
                else:
                    dec = Decision(id=did, question="Several partial master topologies describe different parts "
                                   "of the frontier; which one is the system master?",
                                   context="Each leaves different residues uncovered or declares different "
                                           "molecules; coverage size alone does not establish ownership.",
                                   options=[DecisionOption(key=t, label=res.record(t).path) for t in ids])
                    if chosen in ids:
                        dec.resolved_key, dec.resolved_by = chosen, "user"
                        tid = chosen
                    res.decisions.append(dec)
                al = dict(usable)[tid]
            res.frontier.topology = tid
            res.frontier_alignment = al
            res.frontier.reasons.append(f"{res.record(tid).path}: master topology covers "
                                        f"{al.covered_atoms}/{view.n_atoms} atoms ({al.status})")
        else:
            lib = [mt for _, mt in res.library]
            res.frontier_alignment = align_inferred(lib, view)
            res.alignments[(cid, "inferred")] = res.frontier_alignment
            res.frontier.reasons.append("no master topology reproduces the frontier; coverage inferred "
                                        f"from known moleculetypes: {res.frontier_alignment.detail}")
    for tid in _master_tops(res):
        rec = res.record(tid)
        if tid == res.frontier.topology:
            rec.status, rec.status_reason = ArtifactStatus.ACTIVE, "active master topology"
        elif rec.status == ArtifactStatus.UNRESOLVED:
            al = res.alignments.get((cid, tid))
            rec.status = ArtifactStatus.SUPERSEDED
            rec.status_reason = ("master topology does not reproduce the frontier coordinates"
                                 + (f" ({al.status}: {al.detail})" if al else " (atom count differs)"))
            if res.frontier.topology is not None and res.options.lineage is not None:
                chain = res.options.lineage.path_between(_sha(res, tid), _sha(res, res.frontier.topology))
                if chain:                # e.g. a partial master and the complete master assembled from it
                    rec.status_reason += (f"; verified lineage ancestor of {res.record(res.frontier.topology).path}"
                                          " via " + " -> ".join(f"{e.operation} [{e.source}: {e.origin}]"
                                                               for e in chain))
            res.frontier.superseded.append({"artifact": tid, "path": rec.path, "reason": rec.status_reason})


def _verified_descendant(res: Resolution, tops: list[str]) -> Optional[str]:
    """The one topology that is a verified lineage descendant of every other candidate (None if absent)."""
    lin = res.options.lineage
    if lin is None or len(tops) < 2:
        return None
    hits = [t for t in tops if all(o == t or lin.path_between(_sha(res, o), _sha(res, t)) for o in tops)]
    return hits[0] if len(hits) == 1 else None


def _lineage_topology(res: Resolution, cid: str, tops: list[str]) -> Optional[str]:
    """The one candidate topology a verified edge produced together with the frontier coordinates."""
    lin = res.options.lineage
    if lin is None:
        return None
    sibling_shas = {s for e in lin.verified if _sha(res, cid) in e.output_shas for _, _, s in e.outputs}
    hits = [t for t in tops if _sha(res, t) in sibling_shas]
    return hits[0] if len(hits) == 1 else None


# ═══════════════════════════════════════════════════════════════════════════════
# 5. simulation evidence
# ═══════════════════════════════════════════════════════════════════════════════

def _simulation_evidence(res: Resolution) -> None:
    view = res.frontier_view
    if view is None:
        return
    n = view.n_atoms
    for log in sorted(res.mdrun_logs, key=lambda x: x["path"]):
        if log.get("natoms") == n:
            res.simulation_evidence.append(Evidence(
                kind="mdrun_log", detail=f"{log['path']}: mdrun ran on {n} atoms "
                f"(= frontier) — {log.get('command_line', '')}", strength=Strength.DECISIVE,
                sources=[log["artifact"]]))
    for aid, v in sorted(res.views.items()):
        rec = res.record(aid)
        if rec.status != ArtifactStatus.SIMULATION_PRODUCT or v.n_atoms != n:
            continue
        same = v.resname == view.resname and v.atomname == view.atomname
        if same:
            res.simulation_evidence.append(Evidence(
                kind="mdrun_product", detail=f"{rec.path}: mdrun output with the frontier's exact "
                f"atom sequence{' and velocities' if v.has_velocities else ''}",
                strength=Strength.STRONG, sources=[aid]))
    for a in res.discovery.artifacts:
        rec = a.record
        if rec.format == "xtc" and rec.summary.get("natoms") == n and rec.status == ArtifactStatus.SIMULATION_PRODUCT:
            res.simulation_evidence.append(Evidence(
                kind="trajectory", detail=f"{rec.path}: trajectory of {n} atoms written by mdrun",
                strength=Strength.STRONG, sources=[rec.id]))


# ═══════════════════════════════════════════════════════════════════════════════
# 6. ligands: pose <-> parameterization
# ═══════════════════════════════════════════════════════════════════════════════

@dataclass
class _GeometryChoice:
    """Parameterized geometries of one moleculetype (distinct coordinates; equal copies collapsed)."""
    options: list[tuple[str, np.ndarray, str]] = field(default_factory=list)      # (artifact id, coords, evidence)
    chosen: Optional[tuple[str, np.ndarray, str]] = None
    #: artifacts with the atom sequence whose coordinates contradict the topology's bonds
    contradicted: dict[str, str] = field(default_factory=dict)
    #: artifacts whose configuration relative to the pose the inputs cannot establish
    undetermined: dict[str, str] = field(default_factory=dict)

    @property
    def unusable(self) -> bool:
        """Only geometries of another molecule (or broken ones) carry the atom sequence."""
        return bool(self.contradicted) and not self.options

    @property
    def ambiguous(self) -> bool:
        return len(self.options) > 1 or bool(self.undetermined)


def _source_artifact(res: Resolution, mt: MoleculeType) -> Optional[str]:
    """The artifact whose own file defines ``mt`` (a library entry may name an including file)."""
    src = Path(mt.source).resolve()
    return next((a.record.id for a in res.discovery.artifacts
                 if _active(a) and a.record.id in res.topologies and a.abspath.resolve() == src), None)


def _identity_ancestors(res: Resolution, mt: MoleculeType) -> list[tuple[str, MoleculeType, str]]:
    """Moleculetypes ``mt`` descends from through verified identity-preserving lineage (e.g. the
    generic 'UNK' definition it was normalized from): same atoms, possibly another name."""
    lin = res.options.lineage
    own = _source_artifact(res, mt) if lin is not None else None
    if own is None:
        return []
    out = []
    for _, other in res.library:
        aid = _source_artifact(res, other)
        if aid is None or aid == own or [(a.name, a.charge, a.mass) for a in other.atoms] != \
                [(a.name, a.charge, a.mass) for a in mt.atoms]:
            continue
        chain, _ = lin.identity_chain(_sha(res, aid), _sha(res, own))
        if chain:
            out.append((aid, other, " -> ".join(f"{e.operation} [{e.origin}]" for e in chain)))
    return out


def ligand_atomtypes(res: Resolution, aid: str) -> dict:
    """Atomtypes in force for the component topology ``aid``, by the precedence of the assembled
    topology: system (active master, else the single project force field of an explicitly requested
    ligand) < proven companion atomtypes < the component's own file.  Explicit ``[ atoms ]`` masses
    override all of them (``atom_mass``)."""
    out: dict = {}
    if res.frontier_topology is not None:
        out.update(res.frontier_topology.atomtypes)
    elif res.options.requested_ligand and len(res.forcefields) == 1:
        out.update(next(iter(res.forcefields.values())).atomtypes)
    elif not res.forcefields and res.installed_forcefield is not None:
        out.update(res.installed_forcefield.atomtypes)
    for a in (res.companions.get(aid), aid):
        if a in res.topologies:
            out.update(res.topologies[a].atomtypes)
    return out


def _unresolved_masses(res: Resolution, aid: str, mt: MoleculeType) -> list[str]:
    types = ligand_atomtypes(res, aid)
    return sorted({a.atype for a in mt.atoms if atom_mass(a, types) is None})


def _geometry_for(res: Resolution, aid: str, mt: MoleculeType, decision_id: str) -> _GeometryChoice:
    """Fragment coordinates whose full atom sequence equals ``mt`` or a definition ``mt`` was
    derived from (identity-preserving lineage): renaming a component does not orphan its
    geometry.  Its coordinates must also hold the bonds of ``mt``: names alone may belong to
    another molecule.  Several distinct geometries are never ranked — that is a Decision."""
    def sig(m: MoleculeType) -> tuple:
        return tuple((a.resname[:5], a.name[:5]) for a in m.atoms)
    sigs = {sig(mt): f"{mt.n_atoms} atoms: residue and atom names identical in order to the moleculetype"}
    for anc_aid, anc, via in _identity_ancestors(res, mt):
        sigs.setdefault(sig(anc), f"{mt.n_atoms} atoms: residue and atom names identical in order to {anc.name!r} "
                        f"({res.record(anc_aid).path}), from which {mt.name!r} descends by verified, "
                        f"identity-preserving {via}")
    out = _GeometryChoice()
    types = ligand_atomtypes(res, aid)
    elements = [element_from_mass(atom_mass(a, types)) for a in mt.atoms]
    for gid in sorted(res.views):
        v = res.views[gid]
        if v.n_atoms != mt.n_atoms:
            continue
        why = sigs.get(tuple((r[:5], n[:5]) for r, n in zip(v.resname, v.atomname)))
        if why is None or any(np.array_equal(v.coords, c) for _, c, _ in out.options):
            continue
        bad = stretched_bonds(elements, mt.bonds, v.coords)
        if bad:
            i, j, d = bad[0]
            out.contradicted[gid] = (f"{res.record(gid).path}: {len(bad)} bond(s) of {mt.name!r} "
                                     f"({res.record(aid).path}) do not exist in its coordinates, e.g. "
                                     f"{mt.atoms[i].name}-{mt.atoms[j].name} {d} nm")
            continue
        out.options.append((gid, v.coords, why))
    answer = res.options.decisions.get(decision_id)
    out.chosen = (out.options[0] if len(out.options) == 1 else
                  next((o for o in out.options if o[0] == answer), None))
    return out


def _screen_stereochemistry(res: Resolution, sm: SmallMolecule, pose, aid: str, mt: MoleculeType,
                            choice: _GeometryChoice, decision_id: str) -> None:
    """Drop geometries with another configuration than the pose; one whose configuration cannot be
    established is used only when selected explicitly."""
    if _carries_full_geometry(res.frontier_view, sm, mt):
        return
    keep = []
    for opt in choice.options:
        rep = _match_candidate(res, sm, pose, aid, mt, opt[1])
        if rep is not None and rep.stereochemistry == "incompatible":
            choice.contradicted[opt[0]] = f"{res.record(opt[0]).path}: {rep.stereochemistry_detail}"
            continue
        if rep is not None and rep.stereochemistry == "undetermined":
            choice.undetermined[opt[0]] = f"{res.record(opt[0]).path}: {rep.stereochemistry_detail}"
        keep.append(opt)
    choice.options = keep
    answer = res.options.decisions.get(decision_id)
    choice.chosen = (keep[0] if len(keep) == 1 and not choice.ambiguous else
                     next((o for o in keep if o[0] == answer), None))


def _carries_full_geometry(view: StructureView, sm: SmallMolecule, mt: MoleculeType) -> bool:
    return sm.n_atoms == mt.n_atoms and [n[:5] for n in view.atomname[sm.start:sm.end]] == \
        [a.name[:5] for a in mt.atoms]


def _ligand_candidates(res: Resolution) -> list[tuple[str, MoleculeType]]:
    """Small-molecule parameterizations.  For an explicitly requested ligand only those defined in
    topology *files* of the project count: an entry of a force-field directory is not a file the
    ligand operations can bind, and must not shadow an equal definition that is."""
    out: list[tuple[str, MoleculeType]] = []
    seen_keys: set = set()
    for aid, mt in sorted(res.library, key=lambda x: (x[1].name, x[0])):
        if moleculetype_kind(mt) != "small_molecule":
            continue
        if res.options.requested_ligand and aid not in res.topologies:
            continue
        key = (mt.name, equivalence_key(mt))
        if key in seen_keys:
            continue
        seen_keys.add(key)
        out.append((aid, mt))
    return out


def _pose_graph(view: StructureView, sm: SmallMolecule):
    return graph_from_coordinates(view.atomname[sm.start:sm.end], view.coords[sm.start:sm.end],
                                  explicit_elements=view.elements[sm.start:sm.end],
                                  conect=[(i - sm.start, j - sm.start) for i, j in view.conect
                                          if sm.start <= i < sm.end and sm.start <= j < sm.end] or None)


def _match_candidate(res: Resolution, sm: SmallMolecule, pose, aid: str, mt: MoleculeType,
                     geo: Optional[np.ndarray]) -> Optional[MappingReport]:
    """None: the heavy composition contradicts — not a candidate."""
    atomtypes = ligand_atomtypes(res, aid)
    ref = graph_from_topology([a.name for a in mt.atoms], [atom_mass(a, atomtypes) for a in mt.atoms], mt.bonds, geo)
    if ref.composition() != pose.composition():
        return None
    return match_ligand(ref, pose, ref_name=mt.name, pose_name=sm.resname,
                        fit_threshold_nm=res.options.fit_threshold_nm,
                        pose_transfer_threshold_nm=res.options.pose_transfer_threshold_nm,
                        allow_order_mapping=res.options.allow_order_mapping,
                        sources=[res.frontier.coordinates, aid])


def _strong(rep: MappingReport) -> bool:
    # identity (tier) and geometry compatibility are separate gates; a high-confidence
    # mapping whose conformer does not superpose is a decision, never silent acceptance
    return tier_rank(rep.classification.tier) >= tier_rank(Tier.HIGH) and rep.geometry_compatible is not False


def _geometry_decision_id(sm: SmallMolecule) -> str:
    return f"ligand_geometry:{sm.resname}{sm.resnum}"


def _resolve_ligands(res: Resolution) -> None:
    view, comp = res.frontier_view, res.frontier_comp
    if view is None or comp is None:
        return
    candidates = _ligand_candidates(res)
    for sm in comp.small_molecules:
        if sm.kind in ("ligand", "cofactor"):
            res.ligands.append(_resolve_ligand(res, sm, candidates))
    if res.options.requested_ligand:
        _resolve_requested_ligand(res, candidates)


def _resolve_ligand(res: Resolution, sm: SmallMolecule, candidates: list[tuple[str, MoleculeType]]) -> LigandResolution:
    view, al = res.frontier_view, res.frontier_alignment
    lr = LigandResolution(molecule=sm, covered=False)
    block = al.block_for_atom(sm.start) if al else None
    if block is not None and block.end >= sm.end:
        lr.covered = True
        lr.covering_moleculetype = block.moleculetype
        return lr
    pose = _pose_graph(view, sm)
    gdid = _geometry_decision_id(sm)
    geometries: dict[str, _GeometryChoice] = {}
    accepted: list[tuple[str, MoleculeType, MappingReport, str]] = []
    weaker: list[tuple[str, MoleculeType, MappingReport, str]] = []
    for aid, mt in candidates:
        choice = _geometry_for(res, aid, mt, gdid)
        _screen_stereochemistry(res, sm, pose, aid, mt, choice, gdid)
        geo = choice.chosen
        rep = _match_candidate(res, sm, pose, aid, mt, geo[1] if geo else None)
        if rep is None:
            continue                               # decisive contradiction — not a candidate
        rid = f"ligand:{sm.resname}{sm.resnum}->{mt.name}@{aid}"
        geometries[rid] = choice
        lr.reports[rid] = rep
        details = rep.to_dict()
        details.update({"pose": {"resname": sm.resname, "resnum": sm.resnum,
                                 "atom_range": [sm.start + 1, sm.end],
                                 "coordinates": res.frontier.coordinates},
                        "parameterization": {"moleculetype": mt.name, "artifact": aid,
                                             "atoms": mt.n_atoms,
                                             "geometry_artifact": geo[0] if geo else None}})
        if choice.contradicted:
            details["parameterization"]["contradicted_geometries"] = dict(sorted(choice.contradicted.items()))
        if choice.ambiguous:
            details["parameterization"]["geometry_candidates"] = [o[0] for o in choice.options]
        res.relationships.append(Relationship(
            id=rid, kind="ligand_pose_parameterization", subject=f"{sm.resname} {sm.resnum}",
            object=f"{mt.name} ({res.record(aid).path})", classification=rep.classification,
            details=details))
        if geo:
            gid = f"geometry:{mt.name}@{aid}<-{geo[0]}"
            if not any(r.id == gid for r in res.relationships):
                res.relationships.append(Relationship(
                    id=gid, kind="parameterization_geometry", subject=res.record(geo[0]).path,
                    object=f"{mt.name} ({res.record(aid).path})",
                    classification=Classification.from_evidence("same_molecule", [Evidence(
                        kind="atom_sequence", detail=geo[2], strength=Strength.DECISIVE,
                        sources=[geo[0], aid])])))
        # a complete frontier residue needs no geometry file, so an unusable one is irrelevant to it
        if _strong(rep) and (not choice.unusable or _carries_full_geometry(view, sm, mt)):
            accepted.append((aid, mt, rep, rid))
        elif rep.mapping or tier_rank(rep.classification.tier) >= tier_rank(Tier.LOW):
            weaker.append((aid, mt, rep, rid))

    did = f"ligand_parameterization:{sm.resname}{sm.resnum}"
    if len(accepted) > 1 and len({equivalence_key(mt) for _, mt, _, _ in accepted}) > 1:
        accepted = _component_lineage(res, accepted)
    if len(accepted) == 1:
        aid, mt, _, rid = accepted[0]
        lr.accepted, lr.accepted_moleculetype, lr.accepted_artifact = rid, mt, aid
    elif len(accepted) > 1:
        keys = {equivalence_key(mt) for _, mt, _, _ in accepted}
        if len(keys) == 1:
            aid, mt, _, rid = sorted(accepted, key=lambda x: x[3])[0]
            lr.accepted, lr.accepted_moleculetype, lr.accepted_artifact = rid, mt, aid
        else:
            _ligand_decision(res, lr, did, accepted, "Several parameterizations match this pose "
                             "with high confidence but carry different parameters.")
    elif weaker:
        _ligand_decision(res, lr, did, weaker, "A parameterization is compatible with this pose "
                         "only at reduced confidence (no high-confidence mapping)."
                         + "".join(f"  Unusable geometry: {why}." for rid in lr.reports
                                   for why in geometries[rid].contradicted.values()))
    _geometry_decision(res, lr, gdid, geometries)
    return lr


def _geometry_decision(res: Resolution, lr: LigandResolution, did: str, geometries: dict[str, _GeometryChoice]) -> None:
    """Several distinct geometries carry the atom sequence of the *accepted* parameterization and one
    of them has to be placed (nothing is asked while the parameterization itself is undecided or
    rejected, nor when the frontier already holds the complete ligand)."""
    g = geometries.get(lr.accepted) if lr.accepted else None
    if g is None or not g.ambiguous or _carries_full_geometry(res.frontier_view, lr.molecule, lr.accepted_moleculetype):
        return
    options = {aid: why for aid, _, why in g.options}
    dec = Decision(id=did, question=f"Which parameterized geometry belongs to ligand {lr.molecule.resname} "
                   f"{lr.molecule.resnum}?",
                   context=("Several coordinate files carry the atom sequence of the parameterization but hold "
                            "different coordinates." if len(options) > 1 else
                            "The only geometry may be the wrong stereoisomer; confirm it or provide another.")
                   + "".join(f"  Stereochemistry not established: {w}." for w in g.undetermined.values()),
                   options=[DecisionOption(key=aid, label=res.record(aid).path, evidence=[Evidence(
                       kind="atom_sequence", detail=why, strength=Strength.MODERATE, sources=[aid])])
                       for aid, why in sorted(options.items(), key=lambda kv: res.record(kv[0]).path)])
    chosen = res.options.decisions.get(did)
    if chosen in options:
        dec.resolved_key, dec.resolved_by = chosen, "user"
    res.decisions.append(dec)


def _resolve_requested_ligand(res: Resolution, candidates: list[tuple[str, MoleculeType]]) -> None:
    """The ligand the target names must be identified: the heavy-atom threshold never excludes it,
    and missing or ambiguous evidence is a blocking input error — never a silent "no ligand".

    Evidence, strongest first: a non-polymer residue with that name; a residue covered by, or
    mapping with high confidence to, a moleculetype of that name; one mapping with high
    confidence to a generic parameterization (which the target names)."""
    name = res.options.requested_ligand
    view, comp, al = res.frontier_view, res.frontier_comp, res.frontier_alignment
    field_ = "target.ligand.moleculetype_name"

    def label(sm: SmallMolecule) -> str:
        return f"{sm.resname} {sm.resnum} ({sm.heavy_atoms} heavy atoms)"
    by_resname, named, generic = [], [], []                      # SmallMolecule
    for lr in res.ligands:
        mts = {lr.covering_moleculetype, lr.accepted_moleculetype.name if lr.accepted_moleculetype else None}
        if lr.molecule.resname == name[:5]:
            by_resname.append(lr.molecule)
        elif name in mts:
            named.append(lr.molecule)
        elif any(m is not None and generic_name(m) for m in mts):
            generic.append(lr.molecule)
    if not by_resname:
        for sm in comp.small_molecules:
            if sm.kind != "other":
                continue
            block = al.block_for_atom(sm.start) if al else None
            if block is not None and block.end >= sm.end:
                if block.moleculetype == name:
                    named.append(sm)
                elif generic_name(block.moleculetype):
                    generic.append(sm)
                continue
            pose, gdid = _pose_graph(view, sm), _geometry_decision_id(sm)
            hits = set()
            for aid, mt in candidates:
                if mt.name != name and not generic_name(mt.name):
                    continue
                choice = _geometry_for(res, aid, mt, gdid)
                _screen_stereochemistry(res, sm, pose, aid, mt, choice, gdid)
                rep = _match_candidate(res, sm, pose, aid, mt, choice.chosen[1] if choice.chosen else None)
                if rep is not None and _strong(rep) and not choice.unusable:
                    hits.add(mt.name)
            if name in hits:
                named.append(sm)
            elif hits:
                generic.append(sm)
    pool = by_resname or named or generic
    if not pool:
        open_ = {d.id for d in res.decisions if d.resolved_key is None}
        if any(lr.decision in open_ for lr in res.ligands):      # which parameterization it is, is being asked
            return
        where = res.record(res.frontier.coordinates).path
        head = f"requested ligand {name!r} ({field_})"
        cls = next((c for c, names in comp.resnames_by_class.items()
                    if name[:5] in names and c not in ("other", "cofactor")), None)
        params = ", ".join(sorted({f"{mt.name} ({res.record(aid).path})" for aid, mt in candidates})) or "none"
        resolved = {id(lr.molecule): lr.covering_moleculetype or lr.accepted_moleculetype.name
                    for lr in res.ligands if lr.covered or lr.accepted_moleculetype is not None}
        for sm in comp.small_molecules:
            block = al.block_for_atom(sm.start) if al else None
            if block is not None and block.end >= sm.end:
                resolved.setdefault(id(sm), block.moleculetype)
        unresolved = [sm for sm in comp.small_molecules if id(sm) not in resolved]
        if cls or name[:5] in view.resname:
            why = (f"its residue name is present in {where} but classified as {cls}" if cls else
                   f"its residue name is present in {where} but embedded in a polymer sequence")
            msg = f"{head} cannot be identified: {why}; rename the ligand residue"
        elif unresolved:
            msg = (f"{head} has no matching topology: no parameterization named {name!r} or generically matches the "
                   f"residue(s) {', '.join(label(sm) for sm in unresolved)} of {where} (available: {params}); provide "
                   f"the ligand topology and geometry" + _near_misses(res, unresolved, candidates))
        elif resolved:
            msg = (f"{head} does not match the system: the non-polymer residue(s) of {where} are "
                   + ", ".join(f"{label(sm)} = {resolved[id(sm)]}" for sm in comp.small_molecules)
                   + f"; correct or remove {field_}, or provide coordinates containing {name!r}")
        else:
            msg = (f"{head} has no coordinates: {where} holds no non-polymer residue (topologies available: {params}); "
                   f"provide coordinates with the ligand pose, or remove {field_}")
        res.input_errors.append(msg)
        return
    covered = {id(lr.molecule) for lr in res.ligands if lr.covered}
    pending = [sm for sm in pool if id(sm) not in covered
               and not (al and (b := al.block_for_atom(sm.start)) is not None and b.end >= sm.end)]
    if len(pending) > 1 and any(sm.heavy_atoms < LIGAND_MIN_HEAVY_ATOMS for sm in pending):
        res.input_errors.append(
            f"requested ligand {name!r} ({field_}) is ambiguous: {', '.join(label(sm) for sm in pending)} match it; "
            f"give the intended residue the unique name {name[:5]!r}, or provide a topology covering the others")
        return
    for sm in pool:
        if sm.kind == "other":
            sm.kind = ComponentType.LIGAND
            res.ligands.append(_resolve_ligand(res, sm, candidates))
    res.ligands.sort(key=lambda lr: lr.molecule.start)
    comp.level = assembly_level(comp)
    res.record(res.frontier.coordinates).summary.update(comp.to_dict())
    for lr in res.ligands:
        if not any(lr.molecule is sm for sm in pending) or lr.covered:
            continue
        who = f"requested ligand {name!r}: residue {label(lr.molecule)}"
        if not lr.accepted and not lr.decision:
            library = [f"{mt.name} ({Path(mt.source).name} in {res.record(aid).path})" for aid, mt in res.library
                       if aid in res.forcefields and mt.name == name]
            res.input_errors.append(
                f"{who} has no compatible parameterization; provide a topology file whose heavy-atom graph matches the "
                "pose, with its parameterized coordinates" + (
                    f" (the force-field library defines {', '.join(sorted(set(library)))}, but a ligand pose needs a "
                    "topology file in the project directory)" if library else "")
                + _near_misses(res, [lr.molecule], candidates))
        elif lr.accepted and res.decision(_geometry_decision_id(lr.molecule)) is None and not _carries_full_geometry(
                view, lr.molecule, lr.accepted_moleculetype):
            rel = next(r for r in res.relationships if r.id == lr.accepted)
            if rel.details["parameterization"]["geometry_artifact"] is None:
                mt = lr.accepted_moleculetype
                res.input_errors.append(
                    f"{who} maps to {mt.name} ({res.record(lr.accepted_artifact).path}) but no usable coordinate file carries "
                    f"its {mt.n_atoms}-atom sequence (residue and atom names); provide the parameterized geometry")


def _near_misses(res: Resolution, molecules: list[SmallMolecule], candidates: list[tuple[str, MoleculeType]]) -> str:
    """Why parameterizations of these residues could not be used, when that is known."""
    notes: list[str] = []
    for aid, mt in candidates:
        types = _unresolved_masses(res, aid, mt)
        if types:
            ff = ("no project force field" if not res.forcefields else
                  ", ".join(sorted(res.record(f).path for f in res.forcefields)))
            notes.append(f"{mt.name} ({res.record(aid).path}): mass unresolved for atom type(s) {types[:6]} — neither "
                         f"[ atoms ], its own [ atomtypes ] nor the system's define it (force field: {ff})")
        notes += [w for sm in molecules for w in _geometry_for(res, aid, mt, _geometry_decision_id(sm))
                  .contradicted.values() if w not in notes]
    return "".join(f"; {n}" for n in notes)


def _component_lineage(res: Resolution, cands: list) -> list:
    """Policy B: a candidate parameterization is superseded by another candidate only when
    the other one descends from it through verified, identity-preserving provenance
    (current hashes match the sidecar, the operation is declared identity-preserving and
    all its identity postchecks passed).  Anything else stays a Decision: in particular
    an unrelated third candidate keeps the ambiguity, and "newer" never wins."""
    lin = res.options.lineage
    if lin is None:
        return cands
    shas = {c[0]: _sha(res, c[0]) for c in cands}
    keep, dropped = [], {}
    for c in cands:
        for d in cands:
            if d[0] == c[0] or shas[d[0]] == shas[c[0]]:
                continue
            chain, _ = lin.identity_chain(shas[c[0]], shas[d[0]])
            if chain:
                dropped[c[0]] = (f"superseded as a component source by {res.record(d[0]).path}: verified, "
                                 "identity-preserving " + " -> ".join(f"{e.operation} [{e.origin}]" for e in chain))
                break
        else:
            keep.append(c)
    if len(keep) != 1:                          # zero (cycle) or several unrelated: never guess
        return cands
    for aid, why in dropped.items():
        res.superseded_components[aid] = why
    return keep


def current_definitions(res: Resolution, moleculetype: str) -> list[str]:
    """Topology artifacts currently defining ``moleculetype``: candidates superseded by an
    identity-preserving verified descendant among them are excluded (policy B)."""
    aids = sorted({aid for aid, mt in res.library if mt.name == moleculetype and aid in res.topologies})
    cands = [(aid, None, None, None) for aid in aids]
    if len(cands) > 1:
        cands = _component_lineage(res, cands)
    return [c[0] for c in cands]


def _companions(res: Resolution) -> None:
    lin = res.options.lineage
    if lin is None:
        return
    by_sha: dict[str, str] = {}
    for a in res.discovery.artifacts:
        if a.record.status != ArtifactStatus.DUPLICATE:
            by_sha.setdefault(_sha(res, a.record.id), a.record.id)
    for main_sha, (comp_sha, _) in lin.companions().items():
        if main_sha in by_sha and comp_sha in by_sha:
            res.companions[by_sha[main_sha]] = by_sha[comp_sha]


def _ligand_decision(res: Resolution, lr: LigandResolution, did: str, cands: list, context: str) -> None:
    opts = [DecisionOption(key=rid, label=f"{mt.name} from {res.record(aid).path} "
                           f"[{rep.method}, {rep.classification.tier.value}]",
                           evidence=rep.classification.evidence) for aid, mt, rep, rid in cands]
    opts.append(DecisionOption(key="none", label="none of these — the ligand needs a new parameterization"))
    dec = Decision(id=did, question=f"Which parameterization corresponds to ligand pose "
                   f"{lr.molecule.resname} {lr.molecule.resnum}?", context=context, options=opts)
    chosen = res.options.decisions.get(did)
    if chosen is not None and chosen in [o.key for o in opts]:
        dec.resolved_key, dec.resolved_by = chosen, "user"
        for aid, mt, rep, rid in cands:
            if rid == chosen:
                lr.accepted, lr.accepted_moleculetype, lr.accepted_artifact = rid, mt, aid
    lr.decision = did
    res.decisions.append(dec)


# ═══════════════════════════════════════════════════════════════════════════════
# entry point
# ═══════════════════════════════════════════════════════════════════════════════

def _component_decisions(res: Resolution) -> None:
    """Several non-equivalent first-class definitions fit the same coordinate block of a frontier
    the master does not fully describe: a Decision (keys = artifact ids, fingerprint-bound) —
    never the first candidate.  When equivalence cannot be established because an include of a
    candidate is missing, that is a blocking input error naming the file — not a Decision."""
    al, view = res.frontier_alignment, res.frontier_view
    if view is None or (al is not None and al.consistent):
        return
    from core.assembly.component_assembly import (
        ambiguity_id, component_candidates, missing_include_message, tile_components, verified_component_pins,
    )
    master = res.frontier_topology
    tiling = tile_components(view, master, component_candidates(res, master),
                             verified_component_pins(res, res.frontier.coordinates))
    root = Path(res.discovery.root).resolve()

    def rel(p: str) -> str:
        try:
            return str(Path(p).resolve().relative_to(root))
        except ValueError:
            return str(p)
    missing: dict[tuple, list[dict]] = {}         # one error per set of missing files
    for amb in tiling.ambiguous:
        if amb.get("unresolved_includes"):
            key = tuple(sorted((r["missing"], r["referenced_by"], r["line"]) for r in amb["unresolved_includes"]))
            missing.setdefault(key, []).append(amb)
            continue
        did = ambiguity_id(amb["aids"])
        if res.decision(did) is not None:
            continue
        options = [DecisionOption(key=aid, label=f"{name} ({res.record(aid).path if aid in res.topologies else aid})")
                   for (name, _), aid in zip(amb["candidates"], amb["aids"])]
        if amb["equivalence"] == "different definitions":
            question = (f"Several non-equivalent topology components describe the coordinate block at atom "
                        f"{amb['atom']} ({amb['resname']}); which one is it?")
            context = "Each matches the coordinates exactly; their parameters differ."
        else:
            question = (f"Several topology components describe the coordinate block at atom {amb['atom']} "
                        f"({amb['resname']}) and their equivalence cannot be established; which one is it?")
            context = ("Each matches the coordinates exactly; at least one definition could not be read or "
                       "compared, so their parameters may or may not differ.")
        dec = Decision(id=did, question=question, context=context, options=options)
        chosen = res.options.decisions.get(did)
        if chosen in [o.key for o in options]:
            dec.resolved_key, dec.resolved_by = chosen, "user"
        res.decisions.append(dec)
    for ambs in missing.values():
        msg = missing_include_message(ambs, rel)
        if msg not in res.input_errors:
            res.input_errors.append(msg)


def _finalize_statuses(res: Resolution) -> None:
    """Give every still-unassigned artifact an explicit status with a reason."""
    used: set[str] = {lr.accepted_artifact for lr in res.ligands if lr.accepted_artifact}
    al = res.frontier_alignment
    used_files = {str(Path(b.source)) for b in al.blocks} if al else set()
    topo = res.frontier_topology
    if topo is not None:
        used_files |= set(topo.files_read)
    geometry_subjects = {r.subject for r in res.relationships if r.kind == "parameterization_geometry"}
    for aid, why in res.superseded_components.items():
        rec = res.record(aid)
        rec.status, rec.status_reason = ArtifactStatus.SUPERSEDED, why
    companion_of = {c: m for m, c in res.companions.items()}
    for a in res.discovery.artifacts:
        rec = a.record
        if rec.id in companion_of and rec.status == ArtifactStatus.UNRESOLVED and not rec.status_reason:
            rec.status = ArtifactStatus.COMPONENT_SOURCE
            rec.status_reason = (f"companion of {res.record(companion_of[rec.id]).path} "
                                 "(outputs of one verified provenance sidecar)")
    for a in res.discovery.artifacts:
        rec = a.record
        if rec.status != ArtifactStatus.UNRESOLVED or rec.status_reason:
            continue
        if rec.format in ("itp", "top"):
            if rec.id in used or str(a.abspath.resolve()) in used_files:
                rec.status, rec.status_reason = ArtifactStatus.COMPONENT_SOURCE, \
                    "defines moleculetype(s)/parameters used by the frontier"
            elif rec.role is not None and rec.role.label in ("position_restraints", "atomtypes_include"):
                rec.status, rec.status_reason = ArtifactStatus.COMPONENT_SOURCE, rec.role.label.replace("_", " ")
            else:
                rec.status, rec.status_reason = ArtifactStatus.UNUSED, "not referenced by the resolved frontier"
        elif rec.format in ("gro", "pdb"):
            if rec.path in geometry_subjects:
                rec.status, rec.status_reason = ArtifactStatus.COMPONENT_SOURCE, "parameterized ligand geometry"
            else:
                rec.status, rec.status_reason = ArtifactStatus.UNUSED, "not part of the resolved frontier"
        elif rec.role is not None:
            rec.status, rec.status_reason = ArtifactStatus.AUXILIARY, f"{rec.role.label} (not molecular state)"


def resolve(discovery: Discovery, options: Optional[ResolverOptions] = None) -> Resolution:
    from core.provenance import gromacs_data_prefix
    options = options or ResolverOptions()
    if options.data_dir is None:
        options.data_dir = gromacs_data_prefix()
    res = Resolution(discovery=discovery, options=options)
    _parse_all(res)
    _installed_forcefield(res)
    _build_library(res)
    _mark_simulation_products(res)
    _select_frontier(res)
    _select_topology(res)
    _simulation_evidence(res)
    _companions(res)
    _resolve_ligands(res)
    _component_decisions(res)
    _finalize_statuses(res)
    return res
