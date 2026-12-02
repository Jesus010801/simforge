"""ASSEMBLE_TOPOLOGY — one component-agnostic binding (S6a2).

    active coordinate frontier
    + active coherent partial master (if any)          -> immutable input
    + resolved first-class component topologies        -> immutable inputs
    -> core.topology_ops.assemble_master_topology      -> NEW complete master (verified lineage)

Missing blocks are found by exact topology-to-coordinate tiling (core.assembly.component_assembly),
never by file names, chain letters or residue classes.  The binding stops — with zero writes —
when the evidence does not determine the result:

* the active master does not reproduce the blocks it claims        -> PRECONDITION_FAILED (never repaired)
* a component redefines a master moleculetype differently           -> PRECONDITION_FAILED
* several non-equivalent definitions fit one block                  -> Decision
* a block has no first-class definition                             -> BLOCKED
* a component's force field differs from the system's               -> PRECONDITION_FAILED
* a component needs atomtypes that no provenance-proven companion defines -> BLOCKED
* a companion redefines an existing atomtype differently            -> PRECONDITION_FAILED
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Optional, Union

from core.assembly.component_assembly import (
    ambiguity_id, component_candidates, missing_include_message, tile_components, verified_component_pins,
)
from core.assembly.target import AssemblyTarget
from core.assembly_execution.bindings import Binding, BindingKind, BoundCall, Stop, parameter_decision
from core.assembly_execution.models import OperationOutcome, StopReason
from core.assembly_execution.real_bindings import _decide, _outcome, relocate_input_topology
from core.assembly_execution.workspace import call_key
from core.provenance import gromacs_data_prefix, sha256_file

OPERATION = "ASSEMBLE_TOPOLOGY"


def _target(ctx) -> AssemblyTarget:
    return ctx.target or AssemblyTarget()


def _abspath(res, aid: str) -> Path:
    return res.discovery.by_id(aid).abspath


def _aid_by_path(res) -> dict[Path, str]:
    out = {}
    for a in res.discovery.artifacts:
        if a.record.status.value != "duplicate":
            out.setdefault(Path(a.abspath).resolve(), a.record.id)
    return out


def _producer_forcefield(res, path: Path) -> Optional[Path]:
    """``forcefield_dir`` recorded by the verified sidecar that produced ``path`` (if any)."""
    lin = res.options.lineage
    sha = sha256_file(path)
    if lin is None or not sha:
        return None
    for e in lin.verified:
        if sha in e.output_shas and e.source == "sidecar":
            try:
                req = json.loads(Path(e.origin if Path(e.origin).is_absolute() else res.discovery.root / e.origin)
                                 .read_text()).get("request") or {}
            except (OSError, ValueError):
                continue
            if req.get("forcefield_dir"):
                return Path(req["forcefield_dir"]).resolve()
    return None


def _forcefield_context(res, master) -> Union[Path, str]:
    if master is not None:
        dirs = sorted({Path(d).resolve() for d in master.forcefield_dirs})
        return dirs[0] if len(dirs) == 1 else f"the active master uses {len(dirs)} force-field contexts"
    dirs = sorted({Path(d).resolve() for t in res.topologies.values() for d in t.forcefield_dirs})
    if len(dirs) == 1:
        return dirs[0]
    if not dirs and len(res.forcefields) == 1:
        return Path(_abspath(res, next(iter(res.forcefields)))).resolve()
    if not dirs and not res.forcefields and res.installed_forcefield is not None:
        return Path(res.installed_forcefield.path).resolve()
    return (f"{len(dirs) or len(res.forcefields)} force-field contexts in the project; the composed "
            "system's force field is ambiguous")


def _target_include_candidates(ctx, res, master) -> list:
    """The target's explicit water / ion includes as first-class component definitions (e.g. the
    force field's ions.itp describing a structural Ca2+), unless the master already includes them."""
    from core.assembly.adapters.topology import parse_topology
    from core.assembly.component_assembly import Candidate
    t = _target(ctx)
    if t.solvent.mode != "explicit":
        return []
    data = gromacs_data_prefix()
    master_files = {Path(f).resolve() for f in (master.files_read if master is not None else [])}
    out = []
    for spec in (t.ions.include, t.solvent.water_include):
        if not spec:
            continue
        path = next(((Path(b) / spec).resolve() for b in (ctx.root, data) if b and (Path(b) / spec).is_file()), None)
        if path is None or path in master_files:
            continue
        for mt in parse_topology(path, data_dir=data).moleculetypes:
            if Path(mt.source).resolve() == path:
                out.append(Candidate(mt, path, False, None))
    return out


class AssembleTopologyBinding(Binding):
    operation, covers, kind = OPERATION, (OPERATION,), BindingKind.MUTATING
    produces = ("assemble_master_topology",)

    def prepare(self, ctx):
        from core.assembly.adapters.topology import parse_topology
        res = ctx.observation.resolution
        gro, view = ctx.frontier_path("coordinates"), res.frontier_view
        if gro is None or view is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        if gro.suffix.lower() != ".gro":
            return Stop(StopReason.BLOCKED, f"{self.operation}: GROMACS topologies are assembled against .gro "
                        f"coordinates (frontier: {gro.name})")
        master = res.frontier_topology
        master_path = _abspath(res, res.frontier.topology) if master is not None else None
        ignored: list[str] = []
        if master is None:
            stop = self._conflicting_masters(res, ignored)
            if stop is not None:
                return stop
        # ── tiling (answered component Decisions restrict the candidates) ──
        cands = component_candidates(res, master)
        have = {(c.mt.name, str(Path(c.source).resolve())) for c in cands}
        cands += [c for c in _target_include_candidates(ctx, res, master)
                  if (c.mt.name, str(Path(c.source).resolve())) not in have]
        for dec in res.decisions:
            if dec.id.startswith("component_topology:") and dec.resolved_key:
                drop = {o.key for o in dec.options} - {dec.resolved_key}
                cands = [c for c in cands if (c.aid or str(c.source)) not in drop]
        tiling = tile_components(view, master, cands, verified_component_pins(res, res.frontier.coordinates))
        if tiling.master_incoherent:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the active master "
                        f"{res.record(res.frontier.topology).path} is not coherent for the components it claims "
                        f"({tiling.master_incoherent}) — not repaired automatically")
        if tiling.name_conflicts:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: conflicting definitions of master "
                        f"moleculetypes: {tiling.name_conflicts[:3]} — not repaired automatically")
        if tiling.ambiguous:                    # normally already a pending resolution Decision
            a = tiling.ambiguous[0]
            if a.get("unresolved_includes"):    # a missing input, never a choice
                return Stop(StopReason.BLOCKED, f"{self.operation}: {missing_include_message([a])}")
            return Stop(StopReason.DECISION_REQUIRED, f"{self.operation}: several non-equivalent topology "
                        f"components fit the block at atom {a['atom']} ({a['resname']}): answer "
                        f"--decide {ambiguity_id(a['aids'])}=<artifact id>")
        if tiling.uncovered:
            u = tiling.uncovered[:4]
            return Stop(StopReason.BLOCKED, f"{self.operation}: no first-class topology component describes "
                        + ", ".join(f"{x['resname']} {x['resnum']} (+{x['residues'] - 1} residues, atoms "
                                    f"{x['atom_range'][0]}-{x['atom_range'][1]})" for x in u)
                        + "; nothing is guessed")
        # ── force-field context ─────────────────────────────────────────
        ff = _forcefield_context(res, master)
        if isinstance(ff, str):
            return _decide(self.operation, parameter_decision("forcefield", ff))
        master_files = {Path(f).resolve() for f in (master.files_read if master is not None else [])}
        # a definition the master already includes (e.g. the force field's ions.itp holding CA) is
        # declared in [ molecules ] but never included a second time
        new_sources = [p for p in tiling.new_sources if Path(p).resolve() not in master_files]
        for src in new_sources:
            own = {Path(d).resolve() for d in parse_topology(src).forcefield_dirs}
            produced = _producer_forcefield(res, src)
            bad = [str(d) for d in own | ({produced} if produced else set()) if d != ff]
            if bad:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: component {src.name} belongs to "
                            f"force field {bad[0]}, the system uses {ff}; components are never mixed across "
                            "force fields")
        # ── atomtypes and companions ────────────────────────────────────
        base = master if master is not None else parse_topology(ff / "forcefield.itp")
        base_types = dict(base.atomtypes)
        by_path = _aid_by_path(res)
        companions: list[Path] = []
        used_blocks = {b.name for b in tiling.blocks if not b.from_master}
        for src in new_sources:
            t_src = parse_topology(src, data_dir=gromacs_data_prefix())
            need = sorted({a.atype for mt in t_src.moleculetypes if mt.name in used_blocks for a in mt.atoms}
                          - set(base_types) - set(t_src.atomtypes))
            comp_aid = res.companions.get(by_path.get(src, ""))
            if comp_aid is None:
                if need:
                    return Stop(StopReason.BLOCKED, f"{self.operation}: {src.name} uses atomtypes {need[:6]} that "
                                "the system does not define, and no companion atomtypes file is proven by "
                                "provenance")
                continue
            comp = Path(_abspath(res, comp_aid)).resolve()
            ctypes = parse_topology(comp).atomtypes
            clash = sorted(n for n, a in ctypes.items() if n in base_types and base_types[n].params != a.params)
            if clash:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: companion {comp.name} redefines "
                            f"existing atomtypes differently {clash[:6]} — never renamed or overridden here")
            if comp in master_files or all(n in base_types for n in ctypes):
                continue                                         # already defined identically: reuse
            if comp not in companions:
                companions.append(comp)
            base_types.update(ctypes)
        # ── solvent / ion definitions (compose only, explicit target) ────
        art = ctx.workspace.artifacts.resolve()

        data = gromacs_data_prefix()

        def rel(p: Path) -> str:
            p = Path(p).resolve()
            if data is not None and p.is_relative_to(Path(data).resolve()):
                return p.relative_to(Path(data).resolve()).as_posix()      # library-relative, as grompp resolves it
            return Path(os.path.relpath(p, art)).as_posix()

        extra: list[Path] = []
        if _target(ctx).solvent.mode == "explicit":
            t = _target(ctx)
            decisions = []
            needed = (("solvent.water_include", t.solvent.water_include, "water model"),
                      ("ions.include", t.ions.include, "ion definitions"))
            if master is not None:
                # extending: only what the master lacks for the target (never a second definition)
                from core.assembly.state import TargetOptions, _missing_definitions
                lacking = {f for f, _ in _missing_definitions(res, master, res.frontier_comp,
                                                               TargetOptions.from_target(t))}
                needed = tuple(x for x in needed if x[0] in lacking)
            for fld, value, what in needed:
                if not value:
                    decisions.append(parameter_decision(fld, f"which {what} include does the composed master "
                                                        "topology need (path relative to the project root)?"))
                elif (ctx.root / value).is_file():
                    extra.append((ctx.root / value).resolve())
                elif (ff.parent / value).is_file():
                    extra.append((ff.parent / value).resolve())
                else:
                    decisions.append(parameter_decision(fld, f"{value!r} does not exist"))
            if decisions:
                return _decide(self.operation, *decisions)
            extra = [p for p in extra if p not in master_files]
            new_sources = [p for p in new_sources if p not in extra]      # one include per file
        from core.topology_ops.assemble import AssembleMasterRequest
        mode = "extend_existing_master" if master is not None else "compose_from_components"
        req = AssembleMasterRequest(
            mode=mode, atomtype_includes=[rel(p) for p in companions],
            moleculetype_includes=[rel(p) for p in new_sources], molecules=tiling.molecules,
            forcefield_include=None if master is not None else rel(ff / "forcefield.itp"),
            solvent_ion_includes=[rel(p) for p in extra],
            component_assignments=[{**x, **({"topology": rel(Path(x["topology"]))} if "topology" in x else {})}
                                   for x in tiling.relationship_assignments + tiling.equivalent_choices])
        inputs = {"coordinates": gro, **({"master_topology": master_path} if master_path else {}),
                  **{f"component_{k}": p for k, p in enumerate(new_sources)},
                  **{f"companion_{k}": p for k, p in enumerate(companions)},
                  **{f"include_{k}": p for k, p in enumerate(extra)}}
        request = req.model_dump(mode="json")
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"topology": ctx.workspace.artifact_path("assemble-topology", key, ".top")},
                         data={"request": req, "ignored": ignored,
                               "equivalent_choices": tiling.equivalent_choices,
                               "relationship_assignments": tiling.relationship_assignments,
                               "evidence": {"blocks": len(tiling.blocks), "covered_atoms": tiling.covered_atoms,
                                            "n_atoms": view.n_atoms, "forcefield": str(ff),
                                            "base_master": res.record(res.frontier.topology).path if master else None}})

    def _conflicting_masters(self, res, ignored: list[str]) -> Optional[Stop]:
        """No active master: any resolvable master that claims these molecules but does not
        reproduce the coordinates is a conflict (never repaired); unresolvable ones are reported."""
        al = res.frontier_alignment
        here = {b.moleculetype for b in (al.blocks if al is not None else [])}
        for tid in sorted(res.topologies):
            t_ = res.topologies[tid]
            rec = res.record(tid)
            if not t_.is_master or rec.status.value == "duplicate":
                continue
            if t_.missing_includes or any(t_.moleculetype(n) is None for n, _ in t_.molecules):
                ignored.append(f"{rec.path} ({rec.status.value}: {rec.status_reason}; missing includes "
                               f"{t_.missing_includes})")
                continue
            names = {n for n, _ in t_.molecules}
            if names and names <= here:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: master topology {rec.path} "
                            f"describes these molecules but does not reproduce the coordinates "
                            f"({rec.status_reason}) — conflicting master, not repaired automatically")
        return None

    def run(self, call, ctx):
        from core.topology_ops.assemble import assemble_master_topology
        req = call.data["request"]
        base = None
        if "master_topology" in call.inputs:
            base = relocate_input_topology(ctx, call.inputs["master_topology"])
            if isinstance(base, OperationOutcome):
                return base
        comps = {k: p for k, p in call.inputs.items() if k.startswith(("component_", "companion_", "include_"))}
        res = assemble_master_topology(call.inputs["coordinates"], req, call.outputs["topology"], base_master=base,
                                       component_files=comps, reuse=True)
        out = _outcome(ctx, res)
        ignored = call.data.get("ignored") or []
        out.message = (f"{res.mode}: [ molecules ] {res.molecules_after} reproduces {res.covered_atoms}/"
                       f"{res.n_atoms} atoms; added {res.includes_added}; system {res.system_net_charge_e} e; "
                       + "".join(f"ignored unresolvable master {m}; " for m in ignored) + out.message).strip("; ")
        return out
