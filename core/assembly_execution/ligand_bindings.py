"""Real bindings for the pre-solvation ligand path (S5c).

    NORMALIZE_LIGAND_PARAMETERIZATION + RESOLVE_ATOMTYPE_NAMESPACE
        -> core.ligand_ops.prepare_ligand_parameterization   (one transaction)
    TRANSFER_LIGAND_POSE + REPLACE_LIGAND_COORDINATES
        -> core.ligand_ops.place_ligand                      (one transaction)
    ASSEMBLE_TOPOLOGY
        -> core.ligand_ops.integrate_into_existing_master    (coherent master missing only the ligand)
         | core.ligand_ops.compose_master_from_resolved_components (no master; complete inferred alignment)

Every input comes from the current observation: the S1 resolution (accepted
parameterization, alignment blocks, force fields), its verified lineage
(companion atomtypes, superseded components) and the S1 relationship mapping
(``mapping_from_manifest``) — never from file names, never re-inferred here.
A changed mapping source is ``Stale`` (re-observe), an ambiguous scientific
choice is a Decision, an incoherent state is a typed stop.

Limitation (S5c): exactly ONE small molecule (ligand/cofactor) may need
execution at a time; several are ``UNSUPPORTED`` until operations carry a
relationship scope.  "First ligand wins" is never applied.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional, Union

from core.assembly.classify import generic_name, moleculetype_kind
from core.assembly.resolve import current_definitions
from core.assembly.target import AssemblyTarget
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Stale, Stop, parameter_decision,
)
from core.assembly_execution.models import OperationOutcome, StopReason
from core.assembly_execution.real_bindings import _decide, _outcome, relocate_input_topology
from core.assembly_execution.workspace import call_key
from core.provenance import sha256_file
from core.transaction.models import OpStatus

MULTI_LIGAND = ("relationship-scoped operations are not supported yet: S5c executes exactly one ligand/cofactor "
                "relationship at a time")


def _target(ctx: ExecutionContext) -> AssemblyTarget:
    return ctx.target or AssemblyTarget()


def _abspath(res, aid: str) -> Path:
    return res.discovery.by_id(aid).abspath


def _one_pending(ctx: ExecutionContext, op: str):
    res = ctx.observation.resolution
    pend = [lr for lr in res.ligands if not lr.covered]
    if not pend:
        return Stop(StopReason.BLOCKED, f"{op}: no small molecule awaits preparation")
    if len(pend) > 1:
        names = [f"{lr.molecule.resname} {lr.molecule.resnum}" for lr in pend]
        return Stop(StopReason.UNSUPPORTED_OPERATION, f"{op}: {len(pend)} small molecules need preparation "
                    f"{names}; {MULTI_LIGAND}")
    return pend[0]


def _forcefield_dir(res) -> Union[Path, str]:
    topo = res.frontier_topology
    if topo is not None and len(topo.forcefield_dirs) == 1:
        return Path(topo.forcefield_dirs[0])
    if topo is None and len(res.forcefields) == 1:
        return _abspath(res, next(iter(res.forcefields)))
    return (f"{len(topo.forcefield_dirs) if topo is not None else len(res.forcefields)} force-field contexts; "
            "the component's reference force field is ambiguous")


# ═══════════════════════════════════════════════════════════════════════════════
# NORMALIZE + RESOLVE_ATOMTYPE_NAMESPACE
# ═══════════════════════════════════════════════════════════════════════════════

class PrepareParameterizationBinding(Binding):
    operation, kind = "NORMALIZE_LIGAND_PARAMETERIZATION", BindingKind.MUTATING
    covers = ("NORMALIZE_LIGAND_PARAMETERIZATION", "RESOLVE_ATOMTYPE_NAMESPACE")
    produces = ("prepare_ligand_parameterization",)

    def prepare(self, ctx):
        lr = _one_pending(ctx, self.operation)
        if isinstance(lr, Stop):
            return lr
        res, t = ctx.observation.resolution, _target(ctx).ligand
        if not lr.accepted_artifact or lr.accepted_moleculetype is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: the ligand parameterization is unresolved")
        aid, mt = lr.accepted_artifact, lr.accepted_moleculetype
        itp = _abspath(res, aid)
        name = None
        if generic_name(mt.name):
            if not t.moleculetype_name:
                return _decide(self.operation, parameter_decision(
                    "ligand.moleculetype_name", f"the parameterization uses the generic moleculetype name "
                    f"{mt.name!r}; which component identity (moleculetype/residue name)?"))
            name = t.moleculetype_name
        companion = None
        if not res.topologies[aid].inline_atomtypes:
            comp = res.companions.get(aid)
            if comp is None:
                return Stop(StopReason.BLOCKED, f"{self.operation}: {itp.name} has no inline [ atomtypes ] and no "
                            "companion atomtypes file proven by provenance")
            companion = _abspath(res, comp)
        ff = _forcefield_dir(res)
        if isinstance(ff, str):
            return _decide(self.operation, parameter_decision("forcefield", f"{ff}"))
        al = res.frontier_alignment
        refs = sorted({Path(b.source).resolve() for b in (al.blocks if al else []) if b.source}
                      - {itp.resolve()} - ({companion.resolve()} if companion else set()))
        if res.frontier.topology:
            refs.append(_abspath(res, res.frontier.topology).resolve())
        rel = ctx.workspace.rel
        request = {"ns_policy": t.namespace_policy, "moleculetype_name": name, "forcefield_dir": rel(ff),
                   "reference_topologies": [rel(p) for p in refs],
                   "companion_atomtypes": rel(companion) if companion else None}
        inputs = {"itp": itp, **({"companion_atomtypes": companion} if companion else {})}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"itp": ctx.workspace.artifact_path("ligand-parameterization", key, ".itp"),
                                  "atomtypes": ctx.workspace.artifact_path("ligand-parameterization", key,
                                                                           ".atomtypes.itp")},
                         data={"ff": ff, "refs": refs, "companion": companion, "name": name})

    def run(self, call, ctx):
        from core.ligand_ops.parameterization import prepare_ligand_parameterization
        d = call.data
        res = prepare_ligand_parameterization(
            call.inputs["itp"], call.outputs["itp"], call.outputs["atomtypes"], forcefield_dir=d["ff"],
            reference_topologies=d["refs"], ns_policy=call.request["ns_policy"], moleculetype_name=d["name"],
            companion_atomtypes=d["companion"], reuse=True)
        out = _outcome(ctx, res)
        out.message = (f"{res.moleculetype}: namespace {res.namespace_prefix!r}, {len(res.atomtype_renames)} "
                       f"atomtype renames; charge {res.total_charge_before_e} -> {res.total_charge_after_e} e; "
                       + out.message).strip("; ")
        return out


# ═══════════════════════════════════════════════════════════════════════════════
# TRANSFER_LIGAND_POSE + REPLACE_LIGAND_COORDINATES
# ═══════════════════════════════════════════════════════════════════════════════

class PlaceLigandBinding(Binding):
    operation, kind = "REPLACE_LIGAND_COORDINATES", BindingKind.MUTATING
    covers = ("TRANSFER_LIGAND_POSE", "REPLACE_LIGAND_COORDINATES")
    produces = ("place_ligand",)

    def prepare(self, ctx):
        from core.ligand_ops.mapping import MappingError, mapping_from_manifest, stale_bindings
        from core.ligand_ops.models import PoseTransferPolicy
        lr = _one_pending(ctx, self.operation)
        if isinstance(lr, Stop):
            return lr
        if not lr.accepted:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no accepted pose <-> parameterization relationship")
        m_ = ctx.observation.manifest
        try:
            mapping = mapping_from_manifest(m_, lr.accepted)          # the S1 correspondence, verbatim
        except MappingError as exc:
            return Stop(StopReason.BLOCKED, f"{self.operation}: {exc}")
        t = _target(ctx).ligand
        if mapping.method == "atom_order" and not t.allow_order_mapping:
            return Stop(StopReason.BLOCKED, f"{self.operation}: atom-order mapping requires "
                        "ligand.allow_order_mapping in the assembly target")
        gro = ctx.frontier_path("coordinates")
        itp, geo = Path(mapping.parameterization_topology.path), Path(mapping.parameterization_geometry.path)
        if gro is None or Path(mapping.pose.path).resolve() != gro.resolve():
            return Stale(f"the mapping's pose {mapping.pose.path} is not the current frontier coordinates")
        stale = stale_bindings(mapping, pose=gro, topology=itp, geometry=geo)
        if stale:
            return Stale("; ".join(stale))
        policy = PoseTransferPolicy(pose_transfer_threshold_nm=m_.options.get("pose_transfer_threshold_nm", 0.01),
                                    fit_threshold_nm=m_.options.get("fit_threshold_nm", 0.20))
        request = {"relationship": lr.accepted, "policy": policy.model_dump(mode="json"),
                   "velocity_policy": t.velocity_policy,
                   "mapping_fingerprints": [mapping.pose.digest, mapping.parameterization_topology.digest,
                                            mapping.parameterization_geometry.digest]}
        inputs = {"coordinates": gro, "parameterized_topology": itp, "parameterized_geometry": geo}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"coordinates": ctx.workspace.artifact_path("place-ligand", key, ".gro")},
                         data={"mapping": mapping, "policy": policy})

    def run(self, call, ctx):
        from core.ligand_ops.pose import place_ligand
        res = place_ligand(call.inputs["coordinates"], call.inputs["parameterized_geometry"],
                           call.inputs["parameterized_topology"], call.data["mapping"], call.outputs["coordinates"],
                           policy=call.data["policy"], velocity_policy=call.request["velocity_policy"], reuse=True)
        out = _outcome(ctx, res)
        tr = res.transfer
        if tr is not None:
            out.message = (f"{tr.decision}: direct {tr.direct_pose_rmsd_nm} nm, fit {tr.correspondence_fit_rmsd_nm} "
                           f"nm; ligand atoms {res.ligand_atoms_before} -> {res.ligand_atoms_after} "
                           f"({res.hydrogens_transferred} H); " + out.message).strip("; ")
        return out


# ═══════════════════════════════════════════════════════════════════════════════
# ASSEMBLE_TOPOLOGY
# ═══════════════════════════════════════════════════════════════════════════════

class AssembleTopologyBinding(Binding):
    """Branch from physical evidence only:

    * integrate — the frontier master reproduces every coordinate atom except exactly one
      uncovered residue, which is the single pending ligand;
    * compose   — no coherent master, the inferred alignment covers every atom, the ligand
      is the last block, one force-field context, one current definition per block and
      the ligand's companion atomtypes proven by provenance;
    * anything else stops (partial / ambiguous masters are never repaired by guessing)."""
    operation, covers, kind = "ASSEMBLE_TOPOLOGY", ("ASSEMBLE_TOPOLOGY",), BindingKind.MUTATING
    produces = ("integrate_ligand_topology",)

    def prepare(self, ctx):
        res = ctx.observation.resolution
        topo, al = res.frontier_topology, res.frontier_alignment
        gro = ctx.frontier_path("coordinates")
        if gro is None or al is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates / alignment")
        if topo is not None:
            return self._integrate(ctx, res, topo, al, gro)
        return self._compose(ctx, res, al, gro)

    # ── integrate ───────────────────────────────────────────────────────
    def _integrate(self, ctx, res, topo, al, gro):
        from analysis.campaign.structure.residue_classes import classify_resname
        protein_gap = [u for u in al.uncovered if classify_resname(u.get("resname", "")) == "amino_acid"]
        if protein_gap:
            return Stop(StopReason.UNSUPPORTED_OPERATION, f"{self.operation}: the protein is defined by component "
                        f"topologies that the existing master {res.record(res.frontier.topology).path} does not "
                        f"include yet ({len(protein_gap)} uncovered protein residue span(s)); integrating protein "
                        "components into an existing master is not implemented in this version")
        lr = _one_pending(ctx, self.operation)
        if isinstance(lr, Stop):
            return lr
        if al.mode != "declared" or al.count_discrepancies or len(al.uncovered) != 1 or not lr.accepted_artifact:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the frontier master topology is not "
                        f"'coherent except the ligand' ({al.status}: {al.detail}; uncovered "
                        f"{[(u['resname'], u['n_atoms']) for u in al.uncovered][:3]}) — not repaired automatically")
        lig = _abspath(res, lr.accepted_artifact)
        comp = res.companions.get(lr.accepted_artifact)
        if comp is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: the companion atomtypes of {lig.name} are not "
                        "proven by provenance")
        master = _abspath(res, res.frontier.topology)
        inputs = {"coordinates": gro, "master_topology": master, "ligand_itp": lig,
                  "ligand_atomtypes": _abspath(res, comp)}
        request = {"branch": "integrate_into_existing_master"}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"topology": ctx.workspace.artifact_path("assemble-topology", key, ".top")},
                         data={"branch": "integrate"})

    # ── compose ─────────────────────────────────────────────────────────
    def _compose(self, ctx, res, al, gro):
        from core.assembly.topology_alignment import equivalence_key
        if len(res.ligands) > 1:
            return Stop(StopReason.UNSUPPORTED_OPERATION, f"{self.operation}: {len(res.ligands)} small molecules; "
                        f"{MULTI_LIGAND}")
        if len(res.ligands) != 1:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no ligand to integrate")
        if al.mode != "inferred" or not al.consistent or al.uncovered or al.count_discrepancies:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: composition needs a complete inferred "
                        f"alignment ({al.mode} {al.status}: {al.detail})")
        names_here = {b.moleculetype for b in al.blocks}
        ignored: list[str] = []
        for tid in sorted(res.topologies):
            t_ = res.topologies[tid]
            rec = res.record(tid)
            if not t_.is_master or rec.status.value == "duplicate":
                continue
            if t_.missing_includes or any(t_.moleculetype(n) is None for n, _ in t_.molecules):
                # unresolvable: cannot be shown to describe this system — not selected, but reported
                ignored.append(f"{rec.path} ({rec.status.value}: {rec.status_reason}; missing includes "
                               f"{t_.missing_includes})")
                continue
            names = {n for n, _ in t_.molecules}
            if names and names <= names_here:   # claims to describe THIS system, yet does not reproduce it
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: master topology {rec.path} "
                            f"describes these molecules but does not reproduce the coordinates "
                            f"({rec.status_reason}) — conflicting master, not repaired automatically")
        lr = res.ligands[0]
        lig_name = lr.covering_moleculetype
        if not al.blocks or al.blocks[-1].moleculetype != lig_name:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the ligand {lig_name} is not the last "
                        f"coordinate block {[b.moleculetype for b in al.blocks]}; composition would reorder atoms")
        ff = _forcefield_dir(res)
        if isinstance(ff, str):
            return _decide(self.operation, parameter_decision("forcefield", ff))
        includes, molecules = [], []
        for b in al.blocks[:-1]:
            defs = {equivalence_key(mt) for _, mt in res.library if mt.name == b.moleculetype}
            current = current_definitions(res, b.moleculetype)
            if len(defs) > 1 and len(current) != 1:
                return _decide(self.operation, parameter_decision(
                    "topology", f"several non-equivalent definitions of {b.moleculetype}: which one?"))
            if not b.source:
                return Stop(StopReason.BLOCKED, f"{self.operation}: {b.moleculetype} has no defining file")
            src = Path(b.source).resolve()
            if src not in includes:
                includes.append(src)
            molecules.append((b.moleculetype, b.matched_count))
        defs = current_definitions(res, lig_name)
        if len(defs) != 1:
            return _decide(self.operation, parameter_decision(
                "ligand", f"{len(defs)} current definitions of {lig_name}: which parameterization?"))
        lig_aid = defs[0]
        comp = res.companions.get(lig_aid)
        if comp is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: the companion atomtypes of "
                        f"{res.record(lig_aid).path} are not proven by provenance (run its preparation)")
        t = _target(ctx)
        extra: list[Path] = []
        decisions = []
        if t.solvent.mode == "explicit":
            for field, value, what in (("solvent.water_include", t.solvent.water_include, "water model"),
                                       ("ions.include", t.ions.include, "ion definitions")):
                if not value:
                    decisions.append(parameter_decision(field, f"which {what} include does the composed master "
                                                        "topology need (path relative to the project root)?"))
                elif not (ctx.root / value).is_file():
                    decisions.append(parameter_decision(field, f"{value!r} does not exist"))
                else:
                    extra.append((ctx.root / value).resolve())
        if decisions:
            return _decide(self.operation, *decisions)
        art = ctx.workspace.artifacts.resolve()

        def rel(p: Path) -> str:
            return Path(os.path.relpath(Path(p).resolve(), art)).as_posix()

        compose = {"forcefield_include": rel(Path(ff) / "forcefield.itp"),
                   "moleculetype_includes": [rel(p) for p in includes], "molecules": molecules,
                   "solvent_ion_includes": [rel(p) for p in extra]}
        inputs = {"coordinates": gro, "ligand_itp": _abspath(res, lig_aid), "ligand_atomtypes": _abspath(res, comp),
                  **{f"include_{k}": p for k, p in enumerate(includes + extra)}}
        request = {"branch": "compose_master_from_resolved_components", "compose": compose}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"topology": ctx.workspace.artifact_path("assemble-topology", key, ".top")},
                         data={"branch": "compose", "compose": compose,
                               "evidence": {"frontier_master": None, "alignment": f"{al.mode} {al.status}",
                                            "blocks": [(b.moleculetype, b.matched_count) for b in al.blocks],
                                            "ligand_last": True, "forcefield": rel(ff),
                                            "companion": res.record(comp).path,
                                            "unresolvable_masters_ignored": ignored}})

    def run(self, call, ctx):
        from core.ligand_ops.topology import compose_master_from_resolved_components, integrate_into_existing_master
        if call.data["branch"] == "integrate":
            master = relocate_input_topology(ctx, call.inputs["master_topology"])
            if isinstance(master, OperationOutcome):
                return master
            res = integrate_into_existing_master(call.inputs["coordinates"], master, call.inputs["ligand_itp"],
                                                 call.inputs["ligand_atomtypes"], call.outputs["topology"], reuse=True)
        else:
            from core.ligand_ops.models import ComposeMasterRequest
            res = compose_master_from_resolved_components(
                call.inputs["coordinates"], ComposeMasterRequest(**call.data["compose"]), call.inputs["ligand_itp"],
                call.inputs["ligand_atomtypes"], call.outputs["topology"], reuse=True)
        out = _outcome(ctx, res)
        ignored = (call.data.get("evidence") or {}).get("unresolvable_masters_ignored") or []
        out.message = (f"{res.mode}: {res.moleculetype} (ligand {res.ligand_charge_e} e, system "
                       f"{res.system_net_charge_e} e); "
                       + "".join(f"ignored unresolvable master {m}; " for m in ignored) + out.message).strip("; ")
        return out
