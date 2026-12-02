"""Real bindings for the pre-solvation ligand path (S5c).

    NORMALIZE_LIGAND_PARAMETERIZATION + RESOLVE_ATOMTYPE_NAMESPACE
        -> core.ligand_ops.prepare_ligand_parameterization   (one transaction)
    TRANSFER_LIGAND_POSE + REPLACE_LIGAND_COORDINATES
        -> core.ligand_ops.place_ligand                      (one transaction)
    (ASSEMBLE_TOPOLOGY is component-agnostic since S6a2: core.assembly_execution.topology_bindings)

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

from pathlib import Path
from typing import Union

from core.assembly.adapters.topology import atom_mass
from core.assembly.classify import generic_name
from core.assembly.resolve import ligand_atomtypes
from core.assembly.target import AssemblyTarget
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Stale, Stop, parameter_decision,
)
from core.assembly_execution.models import StopReason
from core.assembly_execution.real_bindings import _decide, _outcome
from core.assembly_execution.workspace import call_key
from core.provenance import sha256_file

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
    from core.assembly.resolve import system_forcefield
    topo = res.frontier_topology
    if topo is not None and len(topo.forcefield_dirs) == 1:
        return Path(topo.forcefield_dirs[0])
    if topo is None and len(res.forcefields) == 1:
        return _abspath(res, next(iter(res.forcefields)))
    if topo is None and not res.forcefields:
        d, _, why = system_forcefield(res)
        return d if d is not None else f"{why}; the component's reference force field is unknown"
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
        # a topology without its own masses: the same atomtypes the resolution identified it with
        res, aid, ref_types = ctx.observation.resolution, lr.accepted_artifact, None
        own = res.topologies[aid].atomtypes
        missing = sorted({a.atype for a in lr.accepted_moleculetype.atoms if atom_mass(a, own) is None})
        if missing:
            system = ligand_atomtypes(res, aid)
            ref_types = {k: system[k] for k in missing if k in system}
            request["reference_masses"] = {k: (system[k].mass if k in system else None) for k in missing}
        inputs = {"coordinates": gro, "parameterized_topology": itp, "parameterized_geometry": geo}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs={"coordinates": ctx.workspace.artifact_path("place-ligand", key, ".gro")},
                         data={"mapping": mapping, "policy": policy, "reference_atomtypes": ref_types})

    def run(self, call, ctx):
        from core.ligand_ops.pose import place_ligand
        res = place_ligand(call.inputs["coordinates"], call.inputs["parameterized_geometry"],
                           call.inputs["parameterized_topology"], call.data["mapping"], call.outputs["coordinates"],
                           policy=call.data["policy"], velocity_policy=call.request["velocity_policy"], reuse=True,
                           reference_atomtypes=call.data["reference_atomtypes"])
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


# ASSEMBLE_TOPOLOGY is component-agnostic since S6a2 (core.assembly_execution.topology_bindings);
# re-exported here for existing imports.
from core.assembly_execution.topology_bindings import AssembleTopologyBinding  # noqa: E402,F401
