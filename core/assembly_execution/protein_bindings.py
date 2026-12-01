"""Real binding for protein topology generation (S6a).

    GENERATE_PROTEIN_TOPOLOGY -> core.gromacs.protein_topology.generate_protein_topology

``prepare`` is read-only: it inspects the frontier PDB, resolves the force field and every
pdb2gmx choice from the explicit ``protein_topology`` target, and returns a Decision (zero
writes) for each choice the structure makes necessary and the target leaves open.  ``run``
performs exactly one transaction.  The generated coordinates supersede the source PDB through
the operation's verified provenance sidecar; the effect (``protein_topology`` satisfied) is
re-observed, never asserted.

The force field is never defaulted: explicit target, else the single force field already
demonstrated by the project's existing topologies, else a Decision.
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Optional, Union

from core.assembly.target import AssemblyTarget
from core.assembly_execution.bindings import Binding, BindingKind, BoundCall, Stop, parameter_decision
from core.assembly_execution.models import StopReason
from core.assembly_execution.real_bindings import _decide, _outcome
from core.assembly_execution.workspace import call_key
from core.provenance import gromacs_data_prefix, sha256_file

OPERATION = "GENERATE_PROTEIN_TOPOLOGY"


def _target(ctx) -> AssemblyTarget:
    return ctx.target or AssemblyTarget()


def _available_forcefields(root: Path, data: Optional[Path]) -> list[Path]:
    out = sorted(d for d in root.glob("*.ff") if (d / "forcefield.itp").is_file())
    if data is not None:
        out += sorted(d for d in Path(data).glob("*.ff") if (d / "forcefield.itp").is_file())
    return out


def demonstrated_forcefields(ctx) -> list[Path]:
    """Force-field directories the project's existing (active) topologies include."""
    res = ctx.observation.resolution
    dirs = set()
    for aid, topo in res.topologies.items():
        rec = res.record(aid)
        if rec.status.value in ("superseded", "simulation_product", "duplicate"):
            continue
        dirs.update(Path(d).resolve() for d in topo.forcefield_dirs)
    return sorted(dirs)


def resolve_forcefield(ctx) -> Union[tuple[str, Path, str], Stop]:
    """(name, directory, evidence) or a Stop."""
    from core.gromacs.pdb_inspect import resolve_forcefield_dir
    t = _target(ctx).protein_topology
    data = gromacs_data_prefix()
    project = sorted(d for d in ctx.root.glob("*.ff") if (d / "forcefield.itp").is_file())
    if t.forcefield_dir:
        d = (ctx.root / t.forcefield_dir).resolve()
        if not (d / "forcefield.itp").is_file() or not d.name.endswith(".ff"):
            return Stop(StopReason.PRECONDITION_FAILED, f"{OPERATION}: protein_topology.forcefield_dir "
                        f"{t.forcefield_dir!r} is not a force-field directory")
        name = d.name[:-3]
        if t.forcefield and t.forcefield.removesuffix(".ff") != name:
            return Stop(StopReason.PRECONDITION_FAILED, f"{OPERATION}: protein_topology.forcefield "
                        f"{t.forcefield!r} disagrees with forcefield_dir {t.forcefield_dir!r}")
        return name, d, "assembly target (protein_topology.forcefield_dir)"
    if t.forcefield:
        name = t.forcefield.removesuffix(".ff")
        found = resolve_forcefield_dir(name, project, data)
        if not found:
            return Stop(StopReason.PRECONDITION_FAILED, f"{OPERATION}: force field {name!r} not found in the "
                        f"project root or the GROMACS library")
        if len(found) > 1:
            return _decide(OPERATION, parameter_decision(
                "protein_topology.forcefield_dir", f"{name!r} exists both in the project and in the GROMACS "
                "library; which directory?",
                [{"key": os.path.relpath(d, ctx.root), "label": str(d)} for d in found]))
        return name, found[0].resolve(), "assembly target (protein_topology.forcefield)"
    shown = demonstrated_forcefields(ctx)
    if len(shown) == 1:
        return shown[0].name[:-3], shown[0], ("inherited: the only force field the project's existing "
                                              f"topologies include ({shown[0]})")
    avail = shown or _available_forcefields(ctx.root, data)
    why = (f"the existing topologies include several force fields {[d.name for d in shown]}" if shown else
           "no existing topology demonstrates one")
    return _decide(OPERATION, parameter_decision(
        "protein_topology.forcefield", f"which force field parameterizes the protein? ({why}; SimForge "
        "never picks the first installed one, the GROMACS default or a protocol default)",
        [{"key": d.name[:-3], "label": str(d)} for d in avail]))


class GenerateProteinTopologyBinding(Binding):
    operation, covers, kind = OPERATION, (OPERATION,), BindingKind.MUTATING
    produces = ("generate_protein_topology",)

    def prepare(self, ctx):
        from core.gromacs.models import ProteinTopologyRequest
        from core.gromacs.protein_topology import plan_protein, request_violations
        res = ctx.observation.resolution
        src = ctx.frontier_path("coordinates")
        if src is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        if src.suffix.lower() not in (".pdb", ".ent"):
            return Stop(StopReason.UNSUPPORTED_OPERATION, f"{self.operation}: the frontier is {src.name}; S6a "
                        "generates protein topologies from PDB only (GRO/mmCIF carry no reliable chain, TER "
                        "or altloc evidence — chain boundaries are never inferred)")
        # An existing frontier master that leaves the protein uncovered describes the other
        # components (membrane / ligand): the protein is generated as components next to it and
        # the master is neither edited nor competed with (ASSEMBLE_TOPOLOGY integrates later).
        master = res.frontier_topology
        if master is not None:
            from core.assembly.classify import moleculetype_kind
            claimed = [n for n, _ in master.molecules if master.moleculetype(n) is not None
                       and moleculetype_kind(master.moleculetype(n)) == "protein"]
            if claimed:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the frontier master "
                            f"{res.record(res.frontier.topology).path} declares protein moleculetypes {claimed[:4]} "
                            "that do not reproduce the protein — never regenerated over")
        ff = resolve_forcefield(ctx)
        if isinstance(ff, Stop):
            return ff
        ff_name, ff_dir, ff_evidence = ff
        if master is not None:
            master_ffs = sorted({Path(d).resolve() for d in master.forcefield_dirs})
            if master_ffs != [Path(ff_dir).resolve()]:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the protein force field {ff_dir} "
                            f"is not the one the existing system master uses ({[str(d) for d in master_ffs]}); "
                            "components of one system must share one force field")
        t = _target(ctx).protein_topology
        plan = plan_protein(src, ff_dir, t.altloc)
        unsupported = [d for d in plan.diagnostics if d["kind"] == "unsupported"]
        precondition = [d for d in plan.diagnostics if d["kind"] == "precondition"]
        altloc_dec = [d for d in plan.diagnostics if d["kind"] == "decision"]

        def where(d):
            return d["reason"] + (f" [{d['chain']}:{d['residue_number']} {d['residue_name']}]" if "chain" in d else "")
        if unsupported:
            unknown = [d for d in unsupported if "unknown to the force field" in d["reason"]]
            reason = StopReason.EXTERNAL_REQUIRED if unknown and len(unknown) == len(unsupported) \
                else StopReason.UNSUPPORTED_OPERATION
            return Stop(reason, f"{self.operation}: " + "; ".join(where(d) for d in unsupported[:12]))
        if precondition:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: "
                        + "; ".join(where(d) for d in precondition[:12]))
        decisions = []
        if altloc_dec or (t.altloc is None and plan.structure.altloc_atoms):
            decisions.append(parameter_decision(
                "protein_topology.altloc", "the structure carries alternate locations ("
                + "; ".join(d["reason"] for d in altloc_dec[:4] or [{"reason": f"{len(plan.structure.altloc_atoms)} atoms"}])
                + "); which conformer (an altloc letter, or highest_occupancy)? GROMACS would silently keep one"))
        if plan.keep is None:
            return _decide(self.operation, *decisions)
        if t.hydrogens is None and plan.has_hydrogens:
            decisions.append(parameter_decision(
                "protein_topology.hydrogens", "the input carries hydrogens: preserve them or rebuild all "
                "(-ignh)?", [{"key": "preserve", "label": "preserve"}, {"key": "rebuild", "label": "rebuild"}]))
        if t.termini is None:
            decisions.append(parameter_decision(
                "protein_topology.termini", f"terminus states for chains {[c.label for c in plan.chains]} "
                "(charged | neutral | explicit with terminus_choices)?",
                [{"key": k, "label": k} for k in ("charged", "neutral", "explicit")]))
        his_policy = t.histidines
        if his_policy is None:
            if plan.his_generic:
                decisions.append(parameter_decision(
                    "protein_topology.histidines", f"{len(plan.his_generic)} histidine(s) without a protonation "
                    f"state in the input ({plan.his_generic[:6]}): from_input_names | hbond_network (GROMACS "
                    "H-bond rule, explicit opt-in) | explicit (histidine_states)?",
                    [{"key": k, "label": k} for k in ("hbond_network", "explicit")]))
            else:
                his_policy = "from_input_names" if plan.his_named else "not_applicable"
        tit_policy = t.titratable
        if tit_policy is None:
            if plan.titratable_generic:
                decisions.append(parameter_decision(
                    "protein_topology.titratable", f"{len(plan.titratable_generic)} titratable residue(s) "
                    f"(LYS/ARG/ASP/GLU): standard ({ff_name} default charged states) | explicit "
                    "(titratable_states)?", [{"key": k, "label": k} for k in ("standard", "explicit")]))
            else:
                tit_policy = "not_applicable"
        same = [c for c in plan.ss_candidates if c[3]]
        ss_policy = t.disulfides
        if ss_policy is None:
            if same:
                decisions.append(parameter_decision(
                    "protein_topology.disulfides", f"{len(same)} geometrically plausible disulfide(s) "
                    f"{[(a, b, d) for a, b, d, _ in same[:6]]}: none | geometric (GROMACS specbond rule) | "
                    "explicit (disulfide_pairs)?", [{"key": k, "label": k} for k in ("none", "geometric", "explicit")]))
            else:
                ss_policy = "not_applicable"
        if t.posre is None:
            decisions.append(parameter_decision(
                "protein_topology.posre", "write position-restraint ITPs for the protein chains (true | false)?",
                [{"key": "true", "label": "true"}, {"key": "false", "label": "false"}]))
        extra: list[str] = []
        tgt = _target(ctx)
        art = ctx.workspace.artifacts.resolve()
        if tgt.solvent.mode == "explicit" and master is None:     # the protein master is the system master
            for fld, value, what in (("solvent.water_include", tgt.solvent.water_include, "water model"),
                                     ("ions.include", tgt.ions.include, "ion definitions")):
                if not value:
                    decisions.append(parameter_decision(fld, f"which {what} include does the generated master "
                                                        "topology need (path relative to the project root)?"))
                elif (ctx.root / value).is_file():
                    extra.append(Path(os.path.relpath((ctx.root / value).resolve(), art)).as_posix())
                elif (Path(ff_dir).parent / value).is_file():
                    extra.append(value)                         # library-relative (e.g. oplsaa.ff/spce.itp)
                else:
                    decisions.append(parameter_decision(fld, f"{value!r} does not exist"))
        water_model = None
        if plan.layout is not None and plan.layout.waters:
            # Structural waters need hydrogens: pdb2gmx builds them with -water <model> and then
            # includes <ff>/<model>.itp itself.  The model is the target's water definition
            # (solvent.water_include, a file of this force field), never guessed; one water model
            # describes structural and bulk water.
            inc = tgt.solvent.water_include
            if not inc:
                decisions.append(parameter_decision(
                    "solvent.water_include", f"{len(plan.layout.waters)} structural water residue(s) in the input "
                    "need hydrogens from a water model: which water include of the force field?"))
            elif Path(inc).parent.as_posix() != f"{ff_name}.ff" or not (Path(ff_dir) / Path(inc).name).is_file():
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: structural waters are built by "
                            f"pdb2gmx with a water model of {ff_name}.ff, but solvent.water_include {inc!r} is "
                            "not one of its files; one water model describes structural and bulk water")
            else:
                water_model = Path(inc).stem
                if tgt.solvent.water_model and tgt.solvent.water_model != water_model:
                    return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: solvent.water_model "
                                f"{tgt.solvent.water_model!r} disagrees with solvent.water_include {inc!r}")
        if decisions:
            return _decide(self.operation, *decisions)
        req = ProteinTopologyRequest(
            forcefield=ff_name, forcefield_dir=str(ff_dir), hydrogens=t.hydrogens or "preserve", altloc=t.altloc,
            termini=t.termini, terminus_choices=dict(t.terminus_choices), histidines=his_policy,
            histidine_states=dict(t.histidine_states), titratable=tit_policy,
            titratable_states=dict(t.titratable_states), disulfides=ss_policy,
            disulfide_pairs=[tuple(p) for p in t.disulfide_pairs], posre=bool(t.posre), extra_includes=extra,
            system_master=master is None, structural_water_model=water_model)
        bad = request_violations(plan, req)
        if bad:
            return _decide(self.operation, *[parameter_decision(f"protein_topology.{v.field}", v.message)
                                             for v in bad])
        request = req.model_dump(mode="json")
        key = call_key(self.operation, request, {"structure": sha256_file(src) or ""})
        prefix = ctx.workspace.artifact_path(self.operation, key, ".gro").stem
        from core.gromacs.protein_topology import _output_names
        names = _output_names(prefix, plan, req)
        outputs = {"coordinates" if r == "output_coordinates" else "topology" if r == "output_topology" else r:
                   ctx.workspace.artifacts / n for r, n in names.items()}
        mode = "system master" if master is None else (
            f"components beside the existing master {res.record(res.frontier.topology).path} (left unmodified)")
        return BoundCall(operation=self.operation, request=request, inputs={"structure": src}, key=key,
                         outputs=outputs, data={"request": req, "prefix": prefix, "forcefield_evidence": ff_evidence,
                               "mode": mode})

    def run(self, call, ctx):
        from core.gromacs.protein_topology import generate_protein_topology
        ctx.workspace.artifacts.mkdir(parents=True, exist_ok=True)
        res = generate_protein_topology(call.inputs["structure"], call.data["request"], ctx.workspace.artifacts,
                                        call.data["prefix"], reuse=True)
        out = _outcome(ctx, res)
        chains = ", ".join(f"{c.chain}:{c.moleculetype}({c.start_terminus}/{c.end_terminus})" for c in res.chains)
        out.message = (f"{res.forcefield} [{call.data['forcefield_evidence']}]; {call.data['mode']}; chains {chains}; "
                       f"termini from {res.termini_source}; structural waters {len(res.structural_waters)}; "
                       f"histidines {res.histidines}; disulfides {res.disulfides}; net charge {res.net_charge_e}; "
                       + out.message).strip("; ")
        return out
