"""Real bindings for the simulation box (S5d).

    NORMALIZE_BOX -> core.gromacs.box.set_box   (one transaction: box vectors + explicit placement)
    VALIDATE_BOX  -> read-only: generic validity + explicit target compliance (attestation)

Only an explicit ``BoxTarget`` can make the box change; ``preserve`` never mutates.
The request is derived from the target and the *observed* system (membrane normal,
lateral vectors, solute extent), never from historical numbers.  ``recenter`` is a
required reproducibility choice whenever the box is mutated (Decision if absent).
Mutating the box of an already solvated system is refused: it would open gaps or
overlaps in the solvent.  The topology is never touched (coordinates-only lineage).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from core.assembly.box import generic_validity, membrane_normal_axis, required_box, target_compliance
from core.assembly.models import FacetStatus
from core.assembly.target import AssemblyTarget
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Stop, parameter_decision,
)
from core.assembly_execution.evidence import make_attestation
from core.assembly_execution.models import OperationOutcome, StopReason
from core.assembly_execution.real_bindings import _decide, _outcome
from core.assembly_execution.workspace import call_key
from core.provenance import sha256_file
from core.transaction.models import OpStatus

VALIDATOR = "core.assembly.box/1"


def _target(ctx: ExecutionContext) -> AssemblyTarget:
    return ctx.target or AssemblyTarget()


def _preflight_cutoff(ctx: ExecutionContext) -> Optional[float]:
    """max(rlist, rcoulomb, rvdw) of the target's preflight MDP, when one is declared."""
    mdp = _target(ctx).preflight.mdp
    if not mdp or not (ctx.root / mdp).is_file():
        return None
    from core.gromacs.commands import parse_mdp
    vals = parse_mdp((ctx.root / mdp).read_text())
    cut = [float(vals[k]) for k in ("rlist", "rcoulomb", "rvdw") if k in vals]
    return max(cut) if cut else None


class NormalizeBoxBinding(Binding):
    operation, covers, kind = "NORMALIZE_BOX", ("NORMALIZE_BOX",), BindingKind.MUTATING
    produces = ("set_box",)

    def prepare(self, ctx):
        res = ctx.observation.resolution
        view, comp = res.frontier_view, res.frontier_comp
        gro = ctx.frontier_path("coordinates")
        b = _target(ctx).box
        if view is None or gro is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        if b.mode == "preserve":
            return Stop(StopReason.BLOCKED, f"{self.operation}: the box is invalid but the target preserves it "
                        f"({ctx.state.facets['box_valid'].detail}); state an explicit box target")
        if comp is not None and comp.water_molecules:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the system is already solvated "
                        f"({comp.water_molecules} waters); changing its box would open gaps or overlaps in the "
                        "solvent — not supported")
        if b.recenter is None:
            return _decide(self.operation, parameter_decision(
                "box.recenter", "how is the system placed in the new box (none | geometric | "
                "preserve_box_center)? — a reproducibility choice, physically equivalent under PBC",
                [{"key": k, "label": k} for k in ("none", "geometric", "preserve_box_center")]))
        L = view.box_lengths()
        if L is None:
            return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the coordinates carry no box")
        axis = membrane_normal_axis(view, L)
        policy = "allow_lateral_change" if b.allow_lateral_change else "normal_axis_only"
        from core.gromacs.models import BoxRequest
        if b.mode == "padding":
            if axis is not None and not b.allow_lateral_change:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: generic padding would resize the "
                            f"lateral dimensions of the membrane (normal {'xyz'[axis]}); use normal_axis_only or "
                            "set box.allow_lateral_change")
            if b.recenter != "geometric":
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: padding places the solute at the "
                            "box centre (recenter must be 'geometric')")
            req = BoxRequest(mode="distance", distance_nm=b.padding_nm, box_type="rectangular",
                             recenter="geometric", membrane_policy=policy)
        else:
            want, why = required_box(view, L, b.mode, vectors=b.vectors_nm, normal_length=b.normal_length_nm,
                                     normal_padding=b.normal_padding_nm)
            if want is None:
                return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: {why}")
            if axis is not None and not b.allow_lateral_change:
                lateral = [a for a in range(3) if a != axis and abs(want[a] - L[a]) > b.tolerance_nm]
                if lateral:
                    return Stop(StopReason.PRECONDITION_FAILED, f"{self.operation}: the target would change the "
                                f"membrane lateral axes {['xyz'[a] for a in lateral]} without box.allow_lateral_change")
            req = BoxRequest(mode="vectors", vectors_nm=tuple(round(float(x), 5) for x in want),
                             recenter=b.recenter, membrane_policy=policy)
        request = req.model_dump(mode="json")
        key = call_key(self.operation, request, {"coordinates": sha256_file(gro) or ""})
        return BoundCall(operation=self.operation, request=request, inputs={"coordinates": gro}, key=key,
                         outputs={"coordinates": ctx.workspace.artifact_path("normalize-box", key, ".gro")},
                         data={"request": req, "membrane_normal": None if axis is None else "xyz"[axis]})

    def run(self, call, ctx):
        from core.gromacs.box import set_box
        res = set_box(call.inputs["coordinates"], call.outputs["coordinates"], call.data["request"], reuse=True)
        out = _outcome(ctx, res)
        out.message = (f"{res.request.get('mode')} box {res.box_before_nm[:3] if res.box_before_nm else None} -> "
                       f"{res.box_after_nm[:3] if res.box_after_nm else None} nm; recenter={res.recenter}, "
                       f"translation {res.requested_translation_nm} (observed {res.translation_nm}); membrane normal "
                       f"{res.membrane_normal_axis}; " + out.message).strip("; ")
        return out


class ValidateBoxBinding(Binding):
    """Read-only.  Reports generic validity and explicit target compliance separately; the
    facet is SATISFIED only when both hold (compliance is vacuous without a box target)."""
    operation, covers, kind = "VALIDATE_BOX", ("VALIDATE_BOX",), BindingKind.VALIDATING
    attestable_facets = frozenset({"box_valid"})

    def prepare(self, ctx):
        if ctx.frontier_path("coordinates") is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        return BoundCall(operation=self.operation, request=_target(ctx).box.model_dump(mode="json"),
                         inputs={"coordinates": ctx.frontier_path("coordinates")})

    def run(self, call, ctx):
        res = ctx.observation.resolution
        view, al, topo = res.frontier_view, res.frontier_alignment, res.frontier_topology
        b = _target(ctx).box
        L = view.box_lengths()
        molecules = None
        if al is not None and topo is not None and al.consistent:
            molecules = []
            for blk in al.blocks:
                mt = topo.moleculetype(blk.moleculetype)
                if mt is None or not mt.bonds:
                    continue
                for k in range(blk.matched_count):
                    molecules.append((blk.start + k * blk.atoms_per_molecule, mt.bonds))
        cutoff = b.cutoff_nm or _preflight_cutoff(ctx)
        generic, criteria = generic_validity(view, L, cutoff_nm=cutoff, molecules=molecules)
        compliant, why = target_compliance(view, L, b.mode, b.tolerance_nm, vectors=b.vectors_nm,
                                           normal_length=b.normal_length_nm, normal_padding=b.normal_padding_nm)
        ok = generic and compliant is not False
        att = make_attestation(
            ctx.frontier, "box_valid", FacetStatus.SATISFIED if ok else FacetStatus.INCONSISTENT,
            validator=VALIDATOR, validator_version="1",
            request={"box_target": b.model_dump(mode="json")} if b.mode != "preserve" else {},
            summary={"generic_valid": generic, "target_compliant": compliant, "target_detail": why,
                     "criteria": criteria, "box_nm": None if L is None else [round(float(x), 5) for x in L],
                     "cutoff_nm": cutoff})
        return OperationOutcome(status=OpStatus.SUCCEEDED, changed=False, attestations=[att.model_dump(mode="json")],
                                message=f"generic_valid={generic}, target_compliant={compliant}")
