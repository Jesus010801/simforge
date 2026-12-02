"""Real bindings for the post-topology tail (S5b).

    (ligand path: see ``ligand_bindings``)
    SOLVATE                       -> core.gromacs.solvate.solvate
    VALIDATE_MEMBRANE_CORE_WATER  -> core.membrane_ops.classify_membrane_water   (read-only)
    CLEAN_MEMBRANE_CORE_WATER     -> core.membrane_ops.clean_membrane_water
    ADD_IONS                      -> core.gromacs.ions.add_ions
    VALIDATE_ION_STATE            -> ion conformance to the assembly target       (read-only)
    GROMPP_PREFLIGHT              -> core.gromacs.preflight.grompp_preflight      (read-only)

A binding only translates the ONE operation the planner selected into ONE
primitive call; it never sequences anything.  Every scientific parameter comes
from the active frontier or the ``AssemblyTarget``; a missing or ambiguous
choice is a Decision, never a default.  Mutating primitives write only into
``.simforge/assembly/artifacts/`` under deterministic names; a topology that
lives elsewhere is first relocated there (quoted includes rewritten and
verified, see ``includes``) so the primitives' own include checks hold and
nothing depends on the working directory.

Primitive modules are imported lazily inside ``run`` so that the CLI does not
load GROMACS / SciPy machinery until an operation actually executes.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Optional, Union

from core.assembly.attestations import BoundFingerprint
from core.assembly.models import FacetStatus
from core.assembly.target import SIMFORGE_DEFAULT_IONIZATION, AssemblyTarget
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Registry, Stop, default_registry, parameter_decision,
)
from core.assembly_execution.evidence import make_attestation
from core.assembly_execution.includes import relocate_topology, verify_written
from core.assembly_execution.models import OperationOutcome, StopReason
from core.assembly_execution.workspace import call_key
from core.provenance import gromacs_data_prefix, sha256_file
from core.transaction.models import OpStatus

AVOGADRO_PER_NM3_L = 0.602214076


# ═══════════════════════════════════════════════════════════════════════════════
# shared helpers
# ═══════════════════════════════════════════════════════════════════════════════

def _target(ctx: ExecutionContext) -> AssemblyTarget:
    return ctx.target or AssemblyTarget()


def _frontier_pair(ctx: ExecutionContext, op: str) -> Union[tuple[Path, Path], Stop]:
    gro, top = ctx.frontier_path("coordinates"), ctx.frontier_path("topology")
    if gro is None or top is None:
        return Stop(StopReason.BLOCKED, f"{op}: the active frontier has no coordinates + master topology pair")
    if gro.suffix.lower() != ".gro":
        return Stop(StopReason.BLOCKED, f"{op}: GROMACS primitives need .gro coordinates (frontier: {gro.name})")
    return gro, top


def _decide(op: str, *decisions: dict) -> Stop:
    return Stop(StopReason.DECISION_REQUIRED, f"{op}: " + "; ".join(d["question"] for d in decisions),
                decisions=list(decisions))


def _outputs(ctx: ExecutionContext, op: str, key: str) -> dict[str, Path]:
    return {"coordinates": ctx.workspace.artifact_path(op, key, ".gro"),
            "topology": ctx.workspace.artifact_path(op, key, ".top")}


def _outcome(ctx: ExecutionContext, result, *, facts: Optional[list] = None) -> OperationOutcome:
    msg = "; ".join([v.message for v in result.preconditions]
                    + [w for w in result.warnings if not w.startswith("reuse not possible")])[:2000]
    return OperationOutcome(
        status=result.status, changed=result.changed, message=msg, result=result.model_dump(mode="json"),
        outputs=[{"role": o.role, "path": ctx.workspace.rel(Path(o.path)), "sha256": o.sha256}
                 for o in result.outputs],
        output_facts=facts or [], staging_dir=result.staging_dir)


def relocate_input_topology(ctx: ExecutionContext, top: Path) -> Union[Path, OperationOutcome]:
    """The frontier topology as a file inside ``artifacts/`` (where the primitives write
    their outputs).  Written once per content (hidden ``.input-<sha12>.top`` + its own
    provenance sidecar; never a frontier candidate); every quoted include is verified
    to resolve to the same fingerprinted file."""
    from core.transaction.files import Staging, commit, default_provenance_path, fingerprint
    from core.transaction.models import Check, OperationResult
    art = ctx.workspace.artifacts
    if top.parent.resolve() == art.resolve():
        check = relocate_topology(top, top, search_dirs=[d for d in [gromacs_data_prefix()] if d])
        if not check.ok:
            return OperationOutcome(status=OpStatus.PRECONDITION_FAILED, changed=False,
                                    message="workspace topology includes: " + "; ".join(check.problems))
        return top
    probe = art / ".input-probe.top"
    rep = relocate_topology(top, probe, search_dirs=[d for d in [gromacs_data_prefix()] if d])
    if not rep.ok:
        return OperationOutcome(status=OpStatus.PRECONDITION_FAILED, changed=False,
                                message="cannot relocate the topology: " + "; ".join(rep.problems))
    digest = hashlib.sha256(rep.text.encode()).hexdigest()
    dest = art / f".input-{digest[:12]}.top"
    if dest.is_file() and sha256_file(dest) == digest:
        return dest
    res = OperationResult(operation="relocate_topology", status=OpStatus.SUCCEEDED,
                          request={"source": ctx.workspace.rel(top), "destination_dir": ctx.workspace.rel(art),
                                   "rewrites": [{"line": r.line, "spec": r.spec, "rewritten": r.rewritten,
                                                 "action": r.action, "target_sha256": r.sha256}
                                                for r in rep.rewrites]},
                          inputs=[fingerprint("topology", top)])
    st = Staging(art, "relocate_topology")
    st.write("topol.top", rep.text)
    res.checks.append(Check(name="includes_verified", passed=all(r.verified for r in rep.rewrites
                                                                 if r.action in ("rewritten", "unchanged"))))
    res = commit(res, st, {"topol.top": ("topology", dest)}, default_provenance_path(dest))
    if res.status != OpStatus.SUCCEEDED:
        return OperationOutcome(status=res.status, changed=False, message="topology relocation failed: "
                                + "; ".join(res.warnings), staging_dir=res.staging_dir)
    problems = verify_written(dest, rep)
    if problems:
        return OperationOutcome(status=OpStatus.FAILED, changed=False,
                                message="relocated topology does not resolve: " + "; ".join(problems))
    return dest


# ═══════════════════════════════════════════════════════════════════════════════
# SOLVATE
# ═══════════════════════════════════════════════════════════════════════════════

def _water_templates(mt) -> list[str]:
    """GROMACS library templates whose molecules match ``mt`` structurally
    (atoms per molecule, atom names in order, residue name = moleculetype)."""
    from core.gromacs import checks as C
    data = gromacs_data_prefix()
    out = []
    for p in sorted(Path(data).glob("*.gro")) if data else []:
        try:
            v = C.read(p)
        except Exception:
            continue
        rs = v.residues()
        if not rs:
            continue
        n = rs[0].end - rs[0].start
        names = v.atomname[:n]
        uniform = all(r.end - r.start == n and v.atomname[r.start:r.end] == names and r.resname == rs[0].resname
                      for r in rs)
        if uniform and n == mt.n_atoms and [a.name[:5] for a in mt.atoms] == [x[:5] for x in names] \
                and rs[0].resname == mt.name:
            out.append(p.name)
    return out


class SolvateBinding(Binding):
    operation, covers, kind = "SOLVATE", ("SOLVATE",), BindingKind.MUTATING
    produces = ("solvate",)

    def prepare(self, ctx):
        from core.gromacs import checks as C
        pair = _frontier_pair(ctx, self.operation)
        if isinstance(pair, Stop):
            return pair
        gro, top = pair
        t = _target(ctx).solvent
        topo = ctx.observation.resolution.frontier_topology
        waters = C.water_moleculetypes(topo) if topo is not None else []
        names = [w.name for w in waters]
        if t.water_moleculetype:
            mt = next((w for w in waters if w.name == t.water_moleculetype), None)
            if mt is None:
                return _decide(self.operation, parameter_decision(
                    "solvent.water_moleculetype", f"water moleculetype {t.water_moleculetype!r} is not included by "
                    f"the frontier topology (water moleculetypes available: {names})"))
        elif len(waters) == 1:
            mt = waters[0]
        else:
            return _decide(self.operation, parameter_decision(
                "solvent.water_moleculetype", "which water model solvates the system? the topology includes "
                + (f"several water moleculetypes {names}" if names else "no water moleculetype (#include one)"),
                [{"key": n, "label": n} for n in names]))
        if t.water_coordinates:
            p = ctx.root / t.water_coordinates
            template = str(p) if p.is_file() else t.water_coordinates
            evidence = "assembly target"
        else:
            found = _water_templates(mt)
            if len(found) != 1:
                return _decide(self.operation, parameter_decision(
                    "solvent.water_coordinates", f"which placement template for {mt.name} ({mt.n_atoms} sites)? "
                    + (f"several GROMACS templates fit: {found}" if found else
                       "no GROMACS library template matches it structurally"),
                    [{"key": f, "label": f} for f in found]))
            template, evidence = found[0], "the only structurally compatible GROMACS library template"
        request = {"water_coordinates": template, "water_moleculetype": mt.name}
        inputs = {"coordinates": gro, "topology": top}
        if Path(template).is_file():
            inputs["water_template"] = Path(template)
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs=_outputs(ctx, self.operation, key), data={"template_evidence": evidence})

    def run(self, call, ctx):
        from core.gromacs.models import SolvateRequest
        from core.gromacs.solvate import solvate
        top = relocate_input_topology(ctx, call.inputs["topology"])
        if isinstance(top, OperationOutcome):
            return top
        res = solvate(call.inputs["coordinates"], top, call.outputs["coordinates"], call.outputs["topology"],
                      SolvateRequest(**call.request), reuse=True)
        return _outcome(ctx, res)


# ═══════════════════════════════════════════════════════════════════════════════
# membrane-core water
# ═══════════════════════════════════════════════════════════════════════════════

class _ClassificationCache:
    """Classifications computed in THIS run, keyed by (coordinates sha256, request).
    ``clean_membrane_water`` re-verifies the binding itself; nothing stale is reused."""

    def __init__(self):
        self._c: dict[tuple[str, str], Any] = {}

    @staticmethod
    def key(gro: Path, request) -> tuple[str, str]:
        return sha256_file(gro) or "", json.dumps(request.model_dump(mode="json"), sort_keys=True)

    def get(self, gro, request):
        return self._c.get(self.key(gro, request))

    def put(self, gro, request, cls) -> None:
        self._c[self.key(gro, request)] = cls


def _mw_request(ctx: ExecutionContext):
    from core.membrane_ops.models import MembraneWaterRequest
    req = _target(ctx).membrane_water.request
    return MembraneWaterRequest(**req) if req else MembraneWaterRequest()


def _validator(req) -> str:
    return f"core.membrane_ops.classify/{req.algorithm}-{req.algorithm_version}"


class ValidateMembraneCoreWaterBinding(Binding):
    operation, covers, kind = ("VALIDATE_MEMBRANE_CORE_WATER", ("VALIDATE_MEMBRANE_CORE_WATER",),
                               BindingKind.VALIDATING)
    attestable_facets = frozenset({"membrane_core_water"})

    def __init__(self, cache: _ClassificationCache):
        self.cache = cache

    def prepare(self, ctx):
        gro = ctx.frontier_path("coordinates")
        if gro is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        req = _mw_request(ctx)
        return BoundCall(operation=self.operation, request=req.model_dump(mode="json"), inputs={"coordinates": gro},
                         data={"request": req})

    def run(self, call, ctx):
        from core.membrane_ops.classify import classify_membrane_water
        req, gro = call.data["request"], call.inputs["coordinates"]
        cls = classify_membrane_water(gro, None, req)
        if cls.status == "capability_unavailable":
            return OperationOutcome(status=OpStatus.TOOL_UNAVAILABLE, changed=False, message="; ".join(cls.violations))
        if not cls.ok:
            return OperationOutcome(status=OpStatus.FAILED, changed=False, result=cls.model_dump(mode="json"),
                                    message="classification invalid: " + "; ".join(cls.violations))
        self.cache.put(gro, req, cls)
        # removable = the final action after the boundary policy; boundary-sensitive waters
        # preserved by policy never make the facet inconsistent by themselves
        status = FacetStatus.INCONSISTENT if cls.remove else FacetStatus.SATISFIED
        att = make_attestation(ctx.frontier, "membrane_core_water", status, validator=_validator(req),
                               validator_version=req.algorithm_version, request=req.model_dump(mode="json"),
                               summary={"n_input_water": cls.n_input_water, "n_remove": len(cls.remove),
                                        "category_counts": cls.category_counts,
                                        "stability_counts": cls.stability_counts,
                                        "boundary_sensitive": len(cls.boundary_sensitive),
                                        "boundary_policy": req.boundary_policy, "runtime_s": cls.runtime_s})
        return OperationOutcome(status=OpStatus.SUCCEEDED, changed=False,
                                message=f"{len(cls.remove)} removable of {cls.n_input_water} waters",
                                attestations=[att.model_dump(mode="json")])


class CleanMembraneCoreWaterBinding(Binding):
    operation, covers, kind = ("CLEAN_MEMBRANE_CORE_WATER", ("CLEAN_MEMBRANE_CORE_WATER",), BindingKind.MUTATING)
    produces = ("clean_membrane_water",)
    attestable_facets = frozenset({"membrane_core_water"})

    def __init__(self, cache: _ClassificationCache):
        self.cache = cache

    def prepare(self, ctx):
        pair = _frontier_pair(ctx, self.operation)
        if isinstance(pair, Stop):
            return pair
        gro, top = pair
        req = _mw_request(ctx)
        request = req.model_dump(mode="json")
        inputs = {"coordinates": gro, "topology": top}
        key = call_key(self.operation, request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs=_outputs(ctx, self.operation, key), data={"request": req})

    def run(self, call, ctx):
        from core.membrane_ops.clean import clean_membrane_water
        req, gro = call.data["request"], call.inputs["coordinates"]
        top = relocate_input_topology(ctx, call.inputs["topology"])
        if isinstance(top, OperationOutcome):
            return top
        cached = self.cache.get(gro, req)               # same run, same coordinates, same request
        res = clean_membrane_water(gro, top, call.outputs["coordinates"], call.outputs["topology"], req,
                                   classification=cached, reuse=True)
        facts = []
        if res.status in (OpStatus.SUCCEEDED, OpStatus.REUSED, OpStatus.NOT_REQUIRED):
            facts.append({"facet": "membrane_core_water", "status": "satisfied",
                          "validator": f"core.membrane_ops.clean/{req.algorithm}-{req.algorithm_version}",
                          "validator_version": req.algorithm_version, "request": req.model_dump(mode="json"),
                          "summary": {"n_input_water": res.n_input_water, "n_removed": res.n_removed,
                                      "boundary_sensitive_preserved": res.boundary_sensitive_preserved,
                                      "remaining_removable": 0, "classification_reused": cached is not None,
                                      "basis": "every water the classification marks removable was removed"
                                      if res.status != OpStatus.NOT_REQUIRED else
                                      "the classification of these exact coordinates marks nothing removable"}})
        return _outcome(ctx, res, facts=facts)


# ═══════════════════════════════════════════════════════════════════════════════
# ions
# ═══════════════════════════════════════════════════════════════════════════════

def _ion_parameters(ctx: ExecutionContext, op: str, *, need_protocol: bool) -> Union[dict, Stop]:
    t = _target(ctx).ions
    missing = []
    if t.neutralize is None:
        missing.append(parameter_decision("ions.neutralize", "neutralize the net charge with counterions?"))
    if t.concentration_M is None:
        missing.append(parameter_decision("ions.concentration_M", "target salt concentration (M; 0 = none)?"))
    elif t.concentration_M > 0 and t.concentration_basis is None:
        missing.append(parameter_decision("ions.concentration_basis", "concentration basis (genion counts salt "
                                          "pairs per box volume: 'box_volume')?"))
    if t.cation is None:
        missing.append(parameter_decision("ions.cation", "cation moleculetype (e.g. as named in the ions .itp)?"))
    if t.anion is None:
        missing.append(parameter_decision("ions.anion", "anion moleculetype?"))
    if need_protocol:
        if t.seed is None:
            missing.append(parameter_decision("ions.seed", "genion random seed (stochastic placement)?"))
        if t.mdp is None:
            missing.append(parameter_decision("ions.mdp", "ionization run input: an MDP path, or "
                                              f"{SIMFORGE_DEFAULT_IONIZATION} for SimForge's PME protocol?"))
    if missing:
        return _decide(op, *missing)
    return t.model_dump(mode="json")


class AddIonsBinding(Binding):
    operation, covers, kind = "ADD_IONS", ("ADD_IONS",), BindingKind.MUTATING
    produces = ("add_ions",)
    deferred_facets = frozenset({"ions"})        # conformance is settled by VALIDATE_ION_STATE

    def prepare(self, ctx):
        pair = _frontier_pair(ctx, self.operation)
        if isinstance(pair, Stop):
            return pair
        gro, top = pair
        p = _ion_parameters(ctx, self.operation, need_protocol=True)
        if isinstance(p, Stop):
            return p
        if not p["neutralize"] and not p["concentration_M"]:
            return Stop(StopReason.BLOCKED, f"{self.operation}: the target asks for neither neutralization nor "
                        "salt, but the system is not ionically ready — revise the ion target")
        inputs = {"coordinates": gro, "topology": top}
        mdp = None
        if p["mdp"] != SIMFORGE_DEFAULT_IONIZATION:
            mdp = ctx.root / p["mdp"]
            if not mdp.is_file():
                return _decide(self.operation, parameter_decision("ions.mdp", f"ionization MDP {p['mdp']!r} not found"))
            inputs["ionization_mdp"] = mdp
        request = {"cation": p["cation"], "anion": p["anion"], "neutralize": p["neutralize"],
                   "target_concentration_molar": p["concentration_M"] or None, "seed": p["seed"],
                   "mdp": p["mdp"], "concentration_basis": p["concentration_basis"]}
        comp = ctx.observation.resolution.frontier_comp
        if comp is not None and comp.structural_waters:
            # structural (e.g. crystallographic) water precedes the bulk solvent: genion may replace
            # only the bulk block — the last water [ molecules ] block
            request["solvent_block"] = "last"
        key = call_key(self.operation, request, {r: sha256_file(x) or "" for r, x in inputs.items()})
        return BoundCall(operation=self.operation, request=request, inputs=inputs, key=key,
                         outputs=_outputs(ctx, self.operation, key), data={"mdp": mdp})

    def run(self, call, ctx):
        from core.gromacs.ions import add_ions
        from core.gromacs.models import IonRequest
        top = relocate_input_topology(ctx, call.inputs["topology"])
        if isinstance(top, OperationOutcome):
            return top
        r = call.request
        mdp = call.data["mdp"]
        req = IonRequest(cation=r["cation"], anion=r["anion"], neutralize=r["neutralize"],
                         target_concentration_molar=r["target_concentration_molar"], seed=r["seed"],
                         mdp=str(mdp) if mdp else None, solvent_block=r.get("solvent_block", "only"))
        res = add_ions(call.inputs["coordinates"], top, call.outputs["coordinates"], call.outputs["topology"], req,
                       reuse=True)
        return _outcome(ctx, res)


class ValidateIonStateBinding(Binding):
    """Read-only conformance of the frontier's ions to the explicit target: neutrality,
    species, salt concentration on the declared basis — not just 'net charge ~ 0'."""
    operation, covers, kind = "VALIDATE_ION_STATE", ("VALIDATE_ION_STATE",), BindingKind.VALIDATING
    attestable_facets = frozenset({"ions"})

    def prepare(self, ctx):
        p = _ion_parameters(ctx, self.operation, need_protocol=False)
        if isinstance(p, Stop):
            return p
        gro = ctx.frontier_path("coordinates")
        if gro is None:
            return Stop(StopReason.BLOCKED, f"{self.operation}: no frontier coordinates")
        return BoundCall(operation=self.operation, request={"target_ions": p}, inputs={"coordinates": gro})

    def run(self, call, ctx):
        from core.assembly.classify import moleculetype_kind
        from core.assembly.topology_alignment import net_charge
        from core.gromacs import checks as C
        t = _target(ctx).ions
        res = ctx.observation.resolution
        topo, al, view = res.frontier_topology, res.frontier_alignment, res.frontier_view
        if topo is None or al is None or not al.consistent or view is None:
            return OperationOutcome(status=OpStatus.FAILED, changed=False,
                                    message="ion state cannot be validated: the frontier topology does not "
                                            "reproduce the coordinates")
        q = net_charge(topo, al.blocks)                 # the whole system, structural ions included
        comp = res.frontier_comp
        # structural ions (part of the solute) as the composition established them — never by atom
        # order alone: their charge is in q, never bulk electrolyte
        struct_at = sorted(r.start for r in comp.structural_ions) if comp is not None else []
        counts: dict[str, int] = {}
        charges: dict[str, float] = {}
        structural: dict[str, int] = {}
        for b in al.blocks:
            mt = topo.moleculetype(b.moleculetype)
            if mt is None or moleculetype_kind(mt) != "ions":
                continue
            n_struct = sum(1 for a in struct_at if b.start <= a < b.end)
            if n_struct:
                structural[b.moleculetype] = structural.get(b.moleculetype, 0) + n_struct
            if b.matched_count > n_struct:
                counts[b.moleculetype] = counts.get(b.moleculetype, 0) + b.matched_count - n_struct
                charges[b.moleculetype] = round(mt.total_charge, 4)
        ok, checks = ion_conformance(q, counts, charges, C.box_volume_nm3(view), t)
        n_cat, n_an = counts.get(t.cation, 0), counts.get(t.anion, 0)
        att = make_attestation(ctx.frontier, "ions", FacetStatus.SATISFIED if ok else FacetStatus.INCONSISTENT,
                               validator="core.assembly_execution.ion_conformance/1",
                               request={"target_ions": t.model_dump(mode="json", exclude={"seed", "mdp"})},
                               summary={"counts": counts, "structural_ions": structural,
                                        "unresolved_ions": [[r.resname, r.resnum, r.start + 1]
                                                            for r in (comp.unresolved_ions if comp else [])],
                                        "cation": n_cat,
                                        "anion": n_an, "checks": checks,
                                        "net_charge_e": checks["net_charge"].get("value_e"),
                                        "net_charge_residual_e": checks["net_charge"].get("residual_e")})
        return OperationOutcome(status=OpStatus.SUCCEEDED, changed=False, attestations=[att.model_dump(mode="json")],
                                message="ions conform to the target" if ok else
                                f"ions do not conform: {[k for k, c in checks.items() if not c['passed']]}")


def ion_conformance(q: Optional[float], counts: dict[str, int], charges: dict[str, float],
                    volume_nm3: Optional[float], t) -> tuple[bool, dict[str, Any]]:
    """Conformance of an ion composition to an explicit ion target.

    Neutrality is NOT ``|q| < tolerance``: ``q`` is split into the integral ion balance
    and the fractional residue of rounded partial charges.  Neutralization requires an
    integral balance of exactly 0 (a missing counterion, ~+1.0001 e, always fails); the
    residue must stay within the numerical-precision bound and is reported explicitly
    (``net_charge_residual``), never altered to zero."""
    from core.gromacs.preflight import split_net_charge
    checks: dict[str, Any] = {}
    if q is None:
        checks["net_charge"] = {"value_e": None, "passed": False, "detail": "net charge unknown"}
    else:
        integral, residue = split_net_charge(q)
        precise = abs(residue) <= t.residual_charge_tolerance_e
        checks["net_charge"] = {
            "value_e": round(q, 6), "integral_balance_e": integral, "residual_e": round(residue, 6),
            "net_charge_residual": abs(residue) > 1e-9, "residual_tolerance_e": t.residual_charge_tolerance_e,
            "passed": precise and (not t.neutralize or integral == 0),
            "detail": ("integral ion balance must be 0 for a neutralized system" if t.neutralize and integral else
                       "fractional residue exceeds the rounding-precision bound" if not precise else
                       "neutral; fractional residue of rounded partial charges reported, not altered"
                       if abs(residue) > 1e-9 else "exactly neutral")}
    foreign = {k: v for k, v in counts.items() if k not in (t.cation, t.anion) and v}
    checks["species"] = {"foreign_ions": foreign, "passed": not foreign}
    n_cat, n_an = counts.get(t.cation, 0), counts.get(t.anion, 0)
    qc, qa = charges.get(t.cation), charges.get(t.anion)
    pairs = min(n_cat, n_an) if (qc in (None, 1.0) and qa in (None, -1.0)) else None
    if not t.concentration_M:
        checks["concentration"] = {"salt_pairs": pairs, "passed": pairs == 0,
                                   "detail": "target: no salt beyond neutralization"}
    else:
        molar = None if (pairs is None or not volume_nm3) else pairs / (AVOGADRO_PER_NM3_L * volume_nm3)
        one = None if not volume_nm3 else 1.0 / (AVOGADRO_PER_NM3_L * volume_nm3)
        checks["concentration"] = {"basis": t.concentration_basis, "salt_pairs": pairs,
                                   "box_volume_nm3": None if volume_nm3 is None else round(volume_nm3, 4),
                                   "molar": None if molar is None else round(molar, 5),
                                   "one_pair_molar": None if one is None else round(one, 5),
                                   "passed": molar is not None and abs(molar - t.concentration_M) <= one + 1e-9}
    return all(c["passed"] for c in checks.values()), checks


# ═══════════════════════════════════════════════════════════════════════════════
# preflight
# ═══════════════════════════════════════════════════════════════════════════════

class GromppPreflightBinding(Binding):
    operation, covers, kind = "GROMPP_PREFLIGHT", ("GROMPP_PREFLIGHT",), BindingKind.VALIDATING
    attestable_facets = frozenset({"preflight"})

    def prepare(self, ctx):
        pair = _frontier_pair(ctx, self.operation)
        if isinstance(pair, Stop):
            return pair
        gro, top = pair
        t = _target(ctx).preflight
        if not t.mdp:
            return _decide(self.operation, parameter_decision(
                "preflight.mdp", "which run input (MDP) must the final preflight preprocess with?"))
        mdp = ctx.root / t.mdp
        if not mdp.is_file():
            return _decide(self.operation, parameter_decision("preflight.mdp", f"preflight MDP {t.mdp!r} not found"))
        request = {"mdp": t.mdp, "expected_warnings": list(t.expected_warnings or []),
                   "residual_charge_tolerance_e": _target(ctx).ions.residual_charge_tolerance_e}
        return BoundCall(operation=self.operation, request=request,
                         inputs={"coordinates": gro, "topology": top, "mdp": mdp})

    def run(self, call, ctx):
        from core.gromacs.preflight import PreflightRequest, grompp_preflight
        mdp = call.inputs["mdp"]
        res = grompp_preflight(call.inputs["coordinates"], call.inputs["topology"],
                               PreflightRequest(mdp=str(mdp), expected_warnings=call.request["expected_warnings"],
                                                residual_charge_tolerance_e=call.request["residual_charge_tolerance_e"]))
        if res.status != OpStatus.SUCCEEDED:
            return OperationOutcome(status=res.status, changed=False, result=res.model_dump(mode="json"),
                                    staging_dir=res.staging_dir,
                                    message="; ".join([v.message for v in res.preconditions] + res.diagnostics
                                                      + res.warnings)[:2000])
        att = make_attestation(
            ctx.frontier, "preflight", FacetStatus.SATISFIED, validator="core.gromacs.preflight/grompp",
            validator_version=res.gromacs_version or "",
            request={"expected_warnings": call.request["expected_warnings"], "gromacs_version": res.gromacs_version,
                     "mdp_sha256": sha256_file(mdp)},
            summary={"net_charge_e": res.net_charge_e, "net_charge_integral_e": res.net_charge_integral_e,
                     "net_charge_residual_e": res.net_charge_residual_e, "coulombtype": res.coulombtype, "n_atoms": res.n_atoms,
                     "warnings": [w.category for w in res.grompp_warning_policy.observed], "notes": len(res.notes)},
            extra=[BoundFingerprint(role="mdp", sha256=sha256_file(mdp) or "", path=ctx.workspace.rel(mdp))])
        return OperationOutcome(status=OpStatus.SUCCEEDED, changed=False, result=res.model_dump(mode="json"),
                                attestations=[att.model_dump(mode="json")],
                                message=f"grompp preflight passed (GROMACS {res.gromacs_version})")


# ═══════════════════════════════════════════════════════════════════════════════
# registry
# ═══════════════════════════════════════════════════════════════════════════════

#: the exact executable scope (S5b tail + S5c ligand path + S5d box + S6a protein topology) —
#: everything else stays UNSUPPORTED / EXTERNAL (membrane topology generation, sync repair, ...)
BOUND_OPERATIONS = ("SOLVATE", "VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER", "ADD_IONS",
                    "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT",
                    "NORMALIZE_LIGAND_PARAMETERIZATION", "RESOLVE_ATOMTYPE_NAMESPACE", "TRANSFER_LIGAND_POSE",
                    "REPLACE_LIGAND_COORDINATES", "ASSEMBLE_TOPOLOGY",
                    "NORMALIZE_BOX", "VALIDATE_BOX",
                    "GENERATE_PROTEIN_TOPOLOGY")


def execution_registry() -> Registry:
    """The registry ``simforge assemble --execute`` uses (fresh per run: the
    classification cache never outlives one execution)."""
    from core.assembly_execution.box_bindings import NormalizeBoxBinding, ValidateBoxBinding
    from core.assembly_execution.ligand_bindings import PlaceLigandBinding, PrepareParameterizationBinding
    from core.assembly_execution.topology_bindings import AssembleTopologyBinding
    from core.assembly_execution.protein_bindings import GenerateProteinTopologyBinding
    cache = _ClassificationCache()
    return default_registry().with_bindings(
        SolvateBinding(), ValidateMembraneCoreWaterBinding(cache), CleanMembraneCoreWaterBinding(cache),
        AddIonsBinding(), ValidateIonStateBinding(), GromppPreflightBinding(),
        PrepareParameterizationBinding(), PlaceLigandBinding(), AssembleTopologyBinding(),
        NormalizeBoxBinding(), ValidateBoxBinding(), GenerateProteinTopologyBinding())
