"""Thin orchestration: discovery -> resolution -> MolecularState -> AssemblyPlan -> manifest.

Read-only.  Nothing in this module writes to disk; persisting the manifest is
an explicit, separate step (``manifest.write_manifest``) invoked only on request.

When an assembly workspace (``.simforge/assembly/``) exists, one observation
also *reads* the evidence recorded there — never writing it:

    physical artifacts  = molecular truth (discovery + resolution)
    provenance lineage  = which generated artifact descends from which
    attestations        = validator findings bound to exact fingerprints;
                          they only resolve facets the files leave UNKNOWN
    decision answers    = persisted, fingerprint-bound; stale ones are ignored

and binds the resulting plan to a semantic state fingerprint.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Optional

from core.assembly.attestations import Attestation, AttestationVerdict, apply_attestations, read_attestations
from core.assembly.decisions import AnswerVerdict, decision_binding, latest, read_answers
from core.assembly.discovery import discover
from core.assembly.fingerprint import frontier_fingerprints, state_fingerprint
from core.assembly.ligand_identity import DEFAULT_FIT_THRESHOLD_NM, DEFAULT_POSE_TRANSFER_THRESHOLD_NM
from core.assembly.lineage import Lineage, read_lineage
from core.assembly.models import AssemblyManifest, AssemblyPlan, MolecularState, Progress
from core.assembly.planner import desired_state, plan_assembly
from core.assembly.resolve import Resolution, ResolverOptions, resolve
from core.assembly.state import TargetOptions, build_state
from core.assembly.target import AssemblyTarget
from core.assembly.workspace import WorkspaceLayout


@dataclass
class AssembleOptions:
    mode: str = "dry-run"                       # dry-run | inspect | execute
    allow_order_mapping: bool = False
    fit_threshold_nm: float = DEFAULT_FIT_THRESHOLD_NM
    pose_transfer_threshold_nm: float = DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    #: legacy S1 planning parameters; ``None`` = not given (dry-run/inspect then fall back to
    #: ``LEGACY_PLANNING_DEFAULTS``, recorded as such; execute mode never uses them)
    ion_concentration_M: Optional[float] = None
    box_padding_nm: Optional[float] = None
    cutoff_nm: Optional[float] = None
    decisions: dict[str, str] = field(default_factory=dict)        # ephemeral answers (never persisted here)
    #: when given, replaces the three legacy predicate parameters above
    target: Optional[AssemblyTarget] = None


@dataclass
class AssemblyReasoning:
    manifest: AssemblyManifest
    resolution: Resolution
    state_fp: str = ""
    frontier: dict = field(default_factory=dict)
    attestations: list[AttestationVerdict] = field(default_factory=list)
    applied_attestations: list[Attestation] = field(default_factory=list)
    answers: list[AnswerVerdict] = field(default_factory=list)
    lineage: Lineage = field(default_factory=Lineage)
    target_hash: str = ""

    @property
    def state(self) -> MolecularState:
        return self.manifest.initial_state

    @property
    def plan(self) -> AssemblyPlan:
        return self.manifest.plan


#: S1 dry-run planning assumptions — kept for backward compatibility, always labelled as
#: such, never serialized as a user choice and never used by ``--execute``
LEGACY_PLANNING_DEFAULTS = {"ion_concentration_M": 0.15, "box_padding_nm": 1.0, "cutoff_nm": 1.2}


def _target_options(options: AssembleOptions) -> tuple[TargetOptions, str, Optional[dict], str, dict[str, str]]:
    """``(predicate options, target hash, target document, target_source, per-parameter source)``."""
    target = options.target
    source = "assembly_target"
    if target is None and options.mode == "execute":
        target, source = AssemblyTarget(), "execute_unspecified"   # execution assumes nothing
    if target is not None:
        names = LEGACY_PLANNING_DEFAULTS
        return (TargetOptions.from_target(target), target.target_hash(), target.model_dump(mode="json"), source,
                {k: source for k in names})
    given = {k: getattr(options, k) for k in LEGACY_PLANNING_DEFAULTS}
    values = {k: (LEGACY_PLANNING_DEFAULTS[k] if v is None else v) for k, v in given.items()}
    sources = {k: ("legacy_planning_default" if v is None else "explicit_flag") for k, v in given.items()}
    h = hashlib.sha256(json.dumps({"legacy": values}, sort_keys=True).encode()).hexdigest()
    overall = "legacy_planning_defaults" if "legacy_planning_default" in sources.values() else "explicit_flags"
    return TargetOptions(**values), h, None, overall, sources


def _resolve(root: Path, options: AssembleOptions, decisions: dict[str, str], lineage: Lineage,
             listdir) -> Resolution:
    disc = discover(Path(root), listdir=listdir)
    order = options.allow_order_mapping or bool(options.target and options.target.ligand.allow_order_mapping)
    return resolve(disc, ResolverOptions(allow_order_mapping=order,
                                         fit_threshold_nm=options.fit_threshold_nm,
                                         pose_transfer_threshold_nm=options.pose_transfer_threshold_nm,
                                         decisions=dict(decisions), lineage=lineage,
                                         requested_ligand=(options.target.ligand.moleculetype_name
                                                           if options.target else None),
                                         target_forcefield=_target_forcefield(options.target)))


def _target_forcefield(target) -> Optional[str]:
    """The force field the target names, when its statements agree (None otherwise)."""
    if target is None:
        return None
    names = {n.removesuffix(".ff") for n in (target.forcefield, target.protein_topology.forcefield) if n}
    return next(iter(names)) if len(names) == 1 else None


def reason(root: Path, options: Optional[AssembleOptions] = None, *,
           listdir: Optional[Callable[[Path], list[str]]] = None) -> AssemblyReasoning:
    from core.assembly.adapters.topology import clear_cache
    from core.provenance import simforge_version
    options = options or AssembleOptions()
    clear_cache()
    layout = WorkspaceLayout(Path(root))
    lineage = read_lineage(layout, listdir=listdir)
    persisted_doc, warnings = read_answers(layout)
    persisted = latest(persisted_doc)

    # persisted answers first, ephemeral (--decide) answers override them
    decisions = {k: a.key for k, a in persisted.items()}
    decisions.update(options.decisions)
    res = _resolve(root, options, decisions, lineage, listdir)
    verdicts, stale = _verify_answers(res, persisted, options.decisions)
    if stale:                                   # never silently reuse a stale answer
        for k in stale:
            decisions.pop(k, None)
        clear_cache()
        res = _resolve(root, options, decisions, lineage, listdir)
    res.warnings.extend(warnings + lineage.warnings)

    target, target_hash, target_doc, target_source, param_sources = _target_options(options)
    state = build_state(res, target)
    frontier = frontier_fingerprints(res)
    atts, att_warnings = read_attestations(layout)
    res.warnings.extend(att_warnings)
    target_model = options.target or (AssemblyTarget() if options.mode == "execute" else None)
    environment = {}
    if any("gromacs_version" in a.request for a, _ in atts):   # read-only tool query, only when needed
        from core.provenance import gromacs_version
        environment["gromacs_version"] = gromacs_version()
    att_verdicts = apply_attestations(state, frontier, layout.root, atts, target_model, layout, environment)
    applied_ids = {v.id for v in att_verdicts if v.applied}
    applied = [a for a, _ in atts if a.id in applied_ids]

    pending = [d.id for d in res.decisions if d.blocking and d.resolved_key is None]
    if state.progress == Progress.SIMULATION_STARTED:
        pending = []                            # nothing will be modified; ambiguities are informational
        for d in res.decisions:
            d.blocking = False
    plan = plan_assembly(state, pending_decisions=pending)
    if res.input_errors:                        # missing input files block; they are never a Decision
        if state.progress == Progress.SIMULATION_STARTED:
            res.warnings.extend(res.input_errors)
        else:
            plan.blocking_reasons.extend(res.input_errors)
            if plan.status != "decision_required":
                plan.status = "blocked"
    resolved = {d.id: d.resolved_key for d in res.decisions if d.resolved_key is not None}
    fp, _ = state_fingerprint(state, frontier, attestations=sorted(applied_ids), decisions=resolved,
                              target_hash=target_hash,
                              relationships=sorted(_relationship_identity(res, lr.accepted)
                                                   for lr in res.ligands if lr.accepted),
                              pending_decisions=pending)
    plan.state_fingerprint = fp

    desired = desired_state()
    desired["parameters"] = {"ion_concentration_M": target.ion_concentration_M,
                             "box_padding_nm": target.box_padding_nm, "cutoff_nm": target.cutoff_nm,
                             "ligand_fit_threshold_nm": options.fit_threshold_nm,
                             "ligand_pose_transfer_threshold_nm": options.pose_transfer_threshold_nm,
                             "parameter_sources": param_sources}
    manifest = AssemblyManifest(
        mode=options.mode, root=str(res.discovery.root),
        options={"allow_order_mapping": options.allow_order_mapping, "fit_threshold_nm": options.fit_threshold_nm,
                 "pose_transfer_threshold_nm": options.pose_transfer_threshold_nm,
                 "decisions": options.decisions, "not_scanned": res.discovery.not_scanned},
        artifacts=[a.record for a in res.discovery.artifacts],
        relationships=sorted(res.relationships, key=lambda r: r.id),
        decisions=res.decisions,
        initial_state=state,
        desired_state=desired,
        plan=plan,
        warnings=res.warnings,
        environment={"simforge_version": simforge_version(),
                     "gromacs_data_dir": str(res.options.data_dir) if res.options.data_dir else None,
                     "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                     "read_only": True},
        state_fingerprint=fp,
        frontier_fingerprints=frontier,
        target=target_doc,
        target_source=target_source,
        attestations=[v.model_dump() for v in att_verdicts],
        decision_answers=[v.model_dump() for v in verdicts],
        lineage=[{"operation": e.operation, "source": e.source, "origin": e.origin, "verified": e.verified,
                  "reason": e.reason, "outputs": [p for _, p, _ in e.outputs]} for e in lineage.edges],
    )
    clear_cache()                               # free parsed topology text (can be large)
    return AssemblyReasoning(manifest=manifest, resolution=res, state_fp=fp, frontier=frontier,
                             attestations=att_verdicts, applied_attestations=applied, answers=verdicts,
                             lineage=lineage, target_hash=target_hash)


def _relationship_identity(res: Resolution, rid: str) -> str:
    """Accepted relationship + the content id of the parameterized geometry it maps through
    (the mapping's sources are part of the semantic state)."""
    rel = next((r for r in res.relationships if r.id == rid), None)
    geo = (rel.details.get("parameterization") or {}).get("geometry_artifact") if rel else None
    return f"{rid}|{geo}"


def _verify_answers(res: Resolution, persisted: dict, ephemeral: dict[str, str]) -> tuple[list[AnswerVerdict], list[str]]:
    verdicts, stale = [], []
    for did, ans in sorted(persisted.items()):
        if did in ephemeral:
            verdicts.append(AnswerVerdict(decision_id=did, key=ans.key, status="overridden",
                                          reason="overridden by --decide for this invocation"))
            continue
        dec = res.decision(did)
        if dec is None:
            verdicts.append(AnswerVerdict(decision_id=did, key=ans.key, status="inactive",
                                          reason="the question is not asked by the current state"))
            continue
        current = decision_binding(dec, res)
        if current != ans.bound:
            changed = sorted(set(current.items()) ^ set(ans.bound.items()))
            verdicts.append(AnswerVerdict(decision_id=did, key=ans.key, status="stale",
                                          reason="the artifacts this answer was bound to changed "
                                                 f"({len(changed)} fingerprint difference(s))"))
            stale.append(did)
        elif dec.resolved_key != ans.key:
            verdicts.append(AnswerVerdict(decision_id=did, key=ans.key, status="stale",
                                          reason="the answer is not an option of the current question"))
            stale.append(did)
        else:
            verdicts.append(AnswerVerdict(decision_id=did, key=ans.key, status="applied"))
    return verdicts, stale
