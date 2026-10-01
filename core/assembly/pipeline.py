"""Thin orchestration: discovery -> resolution -> MolecularState -> AssemblyPlan -> manifest.

Read-only.  Nothing in this module writes to disk; persisting the manifest is
an explicit, separate step (``manifest.write_manifest``) invoked only on request.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Optional

from core.assembly.discovery import discover
from core.assembly.ligand_identity import DEFAULT_FIT_THRESHOLD_NM, DEFAULT_POSE_TRANSFER_THRESHOLD_NM
from core.assembly.models import AssemblyManifest
from core.assembly.planner import desired_state, plan_assembly
from core.assembly.resolve import Resolution, ResolverOptions, resolve
from core.assembly.state import TargetOptions, build_state


@dataclass
class AssembleOptions:
    mode: str = "dry-run"                       # dry-run | inspect
    allow_order_mapping: bool = False
    fit_threshold_nm: float = DEFAULT_FIT_THRESHOLD_NM
    pose_transfer_threshold_nm: float = DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    ion_concentration_M: float = 0.15
    box_padding_nm: float = 1.0
    cutoff_nm: float = 1.2
    decisions: dict[str, str] = field(default_factory=dict)


@dataclass
class AssemblyReasoning:
    manifest: AssemblyManifest
    resolution: Resolution


def reason(root: Path, options: Optional[AssembleOptions] = None, *,
           listdir: Optional[Callable[[Path], list[str]]] = None) -> AssemblyReasoning:
    from core.assembly.adapters.topology import clear_cache
    from core.provenance import simforge_version
    options = options or AssembleOptions()
    clear_cache()
    disc = discover(Path(root), listdir=listdir)
    res = resolve(disc, ResolverOptions(allow_order_mapping=options.allow_order_mapping,
                                        fit_threshold_nm=options.fit_threshold_nm,
                                        pose_transfer_threshold_nm=options.pose_transfer_threshold_nm,
                                        decisions=dict(options.decisions)))
    target = TargetOptions(ion_concentration_M=options.ion_concentration_M,
                           box_padding_nm=options.box_padding_nm, cutoff_nm=options.cutoff_nm)
    state = build_state(res, target)
    pending = [d.id for d in res.decisions if d.blocking and d.resolved_key is None]
    from core.assembly.models import Progress
    if state.progress == Progress.SIMULATION_STARTED:
        pending = []                            # nothing will be modified; ambiguities are informational
        for d in res.decisions:
            d.blocking = False
    plan = plan_assembly(state, pending_decisions=pending)
    desired = desired_state()
    desired["parameters"] = {"ion_concentration_M": options.ion_concentration_M,
                             "box_padding_nm": options.box_padding_nm, "cutoff_nm": options.cutoff_nm,
                             "ligand_fit_threshold_nm": options.fit_threshold_nm,
                             "ligand_pose_transfer_threshold_nm": options.pose_transfer_threshold_nm}
    manifest = AssemblyManifest(
        mode=options.mode, root=str(disc.root),
        options={"allow_order_mapping": options.allow_order_mapping, "fit_threshold_nm": options.fit_threshold_nm,
                 "pose_transfer_threshold_nm": options.pose_transfer_threshold_nm,
                 "decisions": options.decisions, "not_scanned": disc.not_scanned},
        artifacts=[a.record for a in disc.artifacts],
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
    )
    clear_cache()                               # free parsed topology text (can be large)
    return AssemblyReasoning(manifest=manifest, resolution=res)
