"""Console rendering of the assembly reasoning (rich)."""
from __future__ import annotations

from rich.console import Console
from rich.markup import escape as _x

from core.assembly.models import ArtifactStatus, AssemblyManifest, FacetStatus, OperationKind

_MARK = {FacetStatus.SATISFIED: "[green]✓[/]", FacetStatus.NOT_APPLICABLE: "[dim]–[/]",
         FacetStatus.ABSENT: "[red]✗[/]", FacetStatus.INCONSISTENT: "[yellow]![/]",
         FacetStatus.UNKNOWN: "[yellow]?[/]"}


def render(manifest: AssemblyManifest, console: Console, *, show_artifacts: bool = False,
           show_plan: bool = True) -> None:
    st = manifest.initial_state
    by_id = {a.id: a for a in manifest.artifacts}
    c = console
    c.print("\n[bold]SimForge Assembly[/] "
            f"[dim]({manifest.mode}, read-only — no files modified)[/]\n")
    c.print(f"[bold]Discovering molecular artifacts...[/]  [dim]{manifest.root}[/]")
    counts: dict[str, int] = {}
    for a in manifest.artifacts:
        counts[a.status.value] = counts.get(a.status.value, 0) + 1
    c.print("  " + ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in sorted(counts.items())))
    if manifest.options.get("not_scanned"):
        c.print(f"  [dim]not scanned: {[x['path'] for x in manifest.options['not_scanned']]}[/]")
    c.print()

    comps = {x.kind: x for x in st.components}
    if "protein" in comps:
        p = comps["protein"]
        c.print(f"[green]✓[/] Protein coordinates")
        c.print(f"    {p.segments or '?'} chain(s)/molecule(s), {p.atom_count} atoms")
    if "membrane" in comps:
        m = comps["membrane"]
        c.print(f"[green]✓[/] Membrane\n    {', '.join(m.resnames)} ({m.residue_count} residues)")
    for lg in st.ligands:
        c.print(f"[green]✓[/] Ligand pose\n    {lg.residue_name} {lg.residue_number}\n"
                f"    {lg.heavy_atoms} heavy atoms, {lg.hydrogens} H ({lg.pose_kind.replace('_', ' ')})")
    for r in manifest.relationships:
        if r.kind == "ligand_pose_parameterization" and r.id in {lg.parameterization for lg in st.ligands}:
            d = r.details
            c.print(f"[green]✓[/] Parameterized ligand candidate\n    {d['parameterization']['moleculetype']}"
                    f"  ({by_id[d['parameterization']['artifact']].path})\n"
                    f"    {d['parameterization']['atoms']} atoms, {d['reference_heavy_atoms']} heavy atoms, "
                    f"{d['reference_hydrogens']} hydrogens")
    for name, label in (("protein_topology", "Protein topology"), ("membrane_topology", "Membrane topology"),
                        ("master_topology", "Master topology"), ("solvent", "Solvent"), ("ions", "Ions")):
        f = st.facets.get(name)
        if f is None or f.status == FacetStatus.NOT_APPLICABLE:
            continue
        c.print(f"{_MARK[f.status]} {label}  [dim]{_x(f.detail)}[/]")

    rels = [r for r in manifest.relationships if r.kind == "ligand_pose_parameterization"]
    if rels:
        c.print("\n[bold]Resolving artifact relationships...[/]\n")
        for r in rels:
            d = r.details
            c.print(f"{_x(r.subject)} ↔ {_x(r.object)}\n")
            g, pt = d["geometry"], d["pose_transfer"]
            c.print(f"  mapping confidence: [bold]{r.classification.tier.value}[/]  "
                    f"[dim](identity/correspondence evidence only — geometry not included)[/]")
            c.print(f"  heavy atoms: {d['pose_heavy_atoms']} / {d['reference_heavy_atoms']}")
            c.print(f"  mapping method: {d['method']}  "
                    f"({d['n_isomorphisms']} symmetry-equivalent mapping(s))")
            c.print(f"  connectivity: reference {d['reference_connectivity']}, pose {d['pose_connectivity']}")
            if g["correspondence_fit_rmsd_nm"] is not None:
                c.print(f"  correspondence fit RMSD: {g['correspondence_fit_rmsd_nm']:.4f} nm  "
                        f"(fit threshold {g['fit_threshold_nm']} nm: "
                        f"{'compatible' if g['geometry_compatible'] else 'INCOMPATIBLE'})")
                c.print(f"  direct pose RMSD:        {g['direct_pose_rmsd_nm']:.4f} nm  "
                        f"(pose-transfer threshold {pt['threshold_nm']} nm)")
                c.print(f"  rigid motion: translation {g['translation_nm']:.4f} nm, rotation "
                        f"{g['rotation_angle_deg']:.2f} deg, det(R) = {g['rotation_determinant']:+.3f}")
            else:
                c.print("  geometry: no parameterized reference coordinates available")
            c.print(f"  pose-transfer decision: [bold]{pt['decision']}[/] — {_x(pt['reason'])}")
            c.print(f"  hydrogens to transfer: {pt['hydrogens_to_transfer']}")
            contra = [e for e in r.classification.evidence if e.contradiction]
            c.print("  evidence:")
            for e in r.classification.evidence:
                if not e.contradiction:
                    c.print(f"    [dim]{e.strength.value:>8}[/]  {_x(e.detail)}")
            c.print(f"  contradictions: {'none' if not contra else ''}")
            for e in contra:
                c.print(f"    [red]{e.strength.value:>8}[/]  {_x(e.detail)}")
            c.print()

    c.print("\n[bold]Frontier[/]")
    fr = st.frontier
    c.print(f"  coordinates: {by_id[fr.coordinates].path if fr.coordinates else '—'}")
    c.print(f"  topology:    {by_id[fr.topology].path if fr.topology else '— (none)'}")
    for why in fr.reasons:
        c.print(f"  [dim]· {_x(why)}[/]")
    if fr.superseded:
        c.print(f"  superseded ({len(fr.superseded)}):")
        for s in fr.superseded[:12]:
            c.print(f"    [dim]{_x(s['path'])}: {_x(s['reason'])}[/]")
    if fr.run_products:
        c.print(f"  simulation products: {len(fr.run_products)} "
                f"[dim]({', '.join(sorted(p['path'] for p in fr.run_products)[:10])}"
                f"{' …' if len(fr.run_products) > 10 else ''})[/]")

    c.print(f"\n[bold]Current state:[/] [cyan]{st.progress.value}[/]")
    for e in st.progress_evidence[:4]:
        c.print(f"  [dim]· {_x(e.detail)}[/]")
    for name, f in st.facets.items():
        c.print(f"  {_MARK[f.status]} {name:28s} [dim]{_x(f.detail[:140])}[/]")
    if st.net_charge is not None:
        c.print(f"  net charge: {st.net_charge:+.4f} e")

    if manifest.decisions:
        c.print("\n[bold]Decisions[/]")
        for d in manifest.decisions:
            state = (f"resolved → {d.resolved_key}" if d.resolved_key else
                     "[yellow]required[/]" if d.blocking else "informational")
            c.print(f"  {_x(d.id)}: {_x(d.question)} [{state}]")
            for o in d.options:
                c.print(f"    --decide {d.id}={_x(o.key)}   {_x(o.label)}")

    if show_plan and manifest.plan is not None:
        plan = manifest.plan
        c.print(f"\n[bold]Target state:[/] {manifest.desired_state['name']}")
        params = manifest.desired_state.get("parameters", {})
        srcs = params.get("parameter_sources", {})
        labels = {"legacy_planning_default": "legacy planning default — not a user choice",
                  "explicit_flag": "explicit flag", "assembly_target": "assembly target",
                  "execute_unspecified": "unspecified"}
        for k in ("ion_concentration_M", "box_padding_nm", "cutoff_nm"):
            if k in srcs:
                c.print(f"  [dim]{k} = {params.get(k)} ({labels.get(srcs[k], srcs[k])})[/]")
        c.print(f"\n[bold]Planned operations[/] [dim](status: {plan.status})[/]\n")
        if not plan.operations:
            c.print("  none — " + ("the system is already beyond simulation_ready"
                                   if st.progress.value == "simulation_started" else "nothing to do"))
        for k, o in enumerate(plan.operations, 1):
            tag = " \\[validation]" if o.kind == OperationKind.VALIDATE else (
                " \\[external]" if not o.automatable else "")
            c.print(f"  {k:2d}. {o.title}{tag}")
            c.print(f"      [dim]{_x(o.reason[:150])}[/]")
        for r in plan.blocking_reasons:
            c.print(f"  [red]blocked:[/] {_x(r)}")
        for r in plan.unsupported:
            c.print(f"  [red]execution boundary (unsupported_operation):[/] {_x(r)}")
        skipped = [s for s in plan.skipped if not s.reason.startswith("not required")]
        if skipped and st.progress.value != "simulation_started":
            c.print("\n  [bold]Skipped[/]")
            for s in skipped:
                c.print(f"    [dim]{s.operation}: {_x(s.reason[:140])}[/]")
        c.print(f"\n  assembly operations: {len(plan.assembly_operations)}, "
                f"validation operations: {len(plan.validation_operations)}")

    if show_artifacts:
        c.print("\n[bold]Artifacts[/]")
        for a in manifest.artifacts:
            role = a.role.label if a.role else "—"
            tier = a.role.tier.value if a.role else ""
            c.print(f"  {a.path:38s} {a.format:9s} {role:32s} {tier:8s} {a.status.value}")
            if a.status_reason and a.status not in (ArtifactStatus.ACTIVE,):
                c.print(f"  {'':38s} [dim]{_x(a.status_reason[:120])}[/]")
    c.print()
