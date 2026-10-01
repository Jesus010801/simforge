"""``simforge assemble`` — registered from the root ``cli.py`` (one line).

S1 scope: ``--dry-run`` and ``--inspect`` are strictly read-only.  The only
write S1 can ever perform is an explicitly requested ``--manifest-out FILE``.
Plain ``simforge assemble`` (execution) is not available yet.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import typer
from rich.console import Console

EXIT_NOT_AVAILABLE = 2
EXIT_DECISION_REQUIRED = 3


def assemble_fn(
    path: Path = typer.Argument(Path("."), help="Project directory to inspect (default: current directory)."),
    dry_run: bool = typer.Option(False, "--dry-run", help="Discover, resolve, reconstruct the molecular "
                                 "state and plan the operations toward simulation_ready. Writes nothing."),
    inspect: bool = typer.Option(False, "--inspect", help="Show discovered artifacts, classifications, "
                                 "relationships and the reconstructed state. Writes nothing."),
    manifest_out: Optional[Path] = typer.Option(None, "--manifest-out", help="Persist the manifest to this "
                                                "file (the only write; requires --dry-run or --inspect)."),
    json_out: bool = typer.Option(False, "--json", help="Print the full manifest as JSON to stdout."),
    allow_order_mapping: bool = typer.Option(False, "--allow-order-mapping", help="Permit atom-order "
                                             "ligand mapping as an explicit last resort."),
    fit_threshold: float = typer.Option(0.20, "--fit-threshold", help="Ligand geometry-compatibility gate: "
                                        "max heavy-atom RMSD after optimal superposition (nm). Gates "
                                        "conformer compatibility only — not identity or pose transfer."),
    pose_transfer_threshold: float = typer.Option(0.01, "--pose-transfer-threshold", help="Max direct "
                                                  "(no superposition) heavy-atom RMSD (nm) for which the "
                                                  "parameterized geometry counts as already in the pose."),
    ion_concentration: float = typer.Option(0.15, "--ion-concentration", help="Target salt concentration (M)."),
    box_padding: float = typer.Option(1.0, "--box-padding", help="Required solvent padding (nm) for an "
                                      "unsolvated box."),
    cutoff: float = typer.Option(1.2, "--cutoff", help="Interaction cutoff (nm) used for the box check."),
    decide: list[str] = typer.Option([], "--decide", help="Resolve a reported decision: ID=KEY (repeatable)."),
) -> None:
    """Inspect a molecular project and plan the shortest path to a simulation-ready system."""
    console = Console()
    if not (dry_run or inspect):
        if manifest_out is not None:
            console.print("[red]--manifest-out requires --dry-run or --inspect.[/]")
        console.print("[yellow]execution not yet available[/] — `simforge assemble` currently supports "
                      "the read-only reasoning layer only:\n"
                      "  simforge assemble --dry-run    (state + plan)\n"
                      "  simforge assemble --inspect    (artifacts + state)")
        raise typer.Exit(EXIT_NOT_AVAILABLE)

    from core.assembly.manifest import ManifestWriteRefused, manifest_json, write_manifest
    from core.assembly.pipeline import AssembleOptions, reason
    from core.assembly.render import render

    decisions: dict[str, str] = {}
    for item in decide:
        if "=" not in item:
            console.print(f"[red]--decide expects ID=KEY, got {item!r}[/]")
            raise typer.Exit(1)
        k, v = item.split("=", 1)
        decisions[k.strip()] = v.strip()
    root = path.resolve()
    if not root.is_dir():
        console.print(f"[red]not a directory: {root}[/]")
        raise typer.Exit(1)

    result = reason(root, AssembleOptions(
        mode="inspect" if inspect and not dry_run else "dry-run",
        allow_order_mapping=allow_order_mapping, fit_threshold_nm=fit_threshold,
        pose_transfer_threshold_nm=pose_transfer_threshold,
        ion_concentration_M=ion_concentration, box_padding_nm=box_padding, cutoff_nm=cutoff,
        decisions=decisions))
    manifest = result.manifest
    if json_out:
        typer.echo(manifest_json(manifest))
    else:
        render(manifest, console, show_artifacts=inspect, show_plan=dry_run or not inspect)
    if manifest_out is not None:
        try:
            out = write_manifest(manifest, manifest_out)
        except ManifestWriteRefused as exc:
            console.print(f"[red]{exc}[/]")
            raise typer.Exit(1)
        if not json_out:
            console.print(f"manifest: {out}")
    if manifest.plan is not None and manifest.plan.status == "decision_required":
        raise typer.Exit(EXIT_DECISION_REQUIRED)
