"""``simforge assemble`` — registered from the root ``cli.py`` (one line).

``--dry-run`` and ``--inspect`` are strictly read-only.  The only write they
can ever perform is an explicitly requested ``--manifest-out FILE``; ``--decide``
answers are applied ephemerally and never persisted.  Plain ``simforge
assemble`` executes nothing.  Execution requires the explicit ``--execute``
flag, whose handler is *registered* by ``core.assembly_execution`` (this
package never imports the executor or any mutating primitive).
"""
from __future__ import annotations

from pathlib import Path
from typing import Callable, Optional

import typer
from rich.console import Console

EXIT_NOT_AVAILABLE = 2
EXIT_DECISION_REQUIRED = 3

#: installed by ``core.assembly_execution.cli.install()`` (dependency inversion)
_EXECUTE_HANDLER: Optional[Callable[..., int]] = None


def set_execute_handler(fn: Optional[Callable[..., int]]) -> None:
    global _EXECUTE_HANDLER
    _EXECUTE_HANDLER = fn


def _load_target(console: Console, target: Optional[Path]):
    if target is None:
        return None
    from core.assembly.target import AssemblyTarget
    try:
        return AssemblyTarget.from_file(target)
    except Exception as exc:
        console.print(f"[red]invalid assembly target {target}: {exc}[/]")
        raise typer.Exit(1)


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
    ion_concentration: Optional[float] = typer.Option(None, "--ion-concentration", help="Target salt "
                                                      "concentration (M). Reasoning default: 0.15."),
    box_padding: Optional[float] = typer.Option(None, "--box-padding", help="Required solvent padding (nm) "
                                                "for an unsolvated box. Reasoning default: 1.0."),
    cutoff: Optional[float] = typer.Option(None, "--cutoff", help="Interaction cutoff (nm) used for the box "
                                           "check. Reasoning default: 1.2."),
    decide: list[str] = typer.Option([], "--decide", help="Resolve a reported decision: ID=KEY (repeatable). "
                                     "Ephemeral with --dry-run/--inspect; persisted (fingerprint-bound) "
                                     "with --execute."),
    target: Optional[Path] = typer.Option(None, "--target", help="Assembly target (YAML): desired box, "
                                          "solvent, ions, membrane-water, preflight values. Replaces "
                                          "--ion-concentration/--box-padding/--cutoff."),
    execute: bool = typer.Option(False, "--execute", help="Execute: observe, plan, run ONE operation, "
                                 "re-observe, replan — until simulation_ready, a decision or a stop. Writes "
                                 "only under <dir>/.simforge/assembly/."),
    max_operations: Optional[int] = typer.Option(None, "--max-operations", help="With --execute: stop after "
                                                 "this many operations."),
) -> None:
    """Inspect a molecular project and plan the shortest path to a simulation-ready system."""
    console = Console()
    legacy_flags = [n for n, v in (("--ion-concentration", ion_concentration), ("--box-padding", box_padding),
                                   ("--cutoff", cutoff)) if v is not None]
    if target is not None and legacy_flags:
        console.print(f"[red]--target replaces {', '.join(legacy_flags)}; give the values in the target.[/]")
        raise typer.Exit(1)
    if execute:
        if dry_run or inspect or manifest_out is not None:
            console.print("[red]--execute cannot be combined with --dry-run, --inspect or --manifest-out "
                          "(execution snapshots live under .simforge/assembly/runs/).[/]")
            raise typer.Exit(1)
        if _EXECUTE_HANDLER is None:
            console.print("[red]assemble execution is not installed in this build.[/]")
            raise typer.Exit(EXIT_NOT_AVAILABLE)
        decisions = _parse_decide(console, decide)
        root = path.resolve()
        if not root.is_dir():
            console.print(f"[red]not a directory: {root}[/]")
            raise typer.Exit(1)
        tgt = _load_target(console, target)
        if tgt is None and legacy_flags:
            from core.assembly.target import AssemblyTarget, BoxTarget, IonTarget
            tgt = AssemblyTarget(
                ions=IonTarget(concentration_M=ion_concentration),
                box=BoxTarget(mode="padding" if box_padding is not None else "preserve",
                              padding_nm=box_padding, cutoff_nm=cutoff))
        code = _EXECUTE_HANDLER(root, target=tgt, target_path=target, decide=decisions,
                                max_operations=max_operations, json_out=json_out, console=console,
                                allow_order_mapping=allow_order_mapping, fit_threshold=fit_threshold,
                                pose_transfer_threshold=pose_transfer_threshold)
        raise typer.Exit(code)
    if max_operations is not None:
        console.print("[red]--max-operations requires --execute.[/]")
        raise typer.Exit(1)
    if not (dry_run or inspect):
        if manifest_out is not None:
            console.print("[red]--manifest-out requires --dry-run or --inspect.[/]")
        console.print("[yellow]execution not yet available[/] without an explicit flag — plain "
                      "`simforge assemble` never modifies anything:\n"
                      "  simforge assemble --dry-run    (state + plan)\n"
                      "  simforge assemble --inspect    (artifacts + state)\n"
                      "  simforge assemble --execute    (explicit execution into .simforge/assembly/)")
        raise typer.Exit(EXIT_NOT_AVAILABLE)

    from core.assembly.manifest import ManifestWriteRefused, manifest_json, write_manifest
    from core.assembly.pipeline import AssembleOptions, reason
    from core.assembly.render import render

    decisions = _parse_decide(console, decide)
    tgt = _load_target(console, target)
    root = path.resolve()
    if not root.is_dir():
        console.print(f"[red]not a directory: {root}[/]")
        raise typer.Exit(1)

    result = reason(root, AssembleOptions(
        mode="inspect" if inspect and not dry_run else "dry-run",
        allow_order_mapping=allow_order_mapping, fit_threshold_nm=fit_threshold,
        pose_transfer_threshold_nm=pose_transfer_threshold,
        ion_concentration_M=ion_concentration, box_padding_nm=box_padding, cutoff_nm=cutoff,
        decisions=decisions, target=tgt))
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


def _parse_decide(console: Console, decide: list[str]) -> dict[str, str]:
    decisions: dict[str, str] = {}
    for item in decide:
        if "=" not in item:
            console.print(f"[red]--decide expects ID=KEY, got {item!r}[/]")
            raise typer.Exit(1)
        k, v = item.split("=", 1)
        decisions[k.strip()] = v.strip()
    return decisions
