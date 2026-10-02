"""``simforge assemble --execute`` handler (installed into ``core.assembly.cli``).

Always uses ``default_registry()``; there is no user-facing way to inject
bindings.  Exit codes: 0 converged / nothing to do, 3 decision required,
4 stopped without failure (unsupported/external operation, missing
parameter, blocked, operation limit, lock held), 1 failure or guard.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from rich.console import Console
from rich.markup import escape
from rich.table import Table

from core.assembly_execution.models import RunReport, StopReason

EXIT_OK, EXIT_FAILURE, EXIT_DECISION, EXIT_STOPPED = 0, 1, 3, 4
_STOPPED = {StopReason.UNSUPPORTED_OPERATION, StopReason.EXTERNAL_REQUIRED, StopReason.PARAMETER_REQUIRED,
            StopReason.BLOCKED, StopReason.OPERATION_LIMIT, StopReason.LOCKED}


def exit_code(report: RunReport) -> int:
    if report.ok:
        return EXIT_OK
    if report.stop_reason == StopReason.DECISION_REQUIRED:
        return EXIT_DECISION
    if report.stop_reason in _STOPPED:
        return EXIT_STOPPED
    return EXIT_FAILURE


def handle_execute(root: Path, *, target=None, target_path: Optional[Path] = None, decide=None,
                   max_operations: Optional[int] = None, json_out: bool = False, console: Optional[Console] = None,
                   allow_order_mapping: bool = False, fit_threshold: float = 0.20,
                   pose_transfer_threshold: float = 0.01) -> int:
    from core.assembly.pipeline import AssembleOptions
    from core.assembly_execution.executor import ExecuteOptions, execute
    console = console or Console()
    opts = ExecuteOptions(
        assemble=AssembleOptions(mode="execute", allow_order_mapping=allow_order_mapping,
                                 fit_threshold_nm=fit_threshold, pose_transfer_threshold_nm=pose_transfer_threshold,
                                 target=target),
        decide=dict(decide or {}), max_operations=max_operations,
        target_path=Path(target_path).resolve() if target_path else None)
    report = execute(root, opts)
    if json_out:
        import typer
        typer.echo(report.model_dump_json(indent=2))
    else:
        render_report(report, console)
    return exit_code(report)


def render_report(r: RunReport, console: Console) -> None:
    colour = "green" if r.ok else "yellow" if r.stop_reason in _STOPPED | {StopReason.DECISION_REQUIRED} else "red"
    console.print(f"[bold]assemble --execute[/] {escape(r.root)}")
    console.print(f"stop: [{colour}]{r.stop_reason.value}[/] — {escape(r.message)}")
    console.print(f"operations executed: {r.operations_executed}   iterations: {len(r.iterations)}   "
                  f"progress: {r.final_progress}")
    if r.iterations:
        t = Table(show_header=True, header_style="bold")
        for col in ("#", "state", "plan", "operation", "status", "effect"):
            t.add_column(col)
        for it in r.iterations:
            eff = ""
            if it.effect:
                eff = "ok" if not it.effect.get("missing") else f"missing {it.effect['missing']}"
            t.add_row(str(it.index), it.state_fp[:12], it.plan_status, it.operation or "-",
                      it.outcome.status.value if it.outcome else (it.note or "-"), escape(eff))
        console.print(t)
    console.print("[bold]active frontier[/]")
    console.print(f"  coordinates: {escape(str(r.frontier.get('coordinates')))}")
    console.print(f"  topology:    {escape(str(r.frontier.get('topology')))}")
    if r.workspace_written:
        console.print(f"workspace: {escape(r.workspace)}  (run {r.run_id})")
    else:
        console.print("workspace: nothing written")
    if r.decisions:
        console.print("[bold]decisions required[/]")
        for d in r.decisions:
            console.print(f"  {escape(d['id'])}: {escape(d['question'])}")
            for o in d["options"]:
                console.print(f"     --decide {escape(d['id'])}={escape(o['key'])}   {escape(o['label'])}")
            if d.get("answer_via"):
                console.print(f"     answer via {escape(d['answer_via'])}")
    stale = [a for a in r.decision_answers if a.get("status") == "stale"]
    for a in stale:
        console.print(f"[yellow]stale decision answer ignored[/]: {escape(a['decision_id'])} — {escape(a['reason'])}")
    for i in r.interrupted_operations:
        console.print(f"[yellow]interrupted earlier operation[/] (diagnostic only): {i.get('operation')} "
                      f"run {i.get('run_id')} started {i.get('started_at')}")
    if r.failure:
        f = r.failure
        console.print(f"[red]failure[/] in {escape(f.operation)}: {escape(f.reason)}")
        if f.staging_dir:
            console.print(f"  staging kept for diagnosis: {escape(f.staging_dir)}")
        if f.committed_files:
            console.print(f"  committed files: {escape(', '.join(f.committed_files))}")
        console.print(f"  state before {f.pre_state_fp[:12]} -> now {str(f.current_state_fp)[:12]}")
    if not r.ok and r.stop_reason not in (StopReason.LOCKED,):
        console.print(f"resume (state-based): {escape(r.resume_command)}")


def install() -> None:
    """Register the execute handler with the read-only CLI module."""
    from core.assembly.cli import set_execute_handler
    set_execute_handler(handle_execute)
