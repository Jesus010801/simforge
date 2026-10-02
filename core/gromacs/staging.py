"""Staging, atomic promotion, overwrite policy and the provenance sidecar.

Transaction::

    check targets (overwrite policy) -> open private staging dir next to the
    outputs -> stage inputs under fixed names -> run gmx there (mdout.mdp,
    #backups#, .tpr, .ndx never reach the user's directory) -> validate ->
    ``commit``: write the sidecar *inside staging* (fingerprints of the staged
    outputs under their final paths) -> back up any file being overwritten ->
    promote outputs -> promote the sidecar

Outputs and sidecar are one logical operation: if the sidecar cannot be
promoted, the promoted outputs are moved back (and overwritten files
restored) and the result is ``failed``; only if that rollback is impossible is
the result ``output_promoted_provenance_failed`` — never ``succeeded``.
If any blocking check fails nothing is promoted and the staging directory is
kept (its path is reported) for diagnosis.
"""
from __future__ import annotations

import json
import os
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Optional

from core.gromacs.models import FileFingerprint, OperationResult, OpStatus, Violation
from core.provenance import sha256_file, simforge_version

PROVENANCE_SUFFIX = ".provenance.json"


def fingerprint(role: str, path: Path) -> FileFingerprint:
    p = Path(path)
    return FileFingerprint(role=role, path=str(p.resolve()), sha256=sha256_file(p) or "",
                           size_bytes=p.stat().st_size)


def default_provenance_path(primary_output: Path) -> Path:
    return Path(str(primary_output) + PROVENANCE_SUFFIX)


def target_violations(outputs: dict[str, Path], inputs: dict[str, Path], *,
                      overwrite: bool) -> list[Violation]:
    """Outputs must be new files unless overwrite=True, and never an input."""
    out: list[Violation] = []
    resolved_inputs = {Path(p).resolve() for p in inputs.values()}
    seen: set[Path] = set()
    for role, p in outputs.items():
        rp = Path(p).resolve()
        if rp in resolved_inputs:
            out.append(Violation(field=role, message=f"output {p} is also an input; inputs are immutable"))
        if rp in seen:
            out.append(Violation(field=role, message=f"output {p} requested twice"))
        seen.add(rp)
        if not rp.parent.is_dir():
            out.append(Violation(field=role, message=f"output directory does not exist: {rp.parent}"))
        elif rp.exists() and not overwrite:
            out.append(Violation(field=role, message=f"{p} exists; refusing to overwrite (overwrite=True to allow)"))
        elif rp.exists() and rp.is_dir():
            out.append(Violation(field=role, message=f"{p} is a directory"))
    return out


class Staging:
    def __init__(self, anchor_dir: Path, operation: str):
        self.path = Path(tempfile.mkdtemp(prefix=f".simforge-staging-{operation}-", dir=str(anchor_dir)))

    def stage(self, src: Path, name: str) -> Path:
        dst = self.path / name
        shutil.copy2(src, dst)
        return dst

    def write(self, name: str, text: str) -> Path:
        dst = self.path / name
        dst.write_text(text)
        return dst


    def discard(self) -> None:
        shutil.rmtree(self.path, ignore_errors=True)


# ── provenance sidecar ──────────────────────────────────────────────────────

def write_provenance(result: OperationResult, path: Path) -> None:
    doc = {
        "schema_version": result.schema_version,
        "operation": result.operation,
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "simforge_version": result.simforge_version or simforge_version(),
        "gromacs_version": result.gromacs_version,
        "request": result.request,
        "inputs": [f.model_dump() for f in result.inputs],
        "outputs": [f.model_dump() for f in result.outputs],
        "invocations": [i.model_dump() for i in result.invocations],
        "staged_files": result.staged_files,
        "checks": [c.model_dump() for c in result.checks],
        "result": result.model_dump(mode="json", exclude={"inputs", "outputs", "invocations", "checks",
                                                          "staged_files", "request", "preconditions"}),
    }
    Path(path).write_text(json.dumps(doc, indent=2, default=str) + "\n")


def try_reuse(operation: str, request: dict, inputs: dict[str, Path], outputs: dict[str, Path],
              provenance: Path, gromacs_version: Optional[str]) -> tuple[Optional[dict], str]:
    """Return ``(sidecar, "")`` when reuse is valid, else ``(None, reason)``.

    Valid only if: same operation and normalized request, every input hash and
    every output hash equal to the recorded ones, and the same GROMACS version.
    A target file merely existing is never sufficient.
    """
    if not provenance.is_file():
        return None, "no provenance sidecar"
    try:
        doc = json.loads(provenance.read_text())
    except (OSError, ValueError):
        return None, "unreadable provenance sidecar"
    if doc.get("operation") != operation:
        return None, "different operation"
    if doc.get("request") != request:
        return None, "normalized request differs"
    if doc.get("gromacs_version") != gromacs_version:
        return None, f"GROMACS version differs ({doc.get('gromacs_version')} vs {gromacs_version})"
    rec_in = {f["role"]: f["sha256"] for f in doc.get("inputs", [])}
    rec_out = {f["role"]: f["sha256"] for f in doc.get("outputs", [])}
    for role, p in inputs.items():
        if not Path(p).is_file() or rec_in.get(role) != sha256_file(p):
            return None, f"input {role} changed"
    for role, p in outputs.items():
        if not Path(p).is_file() or rec_out.get(role) != sha256_file(p):
            return None, f"output {role} missing or changed"
    return doc, ""


def finish_failed(result: OperationResult, staging: Optional[Staging], status: OpStatus) -> OperationResult:
    result.status = status
    if staging is not None:
        result.staging_dir = str(staging.path)
    return result


# ── execution inside the staging directory ─────────────────────────────────

def run_staged(args: list[str], staging: Staging, *, gmx: str, stdin: Optional[str] = None,
               timeout: float = 3600.0):
    """Run one gmx command in the staging dir via the shared runner; return a record."""
    from core.gromacs.models import GmxInvocation
    from core.gromacs.runner import gmx_error_summary, run_gmx
    r = run_gmx(args, stdin=stdin, gmx=gmx, cwd=staging.path, timeout=timeout)
    return r, GmxInvocation(argv=[gmx, *args], stdin=stdin, returncode=r.returncode,
                            duration_s=round(r.duration_s, 3), gmx_version=r.gmx_version,
                            stdout_tail=r.tail("stdout"), stderr_tail=r.tail("stderr"),
                            error_summary="" if r.ok else gmx_error_summary(r.stderr))


def result_from_sidecar(cls, doc: dict, prov: Path):
    """Rebuild a typed result from a valid sidecar (status ``reused``)."""
    data = dict(doc.get("result", {}))
    data.update(request=doc["request"], inputs=doc["inputs"], outputs=doc["outputs"],
                invocations=doc["invocations"], checks=doc["checks"], staged_files=doc.get("staged_files", {}))
    data["status"] = OpStatus.REUSED
    data["provenance_path"] = str(prov)
    data["staging_dir"] = None
    return cls.model_validate(data)


#: indirection so tests can simulate a filesystem failure during promotion
_replace = os.replace
_PROV_STAGED = "provenance.json"


def commit(result: OperationResult, st: Staging, mapping: dict[str, tuple[str, Path]], prov: Path) -> OperationResult:
    """Promote ``mapping`` (staged name -> (role, final path)) and the sidecar as one unit."""
    result.outputs = [FileFingerprint(role=role, path=str(Path(final).resolve()),
                                      sha256=sha256_file(st.path / name) or "",
                                      size_bytes=(st.path / name).stat().st_size)
                      for name, (role, final) in mapping.items()]
    result.status = OpStatus.SUCCEEDED
    result.staging_dir = None
    result.provenance_path = str(prov)
    try:
        write_provenance(result, st.path / _PROV_STAGED)
    except OSError as exc:
        result.outputs = []
        result.provenance_path = None
        result.warnings.append(f"provenance could not be written; nothing promoted: {exc}")
        return finish_failed(result, st, OpStatus.FAILED)

    plan = [(st.path / name, Path(final)) for name, (_, final) in mapping.items()] + [(st.path / _PROV_STAGED, prov)]
    backups: list[tuple[Path, Path]] = []
    promoted: list[tuple[Path, Path]] = []
    try:
        for k, (_, final) in enumerate(plan):
            if final.exists():                         # only reachable with overwrite=True
                keep = st.path / f".previous-{k}"
                _replace(final, keep)
                backups.append((keep, final))
        for src, final in plan:
            _replace(src, final)
            promoted.append((src, final))
    except OSError as exc:
        rolled_back = True
        for src, final in reversed(promoted):
            try:
                _replace(final, src)
            except OSError:
                rolled_back = False
        for keep, final in backups:
            try:
                _replace(keep, final)
            except OSError:
                rolled_back = False
        result.outputs = []
        result.provenance_path = None
        if rolled_back:
            result.warnings.append(f"promotion failed ({exc}); outputs rolled back, previous files restored")
            return finish_failed(result, st, OpStatus.FAILED)
        result.warnings.append(f"promotion failed ({exc}) and could not be fully rolled back: outputs may be "
                               "present without their provenance sidecar")
        return finish_failed(result, st, OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED)
    st.discard()
    return result
