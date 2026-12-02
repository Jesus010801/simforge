"""Relocate a GROMACS topology into the assembly workspace without copying its includes.

``grompp`` resolves a quoted ``#include "x.itp"`` relative to the directory of
the file containing it (then the ``-I`` / ``GMXLIB`` search path).  A master
topology generated in ``.simforge/assembly/artifacts/`` therefore needs its
*top-level* quoted includes rewritten to relative paths that reach the very
same files; nested includes live inside those (unmoved) files and keep
resolving from their own directories.

For every quoted include::

    original spec -> resolved target (from the source topology's directory)
                  -> sha256 -> rewritten relative spec (from the destination)
                  -> resolved again -> same target and same sha256

``#include <...>`` (library search path) is never rewritten.  A quoted
include that resolves only through the library search path is left unchanged
— unless a different file of that name would shadow it at the destination,
which is reported as a problem.  An include that does not resolve at all is a
problem: a generated topology must never work only because the current
working directory happens to be convenient.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Sequence

from core.provenance import sha256_file

_QUOTED = re.compile(r'^(\s*#include\s+")([^"]+)(".*)$')
_ANGLE = re.compile(r'^\s*#include\s+<([^>]+)>')


@dataclass
class IncludeRewrite:
    line: int
    spec: str
    kind: str                                   # quoted | system
    action: str                                 # rewritten | unchanged | library | system | unresolved | shadowed
    original: Optional[str] = None              # resolved absolute target
    sha256: Optional[str] = None
    rewritten: Optional[str] = None
    verified: Optional[bool] = None
    reason: str = ""


@dataclass
class RelocatedTopology:
    source: str
    destination: str
    text: str
    rewrites: list[IncludeRewrite] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.problems


def _relposix(target: Path, start: Path) -> str:
    return Path(os.path.relpath(target, start)).as_posix()


def relocate_topology(source_top: Path, dest_top: Path, *, text: Optional[str] = None,
                      search_dirs: Sequence[Path] = ()) -> RelocatedTopology:
    """Return the text of ``source_top`` (or ``text``, interpreted as living at
    ``source_top``) with its quoted includes rewritten for ``dest_top``."""
    source_top, dest_top = Path(source_top).resolve(), Path(dest_top).resolve()
    src_dir, dst_dir = source_top.parent, dest_top.parent
    body = source_top.read_text() if text is None else text
    out_lines: list[str] = []
    rep = RelocatedTopology(source=str(source_top), destination=str(dest_top), text="")
    for n, line in enumerate(body.splitlines(keepends=True), 1):
        stripped = line.rstrip("\r\n")
        eol = line[len(stripped):]
        m = _QUOTED.match(stripped)
        if not m:
            a = _ANGLE.match(stripped)
            if a:
                rep.rewrites.append(IncludeRewrite(n, a.group(1), "system", "system",
                                                   reason="library include (<...>) is never rewritten"))
            out_lines.append(line)
            continue
        spec = m.group(2)
        local = (src_dir / spec) if not Path(spec).is_absolute() else Path(spec)
        if local.is_file():
            target = local.resolve()
            sha = sha256_file(target)
            new_spec = spec if Path(spec).is_absolute() else _relposix(target, dst_dir)
            again = (dst_dir / new_spec).resolve() if not Path(new_spec).is_absolute() else Path(new_spec).resolve()
            ok = again == target and sha256_file(again) == sha
            rw = IncludeRewrite(n, spec, "quoted", "unchanged" if new_spec == spec else "rewritten",
                                original=str(target), sha256=sha, rewritten=new_spec, verified=ok)
            if not ok:
                rw.reason = f"rewritten include {new_spec!r} does not resolve to {target}"
                rep.problems.append(f"line {n}: {rw.reason}")
            rep.rewrites.append(rw)
            out_lines.append(m.group(1) + new_spec + m.group(3) + eol)
            continue
        lib = next((Path(d) / spec for d in search_dirs if (Path(d) / spec).is_file()), None)
        if lib is not None:
            shadow = dst_dir / spec
            rw = IncludeRewrite(n, spec, "quoted", "library", original=str(lib.resolve()),
                                sha256=sha256_file(lib), rewritten=spec, verified=True,
                                reason="resolved through the library search path; unchanged")
            if shadow.is_file() and shadow.resolve() != lib.resolve():
                rw.action, rw.verified = "shadowed", False
                rw.reason = f"{shadow} would shadow the library file {lib}"
                rep.problems.append(f"line {n}: {rw.reason}")
            rep.rewrites.append(rw)
            out_lines.append(line)
            continue
        rep.rewrites.append(IncludeRewrite(n, spec, "quoted", "unresolved", verified=False,
                                           reason=f"does not resolve from {src_dir} or the library path"))
        rep.problems.append(f"line {n}: #include \"{spec}\" does not resolve from {src_dir}")
        out_lines.append(line)
    rep.text = "".join(out_lines)
    return rep


def verify_written(dest_top: Path, report: RelocatedTopology) -> list[str]:
    """Re-read the written topology: every rewritten include must resolve, from the
    file's own directory, to the recorded target with the recorded hash."""
    dest_top = Path(dest_top).resolve()
    problems = []
    lines = dest_top.read_text().splitlines()
    for rw in report.rewrites:
        if rw.action not in ("rewritten", "unchanged"):
            continue
        m = _QUOTED.match(lines[rw.line - 1]) if rw.line - 1 < len(lines) else None
        if not m or m.group(2) != rw.rewritten:
            problems.append(f"line {rw.line}: include not found as written")
            continue
        p = Path(m.group(2))
        resolved = (p if p.is_absolute() else dest_top.parent / p).resolve()
        if str(resolved) != rw.original or sha256_file(resolved) != rw.sha256:
            problems.append(f"line {rw.line}: {m.group(2)!r} resolves to {resolved}, expected {rw.original}")
    return problems
