"""Artifact lineage read from validated provenance (read-only).

Primary source: the provenance sidecars written by the transactional
primitives (``<output>.provenance.json``) — in the project root and in the
assembly workspace's ``artifacts/`` directory (never any other hidden
directory).  Fallback: journal records of ``output_promoted_provenance_failed``
operations, whose output hashes the executor observed immediately after the
failure.

An edge ``inputs -> outputs`` is *verified* only while every recorded output
file still exists with its recorded hash.  A manually modified output loses
its verified lineage — its descendant status is never inferred from a newer
looking file name or a later mtime.
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from core.assembly.workspace import WorkspaceLayout
from core.provenance import sha256_file

SIDECAR_SUFFIX = ".provenance.json"

#: Operations whose verified sidecar *proves* that an output is the same molecular
#: component as its input (only representation changed), with the blocking postchecks
#: that must all have passed for that claim.  A descendant supersedes its ancestor as a
#: component source ONLY through such an edge — never because it is "newer".
#:   prepare_ligand_parameterization: charges, masses, atom names, atomtype parameters,
#:   bonded/linked terms (every non-type line byte-identical) and one moleculetype kept
IDENTITY_PRESERVING: dict[str, frozenset[str]] = {
    "prepare_ligand_parameterization": frozenset({
        "single_moleculetype", "charges_unchanged", "masses_and_names_unchanged", "atomtype_parameters_unchanged",
        "atoms_use_renamed_types", "atomtype_references_resolve", "no_conflicting_definitions",
        "other_lines_byte_identical"}),
}
#: output roles of one transaction that form a component + companion pair
COMPANION_ROLES: dict[str, str] = {"output_itp": "output_atomtypes"}


@dataclass(frozen=True)
class LineageEdge:
    operation: str
    inputs: tuple[tuple[str, str], ...]                 # (role, sha256)
    outputs: tuple[tuple[str, str, str], ...]           # (role, root-relative path, sha256)
    source: str                                         # "sidecar" | "journal"
    origin: str                                         # sidecar path / journal run id
    verified: bool
    reason: str = ""
    status: str = ""                                    # recorded result status ("succeeded", ...)
    checks: tuple[tuple[str, bool], ...] = ()           # recorded postchecks (name, passed)

    def identity_preserving(self) -> tuple[bool, str]:
        """Does this verified edge prove that its outputs are the same component as its inputs?"""
        required = IDENTITY_PRESERVING.get(self.operation)
        if required is None:
            return False, f"{self.operation} is not an identity-preserving operation"
        if not self.verified:
            return False, f"lineage not verified ({self.reason})"
        if self.source != "sidecar" or self.status != "succeeded":
            return False, f"no succeeded provenance sidecar ({self.source}, {self.status or 'unknown status'})"
        passed = {n for n, ok in self.checks if ok}
        missing = sorted(required - passed)
        if missing:
            return False, f"identity postchecks not passed: {missing}"
        return True, ""

    @property
    def input_shas(self) -> set[str]:
        return {s for _, s in self.inputs}

    @property
    def output_shas(self) -> set[str]:
        return {s for _, _, s in self.outputs}


@dataclass
class Lineage:
    edges: list[LineageEdge] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def verified(self) -> list[LineageEdge]:
        return [e for e in self.edges if e.verified]

    def identity_chain(self, ancestor_sha: str, descendant_sha: str) -> tuple[Optional[list[LineageEdge]], str]:
        """A verified chain ancestor -> descendant made only of identity-preserving edges."""
        chain = self.path_between(ancestor_sha, descendant_sha)
        if not chain:
            return None, "no verified lineage between them"
        for e in chain:
            ok, why = e.identity_preserving()
            if not ok:
                return None, why
        return chain, ""

    def companions(self) -> dict[str, tuple[str, str]]:
        """component sha -> (companion sha, companion path), from the outputs of one verified edge."""
        out: dict[str, tuple[str, str]] = {}
        for e in self.verified:
            by_role = {r: (p, s) for r, p, s in e.outputs}
            for main, comp in COMPANION_ROLES.items():
                if main in by_role and comp in by_role:
                    out[by_role[main][1]] = (by_role[comp][1], by_role[comp][0])
        return out

    def path_between(self, ancestor_sha: str, descendant_sha: str) -> Optional[list[LineageEdge]]:
        """Chain of verified edges leading from ``ancestor_sha`` to ``descendant_sha``."""
        if ancestor_sha == descendant_sha:
            return None
        frontier: list[tuple[str, list[LineageEdge]]] = [(descendant_sha, [])]
        seen = {descendant_sha}
        while frontier:
            sha, chain = frontier.pop(0)
            for e in sorted(self.verified, key=lambda x: (x.source, x.origin)):
                if sha not in e.output_shas:
                    continue
                for parent in sorted(e.input_shas):
                    nchain = [e] + chain
                    if parent == ancestor_sha:
                        return nchain
                    if parent not in seen:
                        seen.add(parent)
                        frontier.append((parent, nchain))
        return None


def _locate(recorded: str, sidecar_dir: Path) -> Path:
    """Outputs sit next to their sidecar; that location wins over the recorded absolute
    path, which may point into another copy of the project."""
    beside = sidecar_dir / Path(recorded).name
    return beside if beside.is_file() else Path(recorded)


def _sidecar_edge(path: Path, layout: WorkspaceLayout) -> Optional[LineageEdge]:
    try:
        doc = json.loads(path.read_text())
    except (OSError, ValueError):
        return None
    # any SimForge transaction sidecar (core.transaction.write_provenance): simforge-op/,
    # simforge-gromacs-op/, simforge-membrane-water/ ... — validated by structure
    if not (isinstance(doc, dict) and re.match(r"^simforge-[a-z-]+/\d", str(doc.get("schema_version", "")))
            and doc.get("operation") and isinstance(doc.get("outputs"), list) and doc["outputs"]
            and isinstance(doc.get("inputs"), list)
            and all(isinstance(f, dict) and f.get("sha256") and f.get("path") for f in doc["outputs"])):
        return None
    inputs = tuple(sorted((str(f.get("role", "")), str(f.get("sha256", ""))) for f in doc.get("inputs", [])
                          if f.get("sha256")))
    outs, verified, reason = [], True, ""
    for f in doc["outputs"]:
        loc = _locate(str(f.get("path", "")), path.parent)
        rel = layout.rel(loc)
        outs.append((str(f.get("role", "")), rel, str(f.get("sha256", ""))))
        cur = sha256_file(loc)
        if cur is None:
            verified, reason = False, f"output {rel} missing"
        elif cur != f.get("sha256"):
            verified, reason = False, f"output {rel} modified after the operation (hash differs from provenance)"
    checks = tuple((str(c.get("name", "")), bool(c.get("passed"))) for c in doc.get("checks", [])
                   if isinstance(c, dict) and c.get("severity", "blocking") == "blocking")
    status = str((doc.get("result") or {}).get("status", ""))
    return LineageEdge(operation=str(doc["operation"]), inputs=inputs, outputs=tuple(sorted(outs)),
                       source="sidecar", origin=layout.rel(path), verified=verified, reason=reason,
                       status=status, checks=checks)


def _journal_edges(layout: WorkspaceLayout) -> tuple[list[LineageEdge], list[str]]:
    edges, warnings = [], []
    if not layout.journal.is_file():
        return edges, warnings
    for n, line in enumerate(layout.journal.read_text().splitlines(), 1):
        if not line.strip():
            continue
        try:
            ev = json.loads(line)
        except ValueError:
            warnings.append(f"journal line {n} unreadable (truncated write?)")
            continue
        lin = ev.get("lineage") if isinstance(ev, dict) else None
        if ev.get("event") != "OPERATION_FINISHED" or not lin or not lin.get("outputs"):
            continue
        outs, verified, reason = [], True, ""
        for o in lin["outputs"]:
            loc = layout.root / o["path"]
            outs.append((o["role"], o["path"], o["sha256"]))
            cur = sha256_file(loc)
            if cur != o["sha256"]:
                verified, reason = False, f"output {o['path']} " + ("missing" if cur is None else "modified")
        edges.append(LineageEdge(operation=str(lin.get("operation", ev.get("operation", ""))),
                                 inputs=tuple(sorted((i["role"], i["sha256"]) for i in lin.get("inputs", []))),
                                 outputs=tuple(sorted(outs)), source="journal",
                                 origin=f"journal:{ev.get('run_id', '?')}", verified=verified, reason=reason))
    return edges, warnings


def read_lineage(layout: WorkspaceLayout, *, listdir=None) -> Lineage:
    lin = Lineage()
    dirs = [layout.root]
    if layout.artifacts.is_dir():
        dirs.append(layout.artifacts)
    for d in dirs:
        names = list(listdir(d)) if listdir is not None else os.listdir(d)
        for name in sorted(names):
            if not name.endswith(SIDECAR_SUFFIX):
                continue
            e = _sidecar_edge(d / name, layout)
            if e is not None:
                lin.edges.append(e)
    jedges, warnings = _journal_edges(layout)
    covered = {frozenset(e.output_shas) for e in lin.edges if e.source == "sidecar"}
    lin.edges += [e for e in jedges if frozenset(e.output_shas) not in covered]   # sidecar wins
    lin.warnings += warnings
    return lin
