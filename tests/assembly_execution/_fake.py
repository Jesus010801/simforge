"""Fake (test-only) bindings for the S5a executor.

They mutate toy projects through the *real* shared transaction
(``core.transaction``: staging, atomic promotion, provenance sidecar) and the
real include-relocation helper, but never call an S2-S4 primitive and never
need GROMACS.  Injected via ``execute(..., registry=...)`` only.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from core.assembly.models import FacetStatus
from core.assembly.operations import by_name
from core.assembly_execution.bindings import (
    Binding, BindingKind, BoundCall, ExecutionContext, Stop, default_registry,
)
from core.assembly_execution.evidence import make_attestation
from core.assembly_execution.includes import relocate_topology, verify_written
from core.assembly_execution.models import OperationOutcome, StopReason
from core.assembly_execution.workspace import call_key
from core.provenance import sha256_file
from core.transaction.files import Staging, commit, default_provenance_path, fingerprint
from core.transaction.models import OperationResult, OpStatus

# ── tiny GRO / TOP text helpers ─────────────────────────────────────────────


def read_gro(path: Path) -> tuple[str, list[str], str]:
    lines = Path(path).read_text().splitlines()
    n = int(lines[1].split()[0])
    return lines[0], lines[2:2 + n], lines[2 + n]


def write_gro_text(title: str, atoms: list[str], box: str) -> str:
    out = []
    for i, a in enumerate(atoms, 1):
        out.append(a[:15] + f"{i % 100000:5d}" + a[20:])
    return "\n".join([title, f"{len(out):5d}", *out, box]) + "\n"


def residues(atoms: list[str]) -> list[list[str]]:
    groups: list[list[str]] = []
    key = None
    for a in atoms:
        k = (a[:5], a[5:10])
        if k != key:
            groups.append([])
            key = k
        groups[-1].append(a)
    return groups


def water_lines(n: int, start_res: int, z0: float = 7.0) -> list[str]:
    out = []
    for i in range(n):
        x, y, z = 0.5 + 0.4 * (i % 10), 0.5 + 0.4 * (i // 10 % 10), z0 + 0.4 * (i // 100)
        for name, (dx, dy) in (("OW", (0, 0)), ("HW1", (0.0957, 0)), ("HW2", (-0.024, 0.0927))):
            out.append(f"{(start_res + i) % 100000:5d}{'SOL':<5s}{name:>5s}{0:5d}{x + dx:8.3f}{y + dy:8.3f}{z:8.3f}")
    return out


def set_count(top_text: str, name: str, count: int) -> str:
    lines = top_text.splitlines()
    out, done, in_mol = [], False, False
    for line in lines:
        s = line.strip()
        if s.startswith("["):
            in_mol = s.replace(" ", "") == "[molecules]"
        if in_mol and s.split()[:1] == [name]:
            if count > 0:
                out.append(f"{name:<16s}{count}")
            done = True
            continue
        out.append(line)
    if not done and count > 0:
        out.append(f"{name:<16s}{count}")
    return "\n".join(out) + "\n"


def count_of(top_text: str, name: str) -> int:
    in_mol = False
    for line in top_text.splitlines():
        s = line.strip()
        if s.startswith("["):
            in_mol = s.replace(" ", "") == "[molecules]"
        elif in_mol and s.split()[:1] == [name]:
            return int(s.split()[1])
    return 0


# ── bindings ────────────────────────────────────────────────────────────────


class _Mutating(Binding):
    kind = BindingKind.MUTATING
    request: dict = {}

    def __init__(self, *, mode: str = "ok", tamper_once: bool = False, facts: Optional[list] = None):
        self.mode = mode                    # ok | reused | fail | precondition | provenance | not_required | rendered | lie
        self.tamper_once = tamper_once
        self.facts = facts or []
        self.calls = 0

    def prepare(self, ctx: ExecutionContext):
        gro, top = ctx.frontier_path("coordinates"), ctx.frontier_path("topology")
        if gro is None or top is None:
            return Stop(StopReason.PARAMETER_REQUIRED, f"{self.operation}: needs a frontier gro + top")
        if self.tamper_once:                # a concurrent edit between observation and execution
            self.tamper_once = False
            title, atoms, box = read_gro(gro)
            gro.write_text(write_gro_text(title + " (edited concurrently)", atoms, box))
        inputs = {"coordinates": gro, "topology": top}
        key = call_key(self.operation, self.request, {r: sha256_file(p) or "" for r, p in inputs.items()})
        return BoundCall(operation=self.operation, request=dict(self.request), inputs=inputs, key=key,
                         outputs={"coordinates": ctx.workspace.artifact_path(self.operation, key, ".gro"),
                                  "topology": ctx.workspace.artifact_path(self.operation, key, ".top")})

    def transform(self, gro: Path, top: Path) -> tuple[str, str]:
        raise NotImplementedError

    def run(self, call: BoundCall, ctx: ExecutionContext) -> OperationOutcome:
        self.calls += 1
        gro, top = call.inputs["coordinates"], call.inputs["topology"]
        out_gro, out_top = call.outputs["coordinates"], call.outputs["topology"]
        if self.mode == "fail":
            return OperationOutcome(status=OpStatus.FAILED, changed=False, message="fake failure",
                                    staging_dir=str(ctx.workspace.artifacts / ".simforge-staging-fake"))
        if self.mode == "precondition":
            return OperationOutcome(status=OpStatus.PRECONDITION_FAILED, changed=False, message="fake precondition")
        if self.mode == "not_required":
            return OperationOutcome(status=OpStatus.NOT_REQUIRED, changed=False, message="already holds")
        if self.mode == "rendered":
            return OperationOutcome(status=OpStatus.RENDERED, changed=False)
        if self.mode == "lie":              # claims a change, writes nothing
            return OperationOutcome(status=OpStatus.SUCCEEDED, changed=True, message="claimed success")
        gro_text, top_text = self.transform(gro, top)
        reloc = relocate_topology(top, out_top, text=top_text)
        if not reloc.ok:
            return OperationOutcome(status=OpStatus.FAILED, changed=False, message="; ".join(reloc.problems))
        if self.mode == "provenance":       # outputs promoted, sidecar lost and not rolled back
            out_gro.write_text(gro_text)
            out_top.write_text(reloc.text)
            return OperationOutcome(status=OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED, changed=True,
                                    message="sidecar could not be promoted")
        res = OperationResult(operation=self.produces[0], status=OpStatus.SUCCEEDED, request=call.request,
                              inputs=[fingerprint("coordinates", gro), fingerprint("topology", top)])
        st = Staging(ctx.workspace.artifacts, self.produces[0])
        st.write("out.gro", gro_text)
        st.write("out.top", reloc.text)
        res = commit(res, st, {"out.gro": ("coordinates", out_gro), "out.top": ("topology", out_top)},
                     default_provenance_path(out_gro))
        assert res.status == OpStatus.SUCCEEDED, res.warnings
        assert not verify_written(out_top, reloc)
        status = OpStatus.REUSED if self.mode == "reused" else OpStatus.SUCCEEDED
        return OperationOutcome(status=status, changed=status == OpStatus.SUCCEEDED,
                                result=res.model_dump(mode="json"),
                                outputs=[{"role": f.role, "path": ctx.workspace.rel(Path(f.path)), "sha256": f.sha256}
                                         for f in res.outputs],
                                output_facts=list(self.facts))


class FakeSolvate(_Mutating):
    operation, covers, produces = "SOLVATE", ("SOLVATE",), ("fake_solvate",)
    request = {"n_water": 10}

    def transform(self, gro, top):
        title, atoms, box = read_gro(gro)
        nres = len(residues(atoms))
        text = top.read_text()
        return (write_gro_text(title, atoms + water_lines(10, nres + 1), box),
                set_count(text, "SOL", count_of(text, "SOL") + 10))


class FakeAddIons(_Mutating):
    """Replace the last water by one CL (toy systems carry +1 e)."""
    operation, covers, produces = "ADD_IONS", ("ADD_IONS",), ("fake_add_ions",)
    request = {"anion": "CL", "seed": 1}

    def transform(self, gro, top):
        title, atoms, box = read_gro(gro)
        res = residues(atoms)
        waters = [i for i, r in enumerate(res) if r[0][5:10].strip() == "SOL"]
        last = res[waters[-1]]
        x, y, z = last[0][20:28], last[0][28:36], last[0][36:44]
        kept = [a for i, r in enumerate(res) if i != waters[-1] for a in r]
        cl = f"{len(res) % 100000:5d}{'CL':<5s}{'CL':>5s}{0:5d}{x}{y}{z}"
        text = top.read_text()
        text = set_count(text, "SOL", count_of(text, "SOL") - 1)
        text = set_count(text, "CL", count_of(text, "CL") + 1)
        return write_gro_text(title, kept + [cl], box), text


class FakeClean(_Mutating):
    """Remove the first water (same assembly rank as its input)."""
    operation, covers, produces = "CLEAN_MEMBRANE_CORE_WATER", ("CLEAN_MEMBRANE_CORE_WATER",), ("fake_clean",)
    attestable_facets = frozenset({"membrane_core_water"})
    request = {"remove": "first_water"}

    def transform(self, gro, top):
        title, atoms, box = read_gro(gro)
        res = residues(atoms)
        first = next(i for i, r in enumerate(res) if r[0][5:10].strip() == "SOL")
        kept = [a for i, r in enumerate(res) if i != first for a in r]
        text = top.read_text()
        return write_gro_text(title, kept, box), set_count(text, "SOL", count_of(text, "SOL") - 1)


class FakeValidate(Binding):
    """Read-only check that attests ``facet`` on the exact frontier."""
    kind = BindingKind.VALIDATING

    def __init__(self, operation: str, facet: str, status: str = "satisfied", *, result: str = "succeeded",
                 attest: bool = True, write_file: bool = False, claim_changed: bool = False,
                 request: Optional[dict] = None):
        self.operation, self.covers = operation, (operation,)
        self.attestable_facets = frozenset({facet})
        self.facet, self.status, self.result = facet, status, result
        self.attest, self.write_file, self.claim_changed = attest, write_file, claim_changed
        self.request = request or {"check": "fake"}
        self.calls = 0

    def prepare(self, ctx):
        return BoundCall(operation=self.operation, request=self.request,
                         inputs={"coordinates": ctx.frontier_path("coordinates")})

    def run(self, call, ctx):
        self.calls += 1
        if self.write_file:
            (ctx.root / "validator_side_effect.txt").write_text("oops\n")
        atts = []
        if self.attest:
            atts.append(make_attestation(ctx.frontier, self.facet, FacetStatus(self.status),
                                         validator=f"fake.{self.operation.lower()}/1", request=self.request,
                                         summary={"calls": self.calls}).model_dump(mode="json"))
        return OperationOutcome(status=OpStatus(self.result), changed=self.claim_changed, attestations=atts)


def registry(*bindings: Binding):
    return default_registry().with_bindings(*bindings)


def tail_registry(**kw):
    """SOLVATE + ADD_IONS + GROMPP_PREFLIGHT + membrane-water checks, all fake."""
    return registry(FakeSolvate(), FakeAddIons(),
                    FakeValidate("GROMPP_PREFLIGHT", "preflight"),
                    FakeValidate("VALIDATE_MEMBRANE_CORE_WATER", "membrane_core_water", **kw),
                    FakeClean(facts=[{"facet": "membrane_core_water", "status": "satisfied",
                                      "validator": "fake.clean/1", "request": {"remove": "first_water"}}]))


assert by_name("SOLVATE")
