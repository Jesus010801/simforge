"""S5b: the real post-topology bindings through the fixed-point executor.

Tiny real-GROMACS system (``tests/fixtures/gromacs_tiny``: a +2 e peptide in
oplsaa/tip3p, boxed here with the S2 ``set_box`` primitive) and the synthetic
membrane channel of S4 (``tests/membrane_water_fixtures``).
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

from cli import cli
from core.assembly.attestations import read_attestations
from core.assembly.models import ArtifactStatus, FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly.workspace import WorkspaceLayout
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.includes import relocate_topology
from core.assembly_execution.models import StopReason
from core.gromacs.box import set_box
from core.gromacs.models import BoxRequest
from core.transaction.models import OpStatus
from tests.assembly_execution.conftest import journal, tree_hash, user_files
from tests.gromacs._helpers import FIXTURE, requires_gmx
from tests.membrane_water_fixtures import write_channel_system

EM_MDP = ("integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
          "rvdw = 1.0\npbc = xyz\n")
IONS = {"neutralize": True, "concentration_M": 0.15, "concentration_basis": "box_volume", "cation": "NA",
        "anion": "CL", "seed": 7, "mdp": "SIMFORGE_DEFAULT_IONIZATION"}


def target(**kw) -> AssemblyTarget:
    doc = {"ions": dict(IONS), "preflight": {"mdp": "em.mdp"}}
    for k, v in kw.items():
        if v is None:
            doc.pop(k, None)
        else:
            doc[k] = v
    return AssemblyTarget.model_validate(doc)


def run(root, t, **kw):
    return execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), **kw))


def observe(root, t):
    return reason(root, AssembleOptions(mode="execute", target=t))


def ops(r):
    return [it.operation for it in r.iterations if it.outcome is not None]


def attestations(root):
    return [a for a, _ in read_attestations(WorkspaceLayout(root))[0]]


@pytest.fixture
def tiny(tmp_path) -> Path:
    """Boxed (4 nm, S2 set_box), unsolvated, +2 e peptide; topology from pdb2gmx."""
    src, root = tmp_path / "src", tmp_path / "tiny"
    src.mkdir(), root.mkdir()
    r = set_box(FIXTURE / "tiny.gro", src / "system.gro", BoxRequest(mode="vectors", vectors_nm=(4, 4, 4),
                                                                    center=True))
    assert r.status == OpStatus.SUCCEEDED
    shutil.copy(src / "system.gro", root / "system.gro")
    for f in ("topol.top", "posre.itp"):
        shutil.copy(FIXTURE / f, root / f)
    (root / "em.mdp").write_text(EM_MDP)
    return root


@pytest.fixture
def channel(tmp_path) -> Path:
    root = tmp_path / "channel"
    write_channel_system(root)
    (root / "em.mdp").write_text(EM_MDP)
    return root


CHANNEL = {"ions": {"neutralize": True, "concentration_M": 0.0, "cation": "NA", "anion": "CL"},
           "preflight": {"mdp": "em.mdp"}}


# ── tiny real system: solvate -> ions -> validation -> preflight ────────────

@requires_gmx
def test_tiny_real_convergence_and_idempotency(tiny):
    before = user_files(tiny)
    r = run(tiny, target())
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert ops(r) == ["SOLVATE", "ADD_IONS", "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT"]
    assert not {"VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER"} & {
        o for it in r.iterations for o in it.planned}                     # no membrane: never planned
    assert r.final_facets["membrane_core_water"] == "not_applicable"
    assert set(r.final_facets.values()) <= {"satisfied", "not_applicable"}
    ions = r.iterations[1].outcome.result
    assert ions["n_cations"] - ions["n_anions"] == -2 and abs(ions["net_charge_after_e"]) < 1e-6
    assert r.iterations[1].effect["observed"]["ions"] == "unknown"        # deferred to the validation
    assert r.iterations[2].effect["observed"]["ions"] == "satisfied"
    assert user_files(tiny) == before                                      # user files untouched
    snapshot = tree_hash(tiny)
    r2 = run(tiny, target())                                                # second run
    assert r2.stop_reason == StopReason.NOTHING_TO_DO and r2.operations_executed == 0
    assert not r2.workspace_written and tree_hash(tiny) == snapshot


@requires_gmx
def test_solvate_output_becomes_the_verified_frontier(tiny):
    r = run(tiny, target(), max_operations=1)
    assert ops(r) == ["SOLVATE"] and r.iterations[-1].planned[0] == "ADD_IONS"     # replanned from state
    o = observe(tiny, target())
    assert o.frontier["coordinates_path"].startswith(".simforge/assembly/artifacts/solvate-")
    edge = [e for e in o.lineage.verified if e.operation == "solvate"]
    assert edge and o.frontier["coordinates"] in edge[0].output_shas
    by = {a.path: a for a in o.manifest.artifacts}
    assert by["system.gro"].status == ArtifactStatus.SUPERSEDED
    # the relocated input topology is an internal artifact, never a frontier candidate
    assert not [p for p in by if "/.input-" in p]
    hidden = list((tiny / ".simforge/assembly/artifacts").glob(".input-*.top"))
    assert len(hidden) == 1 and (hidden[0].parent / (hidden[0].name + ".provenance.json")).is_file()
    assert o.state.facets["solvent"].status == FacetStatus.SATISFIED
    assert o.state.facets["topology_synchronized"].status == FacetStatus.SATISFIED


@requires_gmx
def test_relocated_includes_resolve_to_the_same_files(tiny, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                                             # never relies on the cwd
    run(tiny, target(), max_operations=1)
    out_top = next((tiny / ".simforge/assembly/artifacts").glob("solvate-*.top"))
    text = out_top.read_text()
    assert '#include "../../../posre.itp"' in text and '#include "oplsaa.ff/tip3p.itp"' in text
    rep = relocate_topology(out_top, out_top)                               # resolves from its own directory
    rewritten = [r for r in rep.rewrites if r.spec == "../../../posre.itp"]
    assert rewritten and rewritten[0].original == str((tiny / "posre.itp").resolve())


@requires_gmx
def test_missing_target_parameters_are_decisions(tiny):
    r = run(tiny, target(ions=None, preflight=None))
    assert r.stop_reason == StopReason.DECISION_REQUIRED and ops(r) == ["SOLVATE"]
    ids = {d["id"] for d in r.decisions}
    assert {"target.ions.neutralize", "target.ions.concentration_M", "target.ions.cation", "target.ions.anion",
            "target.ions.seed", "target.ions.mdp"} <= ids
    assert all(d["answer_via"].startswith("--target") for d in r.decisions)
    r2 = run(tiny, target(preflight=None))                                    # ions given; preflight MDP not
    assert r2.stop_reason == StopReason.DECISION_REQUIRED
    assert ops(r2) == ["ADD_IONS", "VALIDATE_ION_STATE"]
    assert [d["id"] for d in r2.decisions] == ["target.preflight.mdp"]


@requires_gmx
def test_unexpected_preflight_warning_fails_then_declared_warning_passes(tiny):
    t = AssemblyTarget.model_validate({"solvent": {"mode": "none"}, "preflight": {"mdp": "em.mdp"}})
    r = run(tiny, t)                                       # +2 e under PME, no ionization wanted
    assert ops(r) == ["GROMPP_PREFLIGHT"] and r.stop_reason == StopReason.OPERATION_FAILED
    assert "unexpected warning" in r.failure.reason and "net charge" in r.failure.reason
    assert r.failure.staging_dir and Path(r.failure.staging_dir).is_dir()
    assert not Path(r.failure.staging_dir).is_relative_to(tiny)              # outside the project
    assert not attestations(tiny)
    shutil.rmtree(r.failure.staging_dir)
    t2 = AssemblyTarget.model_validate({"solvent": {"mode": "none"},
                                        "preflight": {"mdp": "em.mdp",
                                                      "expected_warnings": ["net_charge_before_ionization"]}})
    r2 = run(tiny, t2)
    assert r2.stop_reason == StopReason.CONVERGED and ops(r2) == ["GROMPP_PREFLIGHT"]


@requires_gmx
def test_resume_after_a_real_failure(tiny):
    bad = dict(IONS, cation="XX")                          # not defined by the topology -> precondition
    r = run(tiny, target(ions=bad))
    assert ops(r) == ["SOLVATE", "ADD_IONS"] and r.stop_reason == StopReason.PRECONDITION_FAILED
    assert "'XX'" in r.failure.reason and r.failure.current_facets["solvent"] == "satisfied"
    assert r.frontier["coordinates"].startswith(".simforge/assembly/artifacts/solvate-")
    r2 = run(tiny, target())                               # same command, corrected target
    assert r2.stop_reason == StopReason.CONVERGED
    assert ops(r2) == ["ADD_IONS", "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT"]     # SOLVATE not repeated


@requires_gmx
def test_preflight_attestation_is_bound_to_mdp_and_gromacs(tiny, monkeypatch):
    run(tiny, target())
    (pre,) = [a for a in attestations(tiny) if a.facet == "preflight"]
    assert {b.role for b in pre.inputs} == {"coordinates", "topology", "topology_closure", "mdp"}
    assert pre.request["gromacs_version"] and pre.request["mdp_sha256"]
    assert observe(tiny, target()).state.facets["preflight"].status == FacetStatus.SATISFIED
    import core.provenance
    monkeypatch.setattr(core.provenance, "gromacs_version", lambda: "1999.9")
    assert observe(tiny, target()).state.facets["preflight"].status == FacetStatus.UNKNOWN
    monkeypatch.undo()
    (tiny / "em.mdp").write_text(EM_MDP + "nstlist = 10\n")                 # the attested MDP changed
    o = observe(tiny, target())
    assert o.state.facets["preflight"].status == FacetStatus.UNKNOWN
    r = run(tiny, target())
    assert ops(r) == ["GROMPP_PREFLIGHT"] and r.stop_reason == StopReason.CONVERGED


@requires_gmx
def test_ion_validation_follows_the_target(tiny):
    run(tiny, target())
    t = target(ions=dict(IONS, concentration_M=0.30))           # a different ionic target
    o = observe(tiny, t)
    assert o.state.facets["ions"].status == FacetStatus.UNKNOWN            # old conformance is stale
    r = run(tiny, t)
    assert ops(r) == ["VALIDATE_ION_STATE"]
    (att,) = [a for a in attestations(tiny) if a.facet == "ions" and a.request["target_ions"]["concentration_M"] == 0.3]
    assert att.status == FacetStatus.INCONSISTENT and not att.summary["checks"]["concentration"]["passed"]
    assert r.stop_reason == StopReason.BLOCKED                  # never re-ionizes an ionized system


@requires_gmx
def test_cli_execute_with_a_target_file(tiny):
    (tiny / "assembly_target.yaml").write_text(yaml.safe_dump(json.loads(target().model_dump_json())))
    res = CliRunner().invoke(cli, ["assemble", str(tiny), "--execute", "--target", str(tiny / "assembly_target.yaml")])
    assert res.exit_code == 0, res.output
    assert "converged" in res.output and "add-ions-" in res.output
    res = CliRunner().invoke(cli, ["assemble", str(tiny), "--dry-run", "--target", str(tiny / "assembly_target.yaml")])
    assert res.exit_code == 0 and "none" in res.output


# ── synthetic membrane: validate -> clean -> replan ─────────────────────────

@requires_gmx
def test_membrane_validate_clean_converges(channel):
    t = AssemblyTarget.model_validate(CHANNEL)
    r = run(channel, t)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert ops(r) == ["VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER", "GROMPP_PREFLIGHT"]
    v, c = r.iterations[0], r.iterations[1]
    assert v.effect["observed"]["membrane_core_water"] == "inconsistent" and not v.outcome.changed
    assert c.outcome.result["n_removed"] == 3 and c.outcome.result["n_preserved"] == 4
    assert c.effect["observed"]["membrane_core_water"] == "satisfied"
    atts = attestations(channel)
    (validated,) = [a for a in atts if a.validator.startswith("core.membrane_ops.classify")]
    (cleaned,) = [a for a in atts if a.validator.startswith("core.membrane_ops.clean")]
    assert validated.status == FacetStatus.INCONSISTENT and validated.summary["n_remove"] == 3
    assert cleaned.summary["classification_reused"] is True                 # same run, same coordinates
    assert cleaned.request["operation"] == "CLEAN_MEMBRANE_CORE_WATER"
    assert cleaned.bound("coordinates").sha256 in {o["sha256"] for o in c.outcome.outputs}
    o = observe(channel, t)
    assert o.frontier["coordinates_path"].startswith(".simforge/assembly/artifacts/clean-")
    assert {a.path: a for a in o.manifest.artifacts}["system.gro"].status == ArtifactStatus.SUPERSEDED


def test_boundary_sensitive_waters_do_not_make_the_facet_inconsistent(channel, monkeypatch):
    """Only the final removal set (after the boundary policy) decides the facet."""
    from core.assembly_execution import real_bindings as RB
    from core.membrane_ops import classify as K
    real = K.classify_membrane_water

    def only_sensitive(gro, top, req):
        c = real(gro, top, req)
        c.boundary_sensitive = [K.SensitiveWater(index=w.index, resnum=w.resnum, atom_range=w.atom_range,
                                                 categories_per_phase=["external_core", "outside_core"])
                                for w in c.remove]
        c.remove = []                                      # preserved by policy
        return c

    monkeypatch.setattr(K, "classify_membrane_water", only_sensitive)
    t = AssemblyTarget.model_validate({"ions": CHANNEL["ions"]})
    r = run(channel, t)
    assert ops(r)[0] == "VALIDATE_MEMBRANE_CORE_WATER"
    (att,) = [a for a in attestations(channel) if a.facet == "membrane_core_water"]
    assert att.status == FacetStatus.SATISFIED and att.summary["boundary_sensitive"] == 3
    assert "CLEAN_MEMBRANE_CORE_WATER" not in ops(r)
    assert RB is not None


def test_membrane_classification_is_stale_after_an_edit(channel):
    t = AssemblyTarget.model_validate({"ions": CHANNEL["ions"]})
    r = run(channel, t, max_operations=1)
    assert ops(r) == ["VALIDATE_MEMBRANE_CORE_WATER"]
    gro = channel / "system.gro"
    gro.write_text(gro.read_text().replace("channel fixture", "channel fixture (edited)", 1))
    o = observe(channel, t)
    assert o.state.facets["membrane_core_water"].status == FacetStatus.UNKNOWN
    assert any(not v.valid and "stale" in v.reason for v in o.attestations)


# ── residual charge semantics ──────────────────────────────────────────────

def _ions(**kw):
    from core.assembly.target import IonTarget
    return IonTarget(**{**{k: v for k, v in IONS.items()}, **kw})


@pytest.mark.parametrize("q,ok,reported", [(0.0001, True, True), (-0.0001, True, True), (0.0, True, False),
                                           (1.0001, False, True), (-0.9999, False, True), (0.4, False, True)])
def test_ion_conformance_splits_integral_balance_from_residue(q, ok, reported):
    from core.assembly_execution.real_bindings import ion_conformance
    t = _ions(concentration_M=0.0, concentration_basis=None)
    passed, checks = ion_conformance(q, {"NA": 0, "CL": 2}, {"NA": 1.0, "CL": -1.0}, 64.0, t)
    nc = checks["net_charge"]
    assert passed is ok and nc["passed"] is ok
    assert nc["net_charge_residual"] is reported
    assert nc["integral_balance_e"] == round(q)
    if q == 1.0001:
        assert "integral ion balance" in nc["detail"]                   # a missing counterion
    if q == 0.0001:
        assert nc["residual_e"] == 0.0001 and "not altered" in nc["detail"]


def test_without_neutralization_an_integral_charge_is_allowed_but_the_residue_still_bounded():
    from core.assembly_execution.real_bindings import ion_conformance
    t = _ions(neutralize=False, concentration_M=0.0, concentration_basis=None)
    assert ion_conformance(2.0001, {}, {}, 64.0, t)[0] is True
    assert ion_conformance(2.4, {}, {}, 64.0, t)[0] is False


def _charged(tiny: Path, new_charge: str) -> None:
    top = tiny / "topol.top"
    text = top.read_text().replace("     1   opls_287     14    LYS      N      1       -0.3",
                                   "     1   opls_287     14    LYS      N      1     " + new_charge)
    assert text != top.read_text()
    top.write_text(text)


def _protein_charges(top: Path) -> list[str]:
    lines, out, on = top.read_text().splitlines(), [], False
    for l in lines:
        if l.strip().startswith("[ atoms ]"):
            on = True
            continue
        if on and l.strip().startswith("["):
            break
        if on and l.strip() and not l.strip().startswith(";"):
            out.append(l.split()[6])
    return out


@requires_gmx
def test_residual_after_correct_neutralization_is_accepted_reported_and_never_altered(tiny):
    _charged(tiny, "-0.299")                                   # q = +2.001 e (rounded-charge residue 0.001)
    original = _protein_charges(tiny / "topol.top")
    t = target(preflight={"mdp": "em.mdp", "expected_warnings": ["net_charge_residual"]})
    r = run(tiny, t)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    res = {it.operation: it.outcome for it in r.iterations if it.outcome}
    ions = res["ADD_IONS"].result
    assert ions["n_anions"] - ions["n_cations"] == 2                       # integral balance restored
    assert abs(ions["net_charge_after_e"] - 0.001) < 1e-9                    # residue kept, not zeroed
    (att,) = [a for a in attestations(tiny) if a.facet == "ions"]
    nc = att.summary["checks"]["net_charge"]
    assert att.status == FacetStatus.SATISFIED and nc["integral_balance_e"] == 0
    assert nc["net_charge_residual"] and abs(att.summary["net_charge_residual_e"] - 0.001) < 1e-9
    pre = res["GROMPP_PREFLIGHT"].result
    assert pre["net_charge_integral_e"] == 0 and abs(pre["net_charge_residual_e"] - 0.001) < 1e-9
    assert [w["category"] for w in pre["grompp_warning_policy"]["observed"]] == ["net_charge_residual"]
    # provenance of the ionization keeps the residue; topology charges are never rewritten
    sidecar = next((tiny / ".simforge/assembly/artifacts").glob("add-ions-*.gro.provenance.json"))
    assert abs(json.loads(sidecar.read_text())["result"]["net_charge_after_e"] - 0.001) < 1e-9
    final_top = tiny / r.frontier["topology"]
    assert _protein_charges(final_top) == original and _protein_charges(tiny / "topol.top") == original


@requires_gmx
def test_missing_counterion_is_rejected_when_neutralization_is_required(tiny):
    _charged(tiny, "-1.2999")                                  # q = +1.0001 e
    salt_only = target(ions=dict(IONS, neutralize=False))
    r = run(tiny, salt_only, max_operations=3)                 # salt pairs only: +1.0001 e remains
    assert ops(r) == ["SOLVATE", "ADD_IONS", "VALIDATE_ION_STATE"]
    assert abs(r.iterations[1].outcome.result["net_charge_after_e"] - 1.0001) < 1e-9
    neutral = target()                                         # now neutralization is required
    o = observe(tiny, neutral)
    assert o.state.facets["ions"].status != FacetStatus.SATISFIED
    r2 = run(tiny, neutral)
    assert r2.stop_reason != StopReason.CONVERGED and "ions" in r2.final_facets
    assert r2.final_facets["ions"] in ("inconsistent", "unknown")
    assert not [a for a in attestations(tiny) if a.facet == "ions" and a.status == FacetStatus.SATISFIED
                and a.request["target_ions"]["neutralize"] is True]
