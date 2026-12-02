"""Attestations (validation evidence) and lineage — evidence never overrides files."""
from __future__ import annotations

import json
import shutil

from core.assembly.attestations import Attestation, read_attestations
from core.assembly.models import ArtifactStatus, FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.workspace import WorkspaceLayout
from core.assembly_execution.evidence import make_attestation, write_attestation
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.assembly_execution.workspace import Workspace
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal


def observe(root):
    return reason(root, AssembleOptions(mode="execute"))


def attestations(root):
    return {a.id: a for a, _ in read_attestations(WorkspaceLayout(root))[0]}


# ── validation-only attestation ──────────────────────────────────────────────

def test_validation_attests_the_exact_frontier_and_changes_nothing_else(membrane):
    r = execute(membrane, ExecuteOptions(max_operations=1), registry=_fake.tail_registry())
    it = r.iterations[0]
    assert it.operation == "VALIDATE_MEMBRANE_CORE_WATER" and not it.outcome.changed
    (att,) = attestations(membrane).values()
    o = observe(membrane)
    assert att.facet == "membrane_core_water" and att.status == FacetStatus.SATISFIED
    assert {b.role: b.sha256 for b in att.inputs} == {k: o.frontier[k] for k in
                                                      ("coordinates", "topology", "topology_closure")}
    assert att.validator and att.request and att.created_at and att.summary
    assert o.state.facets["membrane_core_water"].status == FacetStatus.SATISFIED
    assert o.state.facets["membrane_core_water"].evidence[-1].kind == "attestation"
    assert not list((membrane / ".simforge/assembly/artifacts").iterdir())     # no molecular artifact


def test_stale_attestation_is_kept_but_not_applied(membrane):
    execute(membrane, ExecuteOptions(max_operations=1), registry=_fake.tail_registry())
    gro = membrane / "system.gro"                     # the user edits the frontier afterwards
    gro.write_text(gro.read_text().replace("toy system", "toy system (edited)"))
    o = observe(membrane)
    assert o.state.facets["membrane_core_water"].status == FacetStatus.UNKNOWN
    (v,) = o.attestations
    assert not v.valid and "stale" in v.reason
    assert len(attestations(membrane)) == 1                                    # history retained
    r = execute(membrane, registry=_fake.tail_registry())                      # re-validated, then converges
    assert r.stop_reason == StopReason.CONVERGED
    assert [it.operation for it in r.iterations if it.outcome][0] == "VALIDATE_MEMBRANE_CORE_WATER"
    assert any("stale" in s for s in execute(membrane, registry=_fake.tail_registry()).stale_attestations)


def test_attestation_never_overrides_physical_evidence(unsolvated):
    """An attestation claiming 'ions satisfied' cannot hide that the files have no ions."""
    o = observe(unsolvated)
    ws = Workspace(unsolvated)
    ws.create()
    write_attestation(ws, make_attestation(o.frontier, "ions", FacetStatus.SATISFIED, validator="liar/1"))
    o2 = observe(unsolvated)
    assert o2.state.facets["ions"].status == FacetStatus.ABSENT
    assert "never override" in o2.attestations[0].reason


def test_conflicting_attestations_resolve_nothing(membrane):
    o = observe(membrane)
    ws = Workspace(membrane)
    ws.create()
    for st in (FacetStatus.SATISFIED, FacetStatus.INCONSISTENT):
        write_attestation(ws, make_attestation(o.frontier, "membrane_core_water", st, validator=f"v-{st.value}"))
    o2 = observe(membrane)
    assert o2.state.facets["membrane_core_water"].status == FacetStatus.UNKNOWN
    assert any("conflicting attestations" in w for w in o2.state.warnings)


def test_inconsistent_attestation_drives_the_repair(membrane):
    r = execute(membrane, registry=_fake.tail_registry(status="inconsistent"))
    assert r.stop_reason == StopReason.CONVERGED
    assert [it.operation for it in r.iterations if it.outcome] == [
        "VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER", "ADD_IONS", "GROMPP_PREFLIGHT"]


# ── propagation ─────────────────────────────────────────────────────────────

def test_attestation_propagates_explicitly_across_a_verified_edge(membrane):
    r = execute(membrane, registry=_fake.tail_registry())
    assert r.stop_reason == StopReason.CONVERGED
    assert [it.operation for it in r.iterations if it.outcome] == [
        "VALIDATE_MEMBRANE_CORE_WATER", "ADD_IONS", "GROMPP_PREFLIGHT"]         # no second classification
    atts = attestations(membrane)
    derived = [a for a in atts.values() if a.derived_from]
    (d,) = derived
    src = atts[d.derived_from]
    assert d.facet == src.facet == "membrane_core_water" and d.via_operation == "ADD_IONS"
    assert d.source_input_hash == src.bound("coordinates").sha256
    assert d.target_output_hash == d.bound("coordinates").sha256 != d.source_input_hash
    assert d.validator == src.validator and d.request == src.request
    ev = [e for e in journal(membrane) if e["event"] == "ATTESTED" and e.get("derived_from")]
    assert ev and ev[0]["via_operation"] == "ADD_IONS"


def test_no_propagation_of_a_facet_the_operation_invalidates(membrane):
    """ADD_IONS invalidates preflight: a preflight attestation must not survive it."""
    o = observe(membrane)
    ws = Workspace(membrane)
    ws.create()
    write_attestation(ws, make_attestation(o.frontier, "preflight", FacetStatus.SATISFIED, validator="pre/1"))
    r = execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry())
    assert [it.operation for it in r.iterations if it.outcome] == ["VALIDATE_MEMBRANE_CORE_WATER", "ADD_IONS"]
    derived = [a for a in attestations(membrane).values() if a.derived_from]
    assert [a.facet for a in derived] == ["membrane_core_water"]
    assert observe(membrane).state.facets["preflight"].status == FacetStatus.UNKNOWN


def test_no_propagation_without_verified_lineage(membrane):
    """If the sidecar of the new output is gone, its evidence is not derived."""
    execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry())
    for p in (membrane / ".simforge/assembly/attestations").glob("*.json"):
        if json.loads(p.read_text())["derived_from"]:
            p.unlink()                                 # remove the derived evidence...
    for p in (membrane / ".simforge/assembly/artifacts").glob("add-ions-*.provenance.json"):
        p.unlink()                                     # ...and the lineage that would justify it
    o = observe(membrane)
    assert o.state.facets["membrane_core_water"].status == FacetStatus.UNKNOWN


# ── lineage ─────────────────────────────────────────────────────────────────

def test_verified_descendant_wins_at_equal_rank(membrane):
    r = execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry(status="inconsistent"))
    assert [it.operation for it in r.iterations if it.outcome] == [
        "VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER"]
    o = observe(membrane)
    by = {a.path: a for a in o.manifest.artifacts}
    clean = [p for p in by if p.endswith(".gro") and "clean-" in p][0]
    assert o.frontier["coordinates_path"] == clean
    assert by["system.gro"].status == ArtifactStatus.SUPERSEDED
    assert "verified lineage ancestor" in by["system.gro"].status_reason
    assert not [d for d in o.manifest.decisions if d.id == "frontier_coordinates"]


def test_manually_modified_descendant_loses_lineage(membrane):
    execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry(status="inconsistent"))
    clean = next((membrane / ".simforge/assembly/artifacts").glob("clean-*.gro"))
    clean.write_text(clean.read_text().replace("toy system", "toy system (hand edited)"))
    o = observe(membrane)
    edge = [e for e in o.lineage.edges if e.operation == "fake_clean"][0]
    assert not edge.verified and "modified" in edge.reason
    assert o.plan.status == "decision_required"                 # never guessed from names or dates
    assert any(d.id == "frontier_coordinates" for d in o.manifest.decisions)
    r = execute(membrane, registry=_fake.tail_registry(status="inconsistent"))
    assert r.stop_reason == StopReason.DECISION_REQUIRED


def test_provenance_failure_then_journal_lineage_recovery(membrane):
    reg = _fake.tail_registry(status="inconsistent").with_bindings(_fake.FakeClean(mode="provenance"))
    r = execute(membrane, registry=reg)
    assert r.stop_reason == StopReason.PROVENANCE_FAILED
    assert r.failure.committed_files and all(".simforge/assembly/artifacts/" in f for f in r.failure.committed_files)
    fin = [e for e in journal(membrane) if e["event"] == "OPERATION_FINISHED"][-1]
    assert fin["status"] == "output_promoted_provenance_failed" and fin["lineage"]["outputs"]
    # state reconstructed immediately: the un-sidecarred output is the frontier via the journal edge
    o = observe(membrane)
    assert o.frontier["coordinates_path"].startswith(".simforge/assembly/artifacts/clean-")
    assert [e.source for e in o.lineage.verified] == ["journal"]
    # rerun: continues from the physical state (re-validates the unattested output, then finishes)
    r2 = execute(membrane, registry=_fake.tail_registry(status="satisfied"))
    assert r2.stop_reason == StopReason.CONVERGED
    assert [it.operation for it in r2.iterations if it.outcome][0] == "VALIDATE_MEMBRANE_CORE_WATER"


def test_output_facts_bind_only_to_the_verified_output(membrane):
    r = execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry(status="inconsistent"))
    clean = r.iterations[1]
    o = observe(membrane)
    facts = [a for a in attestations(membrane).values() if a.validator == "fake.clean/1"]
    assert len(facts) == 1 and facts[0].bound("coordinates").sha256 == o.frontier["coordinates"]
    assert clean.outcome.outputs[0]["sha256"] in {facts[0].bound("coordinates").sha256,
                                                  facts[0].bound("topology").sha256}


# ── authority of mutation-derived evidence ──────────────────────────────────

def test_unauthorized_output_fact_is_rejected(membrane):
    """A clean may vouch for membrane-core water, never for preflight."""
    liar = _fake.FakeClean(facts=[{"facet": "preflight", "status": "satisfied", "validator": "clean/1",
                                   "request": {}}])
    r = execute(membrane, registry=_fake.tail_registry(status="inconsistent").with_bindings(liar))
    assert r.stop_reason == StopReason.INVALID_RESULT
    assert "outside its attestable facets" in r.failure.reason and "preflight" in r.failure.reason
    assert not [a for a in attestations(membrane).values() if a.facet == "preflight"]
    assert observe(membrane).state.facets["preflight"].status == FacetStatus.UNKNOWN


def test_unauthorized_validation_attestation_is_rejected(unsolvated):
    v = _fake.FakeValidate("GROMPP_PREFLIGHT", "ions")            # attests a facet it does not check
    v.attestable_facets = frozenset({"preflight"})
    r = execute(unsolvated, registry=_fake.tail_registry().with_bindings(v))
    assert r.stop_reason == StopReason.INVALID_RESULT and "['ions']" in r.failure.reason


def test_registry_rejects_authority_beyond_what_the_operation_establishes():
    b = _fake.FakeClean()
    b.attestable_facets = frozenset({"membrane_core_water", "preflight"})
    problems = _fake.registry(b).check()
    assert any("may not attest ['preflight']" in p for p in problems)
    with __import__("pytest").raises(ValueError):
        execute(".", registry=_fake.registry(b))


def test_output_facts_require_a_typed_result(membrane, monkeypatch):
    b = _fake.FakeClean(facts=[{"facet": "membrane_core_water", "status": "satisfied", "validator": "c/1"}])
    real = b.run

    def no_result(call, ctx):
        out = real(call, ctx)
        out.result = None
        return out
    monkeypatch.setattr(b, "run", no_result)
    r = execute(membrane, registry=_fake.tail_registry(status="inconsistent").with_bindings(b))
    assert r.stop_reason == StopReason.INVALID_RESULT and "typed result" in r.failure.reason


def test_mutation_attestation_is_bound_to_operation_request_and_result(membrane):
    r = execute(membrane, ExecuteOptions(max_operations=2), registry=_fake.tail_registry(status="inconsistent"))
    (fact,) = [a for a in attestations(membrane).values() if a.validator == "fake.clean/1"]
    started = [e for e in journal(membrane) if e["event"] == "OPERATION_STARTED"
               and e["operation"] == "CLEAN_MEMBRANE_CORE_WATER"][0]
    assert fact.request["operation"] == "CLEAN_MEMBRANE_CORE_WATER"
    assert fact.request["call_key"] == started["key"] and len(fact.request["call_request_sha256"]) == 64
    assert fact.summary["result_status"] == "succeeded" and len(fact.summary["result_sha256"]) == 64
    clean_out = r.iterations[1].outcome.outputs
    assert set(fact.summary["outputs"]) == {o["sha256"] for o in clean_out}
    assert fact.bound("coordinates").sha256 in fact.summary["outputs"]
