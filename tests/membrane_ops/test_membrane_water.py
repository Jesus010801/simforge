"""S4: membrane-water classification (read-only) and transactional cleanup."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from core.membrane_ops import clean as clean_mod
from core.membrane_ops.classify import classify_membrane_water
from core.membrane_ops.clean import clean_membrane_water
from core.membrane_ops.models import (
    MembraneWaterClassification, MembraneWaterRequest, PHASE_OFFSETS,
)
from core.transaction.models import OpStatus
from tests.gromacs._helpers import staging_dirs, tree_hash
from tests.membrane_water_fixtures import CHANNEL_WATERS, write_channel_system
from utils.gro_text import delete_atom_lines, read_gro_text, write_gro_text

EXPECTED_ACTION = {c: ("REMOVE" if c in ("external_core", "protein_excluded_core", "hard_clash") else "PRESERVE")
                   for _, c in CHANNEL_WATERS}


def actions(c: MembraneWaterClassification) -> dict[int, str]:
    rm = set(c.remove_indices)
    return {i: ("REMOVE" if i in rm else "PRESERVE") for i in range(c.n_input_water)}


@pytest.fixture
def system(tmp_path):
    write_channel_system(tmp_path)
    return tmp_path


# ── classification semantics ────────────────────────────────────────────────

def test_every_geometric_category_and_action(system):
    c = classify_membrane_water(system / "system.gro", system / "topol.top")
    assert c.ok and c.algorithm == "core_exterior" and c.algorithm_version == "2.0"
    assert len(c.phase_runs) == 4 and [r.offset for r in c.phase_runs] == list(PHASE_OFFSETS[:4])
    for i, (_, category) in enumerate(CHANNEL_WATERS):
        assert actions(c)[i] == ("REMOVE" if category in ("external_core", "protein_excluded_core", "hard_clash")
                                 else "PRESERVE"), (i, category)
    assert c.category_counts == {"outside_core": 2, "external_core": 1, "protein_internal_core": 2,
                                 "protein_excluded_core": 1, "hard_clash": 1, "phase_dependent": 0}
    assert c.stability_counts == {"stable_remove": 3, "stable_preserve": 4, "boundary_sensitive": 0}
    assert [w.index for w in c.internal_waters] == [0, 1]


def test_exact_accounting_and_no_duplicates(system):
    c = classify_membrane_water(system / "system.gro")
    assert sum(c.category_counts.values()) == sum(c.stability_counts.values()) == c.n_input_water == 7
    assert c.action_counts["remove"] + c.action_counts["preserve"] == c.n_input_water
    assert len(set(c.remove_indices)) == len(c.remove_indices) == c.action_counts["remove"]
    assert set(c.stable_remove).isdisjoint(c.stable_preserve)
    hard = c.remove[[w.index for w in c.remove].index(4)]
    assert hard.atom_range[1] - hard.atom_range[0] == 2                         # whole 3-atom water


def test_request_and_classification_serialize(system):
    c = classify_membrane_water(system / "system.gro")
    again = MembraneWaterClassification.model_validate(json.loads(c.model_dump_json()))
    assert again.remove == c.remove and again.request == c.request
    req = MembraneWaterRequest(grid_spacing_nm=0.12, boundary_policy="remove")
    assert MembraneWaterRequest.model_validate(req.model_dump(mode="json")) == req
    for key in ("probe_radius_nm", "hard_clash_scale", "core_inset_nm", "leaflet_k", "max_unsupported_fraction",
                "lattice_anchor", "core_boundary", "phase_consensus", "boundary_policy", "algorithm_version"):
        assert key in c.request


def test_classification_is_deterministic_and_read_only(system):
    before = tree_hash(system)
    a = classify_membrane_water(system / "system.gro", system / "topol.top")
    b = classify_membrane_water(system / "system.gro", system / "topol.top")
    assert a.model_dump(exclude={"runtime_s", "peak_rss_mb"}) == b.model_dump(exclude={"runtime_s", "peak_rss_mb"})
    assert tree_hash(system) == before


# ── physical invariants ─────────────────────────────────────────────────────

@pytest.mark.parametrize("shift", [(0.37, 1.13, 2.29), (5.01, -3.33, 0.71), (0.05, 0.05, 0.05)])
def test_translation_invariance(tmp_path, shift):
    base = classify_membrane_water(write_and(tmp_path / "a"))
    moved = classify_membrane_water(write_and(tmp_path / "b", shift=shift))
    assert actions(moved) == actions(base)
    assert moved.category_counts == base.category_counts


def test_pbc_reimaging_invariance(tmp_path):
    base = classify_membrane_water(write_and(tmp_path / "a"))
    reimaged = classify_membrane_water(write_and(tmp_path / "b", reimage_protein=True))
    assert reimaged.geometry.intrinsic_origin_fraction == base.geometry.intrinsic_origin_fraction
    assert actions(reimaged) == actions(base)


def test_water_order_invariance(tmp_path):
    order = [6, 3, 0, 5, 2, 4, 1]
    base = classify_membrane_water(write_and(tmp_path / "a"))
    perm = classify_membrane_water(write_and(tmp_path / "b", water_order=order))
    assert {order[i]: a for i, a in actions(perm).items()} == actions(base)


def write_and(root: Path, **kw) -> Path:
    write_channel_system(root, **kw)
    return root / "system.gro"


# ── preconditions / capability ──────────────────────────────────────────────

def test_undefined_intrinsic_frame(tmp_path):
    write_channel_system(tmp_path)
    req = MembraneWaterRequest(min_frame_resultant=0.99)
    c = classify_membrane_water(tmp_path / "system.gro", request=req)
    assert c.status == "precondition_failed" and any("intrinsic frame undefined" in v for v in c.violations)


def test_unsupported_leaflets_beyond_limit(system):
    c = classify_membrane_water(system / "system.gro", request=MembraneWaterRequest(leaflet_support_distance_nm=0.01))
    assert c.status == "precondition_failed" and any("supported" in v for v in c.violations)


def test_triclinic_cell_is_rejected(tmp_path):
    write_channel_system(tmp_path, triclinic=True)
    c = classify_membrane_water(tmp_path / "system.gro")
    assert c.status == "precondition_failed" and any("cell" in v.lower() for v in c.violations)


def test_scipy_unavailable_is_an_explicit_capability_failure(system, monkeypatch):
    import validators.membrane_water_v2.periodic as periodic
    monkeypatch.setattr(periodic, "ndimage", None)
    c = classify_membrane_water(system / "system.gro")
    assert c.status == "capability_unavailable" and "spatial" in c.violations[0]
    r = clean_membrane_water(system / "system.gro", system / "topol.top", system / "o.gro", system / "o.top")
    assert r.status == OpStatus.TOOL_UNAVAILABLE and not r.ok and not (system / "o.gro").exists()


# ── cleanup transaction ─────────────────────────────────────────────────────

def test_cleanup_accounting_topology_and_byte_identity(system):
    r = clean_membrane_water(system / "system.gro", system / "topol.top", system / "clean.gro", system / "clean.top")
    assert r.status == OpStatus.SUCCEEDED and r.ok and r.changed
    assert (r.n_input_water, r.n_removed, r.n_preserved, r.n_output_water) == (7, 3, 4, 4)
    assert (r.topology_water_before, r.topology_water_after) == (7, 4)
    assert r.water_moleculetype == "SOL" and all(c.passed for c in r.checks)
    src = read_gro_text((system / "system.gro").read_text())
    out = read_gro_text((system / "clean.gro").read_text())
    removed_atoms = {i for w in r.removed for i in range(w.atom_range[0] - 1, w.atom_range[1])}
    assert out.atom_lines == [l for i, l in enumerate(src.atom_lines) if i not in removed_atoms]
    assert out.box_line == src.box_line
    top = (system / "clean.top").read_text()
    assert "Protein  1" in top and "DPP  1" in top                              # untouched, never per-residue
    assert not staging_dirs(system)


def test_velocities_of_retained_atoms_are_preserved(tmp_path):
    write_channel_system(tmp_path, velocities=True)
    r = clean_membrane_water(tmp_path / "system.gro", tmp_path / "topol.top", tmp_path / "c.gro", tmp_path / "c.top")
    assert r.ok and r.velocities_present and r.check("velocities_retained").passed
    assert all(len(l.rstrip()) >= 68 for l in read_gro_text((tmp_path / "c.gro").read_text()).atom_lines)


def test_already_clean_system_is_not_required(system):
    clean_membrane_water(system / "system.gro", system / "topol.top", system / "clean.gro", system / "clean.top")
    snap = tree_hash(system)
    r = clean_membrane_water(system / "clean.gro", system / "clean.top", system / "x.gro", system / "x.top")
    assert r.status == OpStatus.NOT_REQUIRED and r.ok and not r.changed
    assert r.n_removed == 0 and tree_hash(system) == snap


def test_stale_classification_is_rejected(system):
    c = classify_membrane_water(system / "system.gro", system / "topol.top")
    gro = system / "system.gro"
    gro.write_text(gro.read_text().replace("channel fixture", "channel fixture (edited)", 1))
    r = clean_membrane_water(gro, system / "topol.top", system / "o.gro", system / "o.top", classification=c)
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert any("stale classification" in v.message for v in r.preconditions)


def test_supplied_fresh_classification_is_used(system):
    c = classify_membrane_water(system / "system.gro", system / "topol.top")
    r = clean_membrane_water(system / "system.gro", system / "topol.top", system / "o.gro", system / "o.top",
                             classification=c)
    assert r.ok and r.n_removed == 3


def test_rollback_on_failed_validation(system, monkeypatch):
    real = clean_mod.delete_atom_lines

    def drop_extra(g, indices):
        return real(g, list(indices) + [0])                                      # also deletes a protein atom

    monkeypatch.setattr(clean_mod, "delete_atom_lines", drop_extra)
    r = clean_membrane_water(system / "system.gro", system / "topol.top", system / "clean.gro", system / "clean.top")
    assert r.status == OpStatus.FAILED and not r.ok
    assert not r.check("retained_lines_byte_identical").passed
    assert not (system / "clean.gro").exists() and not (system / "clean.top").exists()
    assert r.staging_dir and Path(r.staging_dir).is_dir()


def test_reuse_requires_matching_provenance(system):
    args = (system / "system.gro", system / "topol.top", system / "clean.gro", system / "clean.top")
    first = clean_membrane_water(*args)
    again = clean_membrane_water(*args, reuse=True)
    assert again.status == OpStatus.REUSED and again.ok and not again.changed
    other = clean_membrane_water(*args, MembraneWaterRequest(grid_spacing_nm=0.12), reuse=True)
    assert other.status == OpStatus.PRECONDITION_FAILED                         # request differs, outputs exist
    assert first.outputs[0].sha256 == again.outputs[0].sha256


def test_boundary_policy_is_explicit(system):
    c = classify_membrane_water(system / "system.gro", request=MembraneWaterRequest(boundary_policy="remove"))
    assert c.request["boundary_policy"] == "remove"
    assert MembraneWaterRequest().boundary_policy == "preserve"


def test_gro_serial_wrap_survives_deletion():
    lines = [f"{1:5d}{'SOL':<5s}{n:>5s}{(99997 + k) % 100000:5d}{1.0:8.3f}{1.0:8.3f}{1.0:8.3f}"
             for k, n in enumerate(["OW", "HW1", "HW2", "OW", "HW1", "HW2"])]
    g = read_gro_text("\n".join(["t", "6", *lines, "   3.0 3.0 3.0"]) + "\n")
    out = delete_atom_lines(g, [0, 1, 2])
    assert out.atom_lines == lines[3:] and [int(l[15:20]) for l in out.atom_lines] == [0, 1, 2]
    assert write_gro_text(out).splitlines()[1].strip() == "3"


def test_legacy_mode_is_explicit_and_flagged(system):
    c = classify_membrane_water(system / "system.gro", request=MembraneWaterRequest.legacy())
    assert c.ok and len(c.phase_runs) == 1 and c.request["lattice_anchor"] == "legacy_box_origin"
    assert any("not translation invariant" in w for w in c.warnings)


def test_partially_unsupported_leaflets_beyond_limit(system):
    c = classify_membrane_water(system / "system.gro", request=MembraneWaterRequest(leaflet_support_distance_nm=0.7))
    assert c.status == "precondition_failed"
    assert any("unsupported" in v and "limit" in v for v in c.violations)


def test_multi_chain_protein_topology(tmp_path):
    write_channel_system(tmp_path, chains=2)
    r = clean_membrane_water(tmp_path / "system.gro", tmp_path / "topol.top", tmp_path / "c.gro", tmp_path / "c.top")
    assert r.ok and r.n_removed == 3 and r.check("other_molecules_unchanged").passed
    top = (tmp_path / "c.top").read_text()
    assert "Protein_chain_A  1" in top and "Protein_chain_B  1" in top and "DPP  1" in top


def test_atlas_is_an_explicit_diagnostic_with_its_own_policy(system):
    c = classify_membrane_water(system / "system.gro", request=MembraneWaterRequest(algorithm="atlas"))
    assert c.algorithm == "atlas" and c.request["algorithm"] == "atlas"
    assert any("conservative" in w for w in c.warnings)
    assert sum(c.stability_counts.values()) == c.n_input_water == 7
