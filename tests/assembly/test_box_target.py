"""BoxTarget semantics in S1: declarative modes, generic validity vs explicit compliance."""
from __future__ import annotations

import pytest
from pydantic import ValidationError

from core.assembly.models import FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget, BoxTarget
from tests.assembly import _toy

S, I = FacetStatus.SATISFIED, FacetStatus.INCONSISTENT


def observe(root, box):
    return reason(root, AssembleOptions(mode="execute", target=AssemblyTarget(box=BoxTarget(**box))))


@pytest.mark.parametrize("kw", [
    {"mode": "preserve", "recenter": "none"},                   # contradictory: preserve never moves anything
    {"mode": "preserve", "vectors_nm": (5, 5, 5)},
    {"mode": "fixed"},
    {"mode": "fixed", "vectors_nm": (5, 5, 5), "padding_nm": 1.0},
    {"mode": "normal_axis_only"},
    {"mode": "normal_axis_only", "normal_length_nm": 15.0, "normal_padding_nm": 1.0},
    {"mode": "padding"},
    {"mode": "fixed", "vectors_nm": (5, 5, -1)},
])
def test_invalid_box_targets_are_rejected(kw):
    with pytest.raises(ValidationError):
        BoxTarget(**kw)


def test_defaults_are_preserve_without_placement():
    b = BoxTarget()
    assert b.mode == "preserve" and b.recenter is None and not b.allow_lateral_change


def test_preserve_never_plans_box_mutation(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=0)
    o = observe(tmp_path, {"mode": "preserve"})
    assert o.state.facets["box_valid"].status == S
    assert "NORMALIZE_BOX" not in [x.operation for x in o.plan.operations]


def test_fixed_target_compliance_is_distinct_from_generic_validity(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=0, membrane=False)
    f = observe(tmp_path, {"mode": "fixed", "vectors_nm": (6.0, 6.0, 12.0)}).state.facets["box_valid"]
    assert f.status == S
    o = observe(tmp_path, {"mode": "fixed", "vectors_nm": (8.0, 8.0, 14.0)})
    f = o.state.facets["box_valid"]
    assert f.status == I and f.detail.startswith("target non-compliant")
    assert "NORMALIZE_BOX" in [x.operation for x in o.plan.operations]


def test_normal_axis_only_uses_the_observed_membrane_normal(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=0)
    assert observe(tmp_path, {"mode": "normal_axis_only", "normal_length_nm": 12.0}).state.facets["box_valid"].status == S
    f = observe(tmp_path, {"mode": "normal_axis_only", "normal_length_nm": 15.0}).state.facets["box_valid"]
    assert f.status == I and "membrane normal z = 15.0" in f.detail
    # rotate the system: membrane normal along x
    gro = tmp_path / "system.gro"
    lines = gro.read_text().splitlines()
    n = int(lines[1])
    rot = [l[:20] + l[36:44] + l[28:36] + l[20:28] + l[44:] for l in lines[2:2 + n]]
    gro.write_text("\n".join(lines[:2] + rot + ["  12.00000   6.00000   6.00000"]) + "\n")
    f = observe(tmp_path, {"mode": "normal_axis_only", "normal_length_nm": 15.0}).state.facets["box_valid"]
    assert f.status == I and "membrane normal x = 15.0" in f.detail


def test_normal_axis_only_without_a_membrane_is_not_guessed(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=0, membrane=False)
    f = observe(tmp_path, {"mode": "normal_axis_only", "normal_length_nm": 15.0}).state.facets["box_valid"]
    assert f.status == I and "requires a membrane" in f.detail


def test_normal_padding_is_measured_on_the_solute_not_the_solvent(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=20)
    o = observe(tmp_path, {"mode": "normal_axis_only", "normal_padding_nm": 1.0})
    assert "solute extent" in o.state.facets["box_valid"].detail
