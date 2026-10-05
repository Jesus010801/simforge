"""``set_box`` placement with real GROMACS: no implicit centring, exact translations."""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.gromacs.box import set_box
from core.gromacs.models import BoxRequest, OpStatus
from tests.assembly import _toy
from tests.gromacs._helpers import FIXTURE, requires_gmx, tree_hash

pytestmark = requires_gmx


@pytest.fixture
def tiny(tmp_path) -> Path:
    shutil.copy(FIXTURE / "tiny.gro", tmp_path / "in.gro")
    return tmp_path


def _box(view):
    return np.array(view.box_lengths())


def test_center_false_regression_no_implicit_centring(tiny):
    """Before S5d, ``-box`` without ``-noc`` made GROMACS centre the system and this failed."""
    before = read_gro(tiny / "in.gro")
    r = set_box(tiny / "in.gro", tiny / "out.gro", BoxRequest(mode="vectors", vectors_nm=(8.0, 8.0, 20.0)))
    assert r.status == OpStatus.SUCCEEDED, [c for c in r.checks if not c.passed]
    assert "-noc" in r.invocations[0].argv and "-c" not in r.invocations[0].argv
    after = read_gro(tiny / "out.gro")
    assert np.abs(after.coords - before.coords).max() <= 1e-6                 # untouched
    assert r.check("no_translation_requested").passed and r.translation_nm == [0.0, 0.0, 0.0]


def test_translation_is_not_ignored_and_matches_the_policy(tiny):
    before = read_gro(tiny / "in.gro")
    L_new = np.array([8.0, 8.0, 20.0])
    r = set_box(tiny / "in.gro", tiny / "g.gro", BoxRequest(mode="vectors", vectors_nm=tuple(L_new),
                                                           recenter="geometric"))
    expected = L_new / 2 - before.coords.mean(axis=0)
    assert r.status == OpStatus.SUCCEEDED and np.allclose(r.requested_translation_nm, expected, atol=1e-6)
    after = read_gro(tiny / "g.gro")
    assert np.allclose(after.coords.mean(axis=0), L_new / 2, atol=2e-3)       # centroid at the box centre
    assert r.check("translation_matches_request").passed and r.check("relative_geometry_unchanged").passed


def test_preserve_box_center_translates_only_changed_axes(tiny):
    before = read_gro(tiny / "in.gro")
    L_old = _box(before)
    L_new = np.array([L_old[0], L_old[1], L_old[2] + 3.0])
    r = set_box(tiny / "in.gro", tiny / "p.gro", BoxRequest(mode="vectors", vectors_nm=tuple(L_new),
                                                           recenter="preserve_box_center"))
    assert r.status == OpStatus.SUCCEEDED
    assert r.requested_translation_nm == [0.0, 0.0, round((L_new[2] - L_old[2]) / 2, 6)]
    d = read_gro(tiny / "p.gro").coords - before.coords
    assert np.allclose(d[:, :2], 0.0, atol=1e-6) and np.allclose(d[:, 2], 1.5, atol=1.1e-3)   # uniform


@pytest.mark.parametrize("policy", ["none", "geometric", "preserve_box_center"])
def test_velocities_are_preserved(tiny, policy):
    lines = (tiny / "in.gro").read_text().splitlines()
    n = int(lines[1])
    (tiny / "vel.gro").write_text("\n".join(lines[:2] + [l[:44] + "  0.1000 -0.2000  0.0300" for l in lines[2:2 + n]]
                                            + [lines[2 + n]]) + "\n")
    r = set_box(tiny / "vel.gro", tiny / "v.gro", BoxRequest(mode="vectors", vectors_nm=(7.0, 7.0, 21.0),
                                                            recenter=policy))
    assert r.status == OpStatus.SUCCEEDED and r.check("velocities_preserved").passed
    vin = [l[44:] for l in (tiny / "vel.gro").read_text().splitlines()[2:2 + n]]
    vout = [l[44:] for l in (tiny / "v.gro").read_text().splitlines()[2:2 + n]]
    assert vout == vin and vin[0].split() == ["0.1000", "-0.2000", "0.0300"]


def test_already_compliant_box_is_not_required_and_writes_nothing(tiny):
    L = tuple(_box(read_gro(tiny / "in.gro")))
    before = tree_hash(tiny)
    for policy in ("none", "preserve_box_center"):
        r = set_box(tiny / "in.gro", tiny / "x.gro", BoxRequest(mode="vectors", vectors_nm=L, recenter=policy))
        assert r.status == OpStatus.NOT_REQUIRED and not (tiny / "x.gro").exists()
    assert tree_hash(tiny) == before


def test_membrane_lateral_change_needs_permission(tmp_path):
    _toy.build(tmp_path, ligand="integrated", master=True, water=0)
    r = set_box(tmp_path / "system.gro", tmp_path / "b.gro", BoxRequest(mode="vectors", vectors_nm=(7.0, 6.0, 15.0),
                                                                       recenter="preserve_box_center"))
    assert r.status == OpStatus.PRECONDITION_FAILED and "lateral axis" in r.preconditions[0].message
    r = set_box(tmp_path / "system.gro", tmp_path / "b.gro", BoxRequest(mode="vectors", vectors_nm=(6.0, 6.0, 15.0),
                                                                       recenter="preserve_box_center"))
    assert r.status == OpStatus.SUCCEEDED and r.check("box_changed_only_on_permitted_axes").passed
    assert r.membrane_normal_axis == "z" and r.requested_translation_nm == [0.0, 0.0, 1.5]
