"""``core.gromacs.preflight.grompp_preflight``: read-only, semantic warning policy."""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from core.gromacs.box import set_box
from core.gromacs.models import BoxRequest, OpStatus
from core.gromacs.preflight import NET_CHARGE_RESIDUAL, PreflightRequest, grompp_preflight
from tests.gromacs._helpers import FIXTURE, requires_gmx, tree_hash

EM = ("integrator = steep\nnsteps = 0\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\n"
      "rvdw = 1.0\npbc = xyz\n")


@pytest.fixture
def boxed(tmp_path) -> Path:
    root = tmp_path / "p"
    root.mkdir()
    set_box(FIXTURE / "tiny.gro", root / "system.gro", BoxRequest(mode="vectors", vectors_nm=(4, 4, 4), center=True),
            provenance_path=tmp_path / "prov.json")
    for f in ("topol.top", "posre.itp"):
        shutil.copy(FIXTURE / f, root / f)
    (root / "em.mdp").write_text(EM)
    return root


def _pf(root, expected=(), top="topol.top"):
    return grompp_preflight(root / "system.gro", root / top, PreflightRequest(mdp=str(root / "em.mdp"),
                                                                            expected_warnings=list(expected)))


@requires_gmx
def test_preflight_is_read_only_and_reports_typed_results(boxed):
    before = tree_hash(boxed)
    r = _pf(boxed, ["net_charge_before_ionization"])                   # +2 e under PME: expected
    assert r.status == OpStatus.SUCCEEDED and r.staging_dir is None
    assert tree_hash(boxed) == before
    assert r.net_charge_e == 2.0 and r.coulombtype == "PME" and r.gromacs_version
    assert r.invocations[0].argv[1] == "grompp" and "-maxwarn" in r.invocations[0].argv
    assert {f.role for f in r.inputs} == {"coordinates", "topology", "mdp"}
    assert r.check("inputs_unchanged").passed and r.check("grompp_warning_policy").passed
    assert [w.category for w in r.grompp_warning_policy.observed] == ["net_charge_before_ionization"]


@requires_gmx
def test_unexpected_warning_is_blocking(boxed):
    r = _pf(boxed)
    assert r.status == OpStatus.FAILED and not r.check("grompp_warning_policy").passed
    assert any("unexpected warning" in d for d in r.diagnostics)
    assert r.staging_dir and not Path(r.staging_dir).is_relative_to(boxed)
    shutil.rmtree(r.staging_dir)


@requires_gmx
def test_residual_charge_is_its_own_category(boxed):
    """A 0.001 e residue of rounded partial charges is not 'before ionization'."""
    top = boxed / "topol.top"
    text = top.read_text().replace("     1   opls_287     14    LYS      N      1       -0.3",
                                   "     1   opls_287     14    LYS      N      1     -2.299")
    assert text != top.read_text()
    (boxed / "residual.top").write_text(text)
    r = _pf(boxed, top="residual.top")
    assert r.status == OpStatus.FAILED and abs(r.net_charge_e - 0.001) < 1e-9
    assert [w.category for w in r.grompp_warning_policy.observed] == [NET_CHARGE_RESIDUAL]
    shutil.rmtree(r.staging_dir)
    wrong = _pf(boxed, ["net_charge_before_ionization"], top="residual.top")
    assert wrong.status == OpStatus.FAILED                                 # semantically not that warning
    shutil.rmtree(wrong.staging_dir)
    ok = _pf(boxed, [NET_CHARGE_RESIDUAL], top="residual.top")
    assert ok.status == OpStatus.SUCCEEDED


def test_preconditions(boxed):
    r = grompp_preflight(boxed / "system.gro", boxed / "topol.top", PreflightRequest(mdp=str(boxed / "nope.mdp")))
    assert r.status == OpStatus.PRECONDITION_FAILED and "mdp" in r.preconditions[0].field
    r = _pf(boxed, ["anything_goes"])
    assert r.status == OpStatus.PRECONDITION_FAILED and "unknown warning categories" in r.preconditions[0].message
    lines = (boxed / "topol.top").read_text().replace("Protein             1", "Protein             2")
    (boxed / "bad.top").write_text(lines)
    r = _pf(boxed, top="bad.top")
    assert r.status == OpStatus.PRECONDITION_FAILED and not r.check("topology_coordinates_consistent").passed


def test_residual_is_not_a_tolerance_for_a_missing_counterion():
    from core.gromacs.preflight import is_precision_residual, split_net_charge
    assert split_net_charge(0.0001)[0] == 0 and is_precision_residual(0.0001)
    assert is_precision_residual(-0.0001)
    assert not is_precision_residual(1.0001)           # integral imbalance: a missing counterion
    assert not is_precision_residual(-0.9999)
    assert not is_precision_residual(0.4)              # too large to be rounding


@requires_gmx
def test_missing_counterion_is_never_a_residual_warning(boxed):
    top = boxed / "topol.top"
    text = top.read_text().replace("     1   opls_287     14    LYS      N      1       -0.3",
                                   "     1   opls_287     14    LYS      N      1     -1.299")
    (boxed / "plus1.top").write_text(text)                              # q = +1.001 e
    r = _pf(boxed, [NET_CHARGE_RESIDUAL], top="plus1.top")
    assert r.status == OpStatus.FAILED
    assert r.net_charge_integral_e == 1 and abs(r.net_charge_residual_e - 0.001) < 1e-9
    assert [w.category for w in r.grompp_warning_policy.observed] == ["net_charge_before_ionization"]
    shutil.rmtree(r.staging_dir)
