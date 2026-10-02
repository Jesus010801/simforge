"""grompp warning policy and the outputs+provenance commit transaction (no GROMACS needed)."""
from __future__ import annotations

from pathlib import Path

import pytest

from core.gromacs import box as box_mod
from core.gromacs import ions as ions_mod
from core.gromacs import staging as staging_mod
from core.gromacs.box import set_box
from core.gromacs.checks import (
    NET_CHARGE_BEFORE_IONIZATION, classify_grompp_warning, evaluate_warning_policy,
    expected_ionization_warnings, parse_grompp_warnings,
)
from core.gromacs.ions import add_ions
from core.gromacs.models import BoxRequest, GmxInvocation, GromppWarningPolicy, IonRequest, OpStatus
from core.gromacs.runner import GmxResult
from tests.assembly import _toy
from tests.gromacs._helpers import staging_dirs

# verbatim GROMACS 2025.2 text (from the channel workflow's grompp log)
NET_CHARGE = """WARNING 1 [file topol.top, line 40]:
  You are using Ewald electrostatics in a system with net charge. This can
  lead to severe artifacts, such as ions moving into regions with low
  dielectric, due to the uniform background charge. We suggest to
  neutralize your system with counter ions, possibly in combination with a
  physiological salt concentration.
"""
UNRELATED = """WARNING 2 [file topol.top, line 33]:
  The bond in molecule-type Protein between atoms 5 OG and 6 HG has an
  estimated oscillational period of 9.0e-03 ps, which is less than 10 times
  the time step of 2.0e-03 ps.
"""
NOTE = """NOTE 1 [file ions.mdp]:
  For a correct single-point energy evaluation with nsteps = 0, use
  continuation = yes to avoid constraining the input coordinates.
"""


def policy(expected):
    return GromppWarningPolicy(coulombtype="PME", maxwarn_used=len(expected), expected=expected)


# ── parsing / classification ────────────────────────────────────────────────

def test_parser_reads_warnings_only_and_keeps_full_text():
    w = parse_grompp_warnings(NOTE + "\n" + NET_CHARGE + "\nsome other line\n" + UNRELATED)
    assert [loc for loc, _ in w] == ["topol.top, line 40", "topol.top, line 33"]
    assert w[0][1].startswith("You are using Ewald electrostatics") and w[0][1].endswith("salt concentration.")


def test_classification_is_normalized():
    assert classify_grompp_warning(parse_grompp_warnings(NET_CHARGE)[0][1]) == NET_CHARGE_BEFORE_IONIZATION
    assert classify_grompp_warning(parse_grompp_warnings(UNRELATED)[0][1]) == "unclassified"


@pytest.mark.parametrize("coulomb,q,expected", [
    ("PME", 2.0, [NET_CHARGE_BEFORE_IONIZATION]),
    ("pme", -25.0001, [NET_CHARGE_BEFORE_IONIZATION]),
    ("PME", 0.0001, []),                         # rounding residual only: GROMACS does not warn
    ("Reaction-Field", 2.0, []),
    ("Cut-off", 2.0, []),
])
def test_expected_warnings_follow_electrostatics_and_charge(coulomb, q, expected):
    assert expected_ionization_warnings(coulomb, q) == expected


def test_policy_accepts_exactly_the_expected_warning():
    p = evaluate_warning_policy(policy([NET_CHARGE_BEFORE_IONIZATION]), NOTE + NET_CHARGE)
    assert p.passed and p.unexpected == [] and [w.accepted for w in p.observed] == [True]


def test_policy_rejects_expected_plus_unrelated():
    p = evaluate_warning_policy(policy([NET_CHARGE_BEFORE_IONIZATION]), NET_CHARGE + UNRELATED)
    assert not p.passed
    assert [w.category for w in p.unexpected] == ["unclassified"]
    assert "oscillational period" in p.unexpected[0].text


def test_policy_rejects_missing_expected_warning():
    assert not evaluate_warning_policy(policy([NET_CHARGE_BEFORE_IONIZATION]), NOTE).passed


def test_policy_rejects_unexpected_net_charge_warning():
    p = evaluate_warning_policy(policy([]), NET_CHARGE)
    assert not p.passed and p.unexpected[0].category == NET_CHARGE_BEFORE_IONIZATION


# ── add_ions with an unrelated warning: fails, nothing promoted ─────────────

@pytest.mark.parametrize("grompp_rc", [1, 0])        # GROMACS aborts (too many warnings) — or not: still fail
def test_add_ions_fails_on_unexpected_warning(tmp_path, monkeypatch, grompp_rc):
    _toy.build(tmp_path, ligand="integrated", master=True, water=20, membrane=False)
    calls = []

    def fake(args, st, *, gmx, stdin=None, timeout=3600.0):
        calls.append(args[0])
        out = NOTE + NET_CHARGE + UNRELATED
        r = GmxResult(argv=[gmx, *args], returncode=grompp_rc, stdout="", stderr=out, gmx_version="test")
        return r, GmxInvocation(argv=[gmx, *args], returncode=grompp_rc, gmx_version="test")

    monkeypatch.setattr(ions_mod, "run_staged", fake)
    monkeypatch.setattr(ions_mod, "gmx_available", lambda gmx: True)
    r = add_ions(tmp_path / "system.gro", tmp_path / "topol.top", tmp_path / "ions.gro", tmp_path / "ions.top",
                 IonRequest(cation="NA", anion="CL", neutralize=True, seed=3))
    pol = r.grompp_warning_policy
    assert r.status == OpStatus.FAILED
    assert pol.maxwarn_used == 1 and pol.expected == [NET_CHARGE_BEFORE_IONIZATION]
    assert [(w.category, w.accepted) for w in pol.observed] == [(NET_CHARGE_BEFORE_IONIZATION, True),
                                                                 ("unclassified", False)]
    assert pol.passed is False and "oscillational period" in pol.unexpected[0].text
    assert calls == ["grompp"]                                     # genion never ran
    assert not (tmp_path / "ions.gro").exists() and not (tmp_path / "ions.top").exists()
    assert r.staging_dir and Path(r.staging_dir).is_dir()


# ── commit transaction: outputs + provenance as one unit ────────────────────

@pytest.fixture
def boxable(tmp_path, monkeypatch):
    _toy.build(tmp_path, ligand="integrated", master=True, membrane=False)

    def fake_editconf(args, st, *, gmx, stdin=None, timeout=3600.0):
        lines = (st.path / "input.gro").read_text().splitlines()
        (st.path / "output.gro").write_text("\n".join(lines[:-1] + ["   8.00000   8.00000   8.00000"]) + "\n")
        return GmxResult(argv=[gmx, *args], returncode=0, stdout="", stderr="", gmx_version="test"), \
            GmxInvocation(argv=[gmx, *args], returncode=0, gmx_version="test")

    monkeypatch.setattr(box_mod, "run_staged", fake_editconf)
    monkeypatch.setattr(box_mod, "gmx_available", lambda gmx: True)
    return tmp_path


REQ = BoxRequest(mode="vectors", vectors_nm=(8.0, 8.0, 8.0))


def failing_replace(*, on_provenance: bool, on_rollback: bool):
    real = staging_mod.os.replace

    def replace(src, dst):
        src, dst = Path(src), Path(dst)
        if on_provenance and dst.name.endswith(".provenance.json"):
            raise OSError("simulated: cannot write sidecar")
        if on_rollback and ".simforge-staging" in str(dst) and not ".simforge-staging" in str(src):
            raise OSError("simulated: cannot roll back")
        return real(src, dst)
    return replace


def test_commit_success_writes_output_and_sidecar(boxable):
    r = set_box(boxable / "system.gro", boxable / "boxed.gro", REQ)
    assert r.status == OpStatus.SUCCEEDED
    assert (boxable / "boxed.gro").is_file() and (boxable / "boxed.gro.provenance.json").is_file()
    assert r.outputs[0].path == str((boxable / "boxed.gro").resolve()) and not staging_dirs(boxable)


def test_sidecar_failure_rolls_outputs_back(boxable, monkeypatch):
    monkeypatch.setattr(staging_mod, "_replace", failing_replace(on_provenance=True, on_rollback=False))
    r = set_box(boxable / "system.gro", boxable / "boxed.gro", REQ)
    assert r.status == OpStatus.FAILED
    assert not (boxable / "boxed.gro").exists() and not (boxable / "boxed.gro.provenance.json").exists()
    assert r.staging_dir and any("rolled back" in w for w in r.warnings)


def test_unrecoverable_sidecar_failure_is_never_success(boxable, monkeypatch):
    monkeypatch.setattr(staging_mod, "_replace", failing_replace(on_provenance=True, on_rollback=True))
    r = set_box(boxable / "system.gro", boxable / "boxed.gro", REQ)
    assert r.status == OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED
    assert not r.ok and r.outputs == [] and r.provenance_path is None
    assert (boxable / "boxed.gro").exists() and not (boxable / "boxed.gro.provenance.json").exists()


def test_sidecar_failure_restores_overwritten_previous_output(boxable, monkeypatch):
    out = boxable / "boxed.gro"
    out.write_text("previous scientific output\n")
    monkeypatch.setattr(staging_mod, "_replace", failing_replace(on_provenance=True, on_rollback=False))
    r = set_box(boxable / "system.gro", out, REQ, overwrite=True)
    assert r.status == OpStatus.FAILED
    assert out.read_text() == "previous scientific output\n"
