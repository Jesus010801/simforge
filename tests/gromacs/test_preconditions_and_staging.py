"""Preconditions, overwrite policy, render mode, rollback and reuse — no GROMACS needed.

Uses the local toy project from the assembly tests (its own ``toyff.ff`` with
water/ion moleculetypes), so every topology include resolves without a
GROMACS installation.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from core.gromacs import box as box_mod
from core.gromacs.box import set_box
from core.gromacs.ions import add_ions
from core.gromacs.models import BoxRequest, GmxInvocation, IonRequest, OpStatus, SolvateRequest
from core.gromacs.runner import GmxResult
from core.gromacs.solvate import solvate
from core.gromacs.staging import target_violations, try_reuse
from tests.assembly import _toy
from tests.gromacs._helpers import staging_dirs, tree_hash

LATERAL = (6.0, 6.0)                      # toy box x, y


@pytest.fixture
def membrane(tmp_path):
    root = tmp_path / "m"
    _toy.build(root, ligand="integrated", master=True)              # protein + DPP + TOL, unsolvated
    return root


@pytest.fixture
def solvated(tmp_path):
    root = tmp_path / "s"
    _toy.build(root, ligand="integrated", master=True, water=20, membrane=False)
    return root


# ── render mode: commands only, nothing written ─────────────────────────────

def test_render_writes_nothing(membrane):
    before = tree_hash(membrane)
    r = set_box(membrane / "system.gro", membrane / "boxed.gro",
                BoxRequest(mode="vectors", vectors_nm=(*LATERAL, 15.0), center=True), execute=False)
    assert r.status == OpStatus.RENDERED
    assert r.invocations[0].argv[:2] == ["gmx", "editconf"] and r.invocations[0].returncode is None
    assert tree_hash(membrane) == before


def test_render_add_ions_reports_semantic_solvent_group(solvated):
    before = tree_hash(solvated)
    r = add_ions(solvated / "system.gro", solvated / "topol.top", solvated / "o.gro", solvated / "o.top",
                 IonRequest(cation="NA", anion="CL", neutralize=True, seed=7), execute=False)
    assert r.status == OpStatus.RENDERED, r.preconditions
    assert r.solvent_moleculetype == "SOL" and r.solvent_before == 20
    first = len(_toy.PROTEIN_RES) * 4 + 15 + 1                       # protein + toluene, then water
    assert r.solvent_group_atom_range == [first, first + 59]
    assert r.invocations[1].stdin == "0\n"
    assert r.net_charge_before_e == pytest.approx(1.0001, abs=1e-6)  # +1 protein, +0.0001 rounded ligand
    assert tree_hash(solvated) == before


# ── set_box preconditions ───────────────────────────────────────────────────

def test_membrane_lateral_change_is_rejected(membrane):
    r = set_box(membrane / "system.gro", membrane / "b.gro",
                BoxRequest(mode="vectors", vectors_nm=(7.0, 6.0, 15.0)), execute=False)
    assert r.status == OpStatus.PRECONDITION_FAILED and r.membrane_normal_axis == "z"
    assert any("lateral axis x" in v.message for v in r.preconditions)


def test_membrane_normal_axis_change_is_allowed(membrane):
    r = set_box(membrane / "system.gro", membrane / "b.gro",
                BoxRequest(mode="vectors", vectors_nm=(*LATERAL, 15.0)), execute=False)
    assert r.status == OpStatus.RENDERED


def test_membrane_distance_mode_is_rejected(membrane):
    r = set_box(membrane / "system.gro", membrane / "b.gro",
                BoxRequest(mode="distance", distance_nm=1.0), execute=False)
    assert any("distance mode" in v.message for v in r.preconditions)


def test_explicit_lateral_override_is_honoured(membrane):
    r = set_box(membrane / "system.gro", membrane / "b.gro",
                BoxRequest(mode="vectors", vectors_nm=(7.0, 7.0, 15.0), membrane_policy="allow_lateral_change"),
                execute=False)
    assert r.status == OpStatus.RENDERED


# ── overwrite policy ────────────────────────────────────────────────────────

def test_existing_output_is_never_overwritten_silently(membrane):
    out = membrane / "boxed.gro"
    out.write_text("precious\n")
    r = set_box(membrane / "system.gro", out, BoxRequest(mode="vectors", vectors_nm=(*LATERAL, 15.0)))
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert out.read_text() == "precious\n" and not staging_dirs(membrane)


def test_output_equal_to_input_is_rejected(tmp_path):
    p = tmp_path / "a.gro"
    p.write_text("x")
    v = target_violations({"out": p}, {"in": p}, overwrite=True)
    assert any("also an input" in x.message for x in v)


def test_topology_out_must_differ_from_topology_in(solvated):
    r = add_ions(solvated / "system.gro", solvated / "topol.top", solvated / "o.gro", solvated / "topol.top",
                 IonRequest(cation="NA", anion="CL", neutralize=True, seed=7))
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert any("also an input" in v.message for v in r.preconditions)


def test_missing_gromacs_is_reported_not_raised(membrane):
    before = tree_hash(membrane)
    r = set_box(membrane / "system.gro", membrane / "b.gro",
                BoxRequest(mode="vectors", vectors_nm=(*LATERAL, 15.0)), gmx="no-such-gmx-binary")
    assert r.status == OpStatus.TOOL_UNAVAILABLE
    assert tree_hash(membrane) == before


# ── solvate preconditions: placement vs physics ─────────────────────────────

def _template(path: Path, resname: str, names: list[str], n: int = 4) -> Path:
    segs = [_toy.Seg(resname, names, np.array([[0.3 * k, 0.1 * j, 0.0] for j in range(len(names))]))
            for k in range(n)]
    _toy.write_gro(path, segs, box=(1.86206, 1.86206, 1.86206))
    return path


def test_four_site_template_against_three_site_model_is_rejected(membrane):
    tpl = _template(membrane / "tip4p_like.gro", "SOL", ["OW", "HW1", "HW2", "MW"])
    r = solvate(membrane / "system.gro", membrane / "topol.top", membrane / "o.gro", membrane / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert any("4 atoms per molecule" in v.message for v in r.preconditions)


def test_template_residue_name_must_match_moleculetype(membrane):
    tpl = _template(membrane / "wat.gro", "WAT", ["OW", "HW1", "HW2"])
    r = solvate(membrane / "system.gro", membrane / "topol.top", membrane / "o.gro", membrane / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert any("residue name 'WAT'" in v.message for v in r.preconditions)


def test_compatible_template_from_another_model_is_accepted(membrane):
    """SPC-geometry placement into the topology's 3-site water: structure, not file name, decides."""
    tpl = _template(membrane / "spc_like.gro", "SOL", ["OW", "HW1", "HW2"])
    r = solvate(membrane / "system.gro", membrane / "topol.top", membrane / "o.gro", membrane / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert r.status == OpStatus.RENDERED, r.preconditions
    assert r.water_moleculetype == "SOL" and r.atoms_per_water == 3


def test_topology_without_water_is_rejected(membrane):
    top = membrane / "topol.top"
    top.write_text(top.read_text().replace('#include "toyff.ff/water.itp"\n', ""))
    tpl = _template(membrane / "spc_like.gro", "SOL", ["OW", "HW1", "HW2"])
    r = solvate(membrane / "system.gro", top, membrane / "o.gro", membrane / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert any("no water moleculetype" in v.message for v in r.preconditions)


def test_relocated_topology_with_relative_includes_is_rejected(membrane, tmp_path):
    other = tmp_path / "elsewhere"
    other.mkdir()
    tpl = _template(membrane / "spc_like.gro", "SOL", ["OW", "HW1", "HW2"])
    r = solvate(membrane / "system.gro", membrane / "topol.top", other / "o.gro", other / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert any("would not resolve" in v.message for v in r.preconditions)


def test_inconsistent_input_topology_is_rejected(membrane):
    top = membrane / "topol.top"
    top.write_text(top.read_text().replace("DPP             1", "DPP             2"))
    tpl = _template(membrane / "spc_like.gro", "SOL", ["OW", "HW1", "HW2"])
    r = solvate(membrane / "system.gro", top, membrane / "o.gro", membrane / "o.top",
                SolvateRequest(water_coordinates=str(tpl)), execute=False)
    assert any("does not reproduce the input coordinates" in v.message for v in r.preconditions)


def test_undefined_ion_is_rejected(solvated):
    r = add_ions(solvated / "system.gro", solvated / "topol.top", solvated / "o.gro", solvated / "o.top",
                 IonRequest(cation="K", anion="CL", neutralize=True, seed=7), execute=False)
    assert any("'K' is not defined" in v.message for v in r.preconditions)


# ── rollback: a blocking postcondition failure promotes nothing ─────────────

def test_postcondition_failure_keeps_outputs_absent_and_staging_reported(membrane, monkeypatch):
    def deforming_editconf(args, st, *, gmx, stdin=None, timeout=3600.0):
        text = (st.path / "input.gro").read_text().splitlines()
        line = text[2]
        text[2] = line[:20] + f"{float(line[20:28]) + 0.5:8.3f}" + line[28:]      # move one atom
        (st.path / "output.gro").write_text("\n".join(text[:-1] + ["   6.00000   6.00000  15.00000"]) + "\n")
        return GmxResult(argv=[gmx, *args], returncode=0, stdout="", stderr="", gmx_version="test"), \
            GmxInvocation(argv=[gmx, *args], returncode=0, gmx_version="test")

    monkeypatch.setattr(box_mod, "run_staged", deforming_editconf)
    monkeypatch.setattr(box_mod, "gmx_available", lambda gmx: True)
    out = membrane / "boxed.gro"
    r = set_box(membrane / "system.gro", out, BoxRequest(mode="vectors", vectors_nm=(*LATERAL, 15.0)))
    assert r.status == OpStatus.FAILED
    failed = [c.name for c in r.checks if not c.passed]
    assert "relative_geometry_unchanged" in failed
    assert not out.exists() and not Path(str(out) + ".provenance.json").exists()
    assert r.staging_dir and (Path(r.staging_dir) / "output.gro").is_file()
    assert staging_dirs(membrane) == [Path(r.staging_dir)]


# ── reuse requires matching provenance, not a filename ──────────────────────

def test_reuse_requires_matching_hashes_request_and_version(tmp_path):
    inp, out, prov = tmp_path / "in.gro", tmp_path / "out.gro", tmp_path / "out.gro.provenance.json"
    inp.write_text("A"); out.write_text("B")
    from core.provenance import sha256_file
    doc = {"operation": "set_box", "request": {"r": 1}, "gromacs_version": "2025.2",
           "inputs": [{"role": "in", "sha256": sha256_file(inp)}],
           "outputs": [{"role": "out", "sha256": sha256_file(out)}]}
    prov.write_text(json.dumps(doc))
    args = ("set_box", {"r": 1}, {"in": inp}, {"out": out}, prov)
    assert try_reuse(*args, "2025.2")[0] is not None
    assert "version" in try_reuse(*args, "2024.1")[1]
    assert "request" in try_reuse("set_box", {"r": 2}, {"in": inp}, {"out": out}, prov, "2025.2")[1]
    out.write_text("tampered")
    assert "output out" in try_reuse(*args, "2025.2")[1]
    prov.unlink()
    assert try_reuse(*args, "2025.2") == (None, "no provenance sidecar")
