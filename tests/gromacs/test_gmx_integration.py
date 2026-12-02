"""Real-GROMACS chain on the tiny fixture: set_box -> solvate -> add_ions.

Coordinate/topology consistency is re-verified independently after every
stage with the S1 alignment rule.  Reproducibility is tested semantically
(same version + inputs + request + seed -> same counts, same replaced solvent,
same molecular state); byte identity is checked only as a same-environment
property.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import parse_topology
from core.assembly.topology_alignment import align_declared
from core.gromacs.box import set_box
from core.gromacs.ions import add_ions
from core.gromacs.models import BoxRequest, IonRequest, OpStatus, SolvateRequest
from core.gromacs.solvate import solvate
from core.provenance import gromacs_data_prefix, sha256_file
from tests.gromacs._helpers import copy_tiny, requires_gmx, staging_dirs

pytestmark = requires_gmx
BOX = BoxRequest(mode="vectors", vectors_nm=(3.2, 3.2, 3.2), center=True)
IONS = dict(cation="NA", anion="CL", neutralize=True, target_concentration_molar=0.15)


def consistent(gro: Path, top: Path) -> bool:
    t = parse_topology(top, project_root=top.parent, data_dir=gromacs_data_prefix())
    return align_declared(t, read_gro(gro)).consistent


def chain(w: Path, seed: int):
    b = set_box(w / "tiny.gro", w / "boxed.gro", BOX)
    s = solvate(w / "boxed.gro", w / "topol.top", w / "solv.gro", w / "topol_solv.top",
                SolvateRequest(water_coordinates="spc216.gro"))
    i = add_ions(w / "solv.gro", w / "topol_solv.top", w / "ions.gro", w / "topol_ions.top",
                 IonRequest(**IONS, seed=seed))
    return b, s, i


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    w = copy_tiny(tmp_path_factory.mktemp("chain"))
    original = {p.name: sha256_file(p) for p in w.iterdir()}
    return w, original, chain(w, seed=20261001)


def test_set_box_stage(run):
    w, _, (b, _, _) = run
    assert b.status == OpStatus.SUCCEEDED, (b.preconditions, b.checks)
    assert b.box_after_nm[:3] == [3.2, 3.2, 3.2]
    assert b.max_internal_deviation_nm <= 0.0021 and b.atom_count == 68
    assert all(c.passed for c in b.checks)
    assert consistent(w / "boxed.gro", w / "topol.top")


def test_solvate_stage(run):
    w, _, (_, s, _) = run
    assert s.status == OpStatus.SUCCEEDED, (s.preconditions, s.checks)
    assert s.water_moleculetype == "SOL" and s.atoms_per_water == 3       # TIP3P physics, SPC216 placement
    assert s.waters_added > 0 and s.n_atoms_out == 68 + 3 * s.waters_added
    assert s.topology_water_after == s.topology_water_before + s.waters_added
    assert consistent(w / "solv.gro", w / "topol_solv.top")


def test_add_ions_stage(run):
    w, _, (_, _, i) = run
    assert i.status == OpStatus.SUCCEEDED, (i.preconditions, i.checks, i.warnings)
    assert i.net_charge_before_e == pytest.approx(2.0) and abs(i.net_charge_after_e) < 1e-3
    assert i.n_cations - i.n_anions == i.net_counterions == -2                 # two Cl- neutralize +2
    assert i.n_salt_pairs == min(i.n_cations, i.n_anions)
    assert i.solvent_before - i.solvent_after == i.n_cations + i.n_anions
    assert len(i.replaced_solvent_indices) == i.n_cations + i.n_anions
    assert abs(i.salt_pair_molarity_from_box_volume - 0.15) <= 1 / (0.602214076 * i.box_volume_nm3)
    assert i.salt_pair_molarity_from_water_ratio_estimate is not None
    pol = i.grompp_warning_policy
    assert i.coulombtype == "PME" and i.mdp_source == "simforge_default_ionization_protocol"
    assert pol.maxwarn_used == 1 and pol.expected == ["net_charge_before_ionization"]
    assert [(w.category, w.accepted) for w in pol.observed] == [("net_charge_before_ionization", True)]
    assert "Ewald electrostatics in a system with net charge" in pol.observed[0].text
    assert pol.unexpected == [] and pol.passed
    assert consistent(w / "ions.gro", w / "topol_ions.top")


def test_inputs_immutable_and_no_staging_left(run):
    w, original, _ = run
    assert {n: sha256_file(w / n) for n in original} == original
    assert staging_dirs(w) == []


def test_provenance_sidecars(run):
    w, _, (b, s, i) = run
    for res, out in ((b, "boxed.gro"), (s, "solv.gro"), (i, "ions.gro")):
        doc = json.loads((w / f"{out}.provenance.json").read_text())
        for key in ("operation", "request", "inputs", "outputs", "gromacs_version", "invocations",
                    "checks", "simforge_version", "staged_files"):
            assert key in doc
        assert doc["gromacs_version"] == res.gromacs_version
        assert doc["outputs"][0]["sha256"] == sha256_file(w / out)
    doc = json.loads((w / "ions.gro.provenance.json").read_text())
    assert doc["request"]["seed"] == 20261001
    assert doc["invocations"][1]["stdin"] == "0\n"


def test_reuse_only_with_matching_provenance(run):
    w, _, _ = run
    again = add_ions(w / "solv.gro", w / "topol_solv.top", w / "ions.gro", w / "topol_ions.top",
                     IonRequest(**IONS, seed=20261001), reuse=True)
    assert again.status == OpStatus.REUSED
    other_seed = add_ions(w / "solv.gro", w / "topol_solv.top", w / "ions.gro", w / "topol_ions.top",
                          IonRequest(**IONS, seed=1), reuse=True)
    assert other_seed.status == OpStatus.PRECONDITION_FAILED                    # request differs + outputs exist
    assert any("request differs" in w_ for w_ in other_seed.warnings)


def test_same_seed_same_semantic_state(run, tmp_path):
    w1, _, (_, _, a) = run
    w2 = copy_tiny(tmp_path / "again")
    _, _, b = chain(w2, seed=20261001)
    assert a.gromacs_version == b.gromacs_version
    assert (a.n_cations, a.n_anions) == (b.n_cations, b.n_anions)
    assert a.replaced_solvent_indices == b.replaced_solvent_indices
    g1, g2 = read_gro(w1 / "ions.gro"), read_gro(w2 / "ions.gro")
    assert g1.resname == g2.resname and g1.atomname == g2.atomname
    assert abs(g1.coords - g2.coords).max() < 1e-9
    # stronger, same-environment-only property (not a cross-version contract)
    assert (w1 / "ions.gro").read_bytes() == (w2 / "ions.gro").read_bytes()


def test_different_seed_same_composition(run, tmp_path):
    _, _, (_, _, a) = run
    w = copy_tiny(tmp_path / "seed2")
    _, _, b = chain(w, seed=7)
    assert (a.n_cations, a.n_anions, a.solvent_after) == (b.n_cations, b.n_anions, b.solvent_after)


def test_real_gromacs_failure_promotes_nothing(run, tmp_path):
    """genion cannot place 1000 M of salt: a real gmx failure, rolled back."""
    w, _, _ = run
    out = tmp_path / "x"
    out.mkdir()
    for f in ("solv.gro", "topol_solv.top", "posre.itp"):
        (out / f).write_bytes((w / f).read_bytes())
    r = add_ions(out / "solv.gro", out / "topol_solv.top", out / "bad.gro", out / "bad.top",
                 IonRequest(cation="NA", anion="CL", neutralize=True, target_concentration_molar=1000.0, seed=3))
    assert r.status == OpStatus.FAILED
    assert not (out / "bad.gro").exists() and not (out / "bad.top").exists()
    assert r.staging_dir and Path(r.staging_dir).is_dir()
    assert r.invocations[-1].returncode not in (0, None) and r.invocations[-1].error_summary
