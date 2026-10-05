"""Pure units: deterministic argv, request validation, result serialization."""
from __future__ import annotations

import json

import pytest
from pydantic import ValidationError

from core.gromacs.commands import (
    DEFAULT_IONS_MDP, editconf_args, genion_args, grompp_args, index_file, parse_mdp, solvate_args,
    with_include_path,
)
from core.gromacs.models import (
    AddIonsResult, BoxRequest, Check, IonRequest, OpStatus, SetBoxResult, SolvateRequest,
)


def test_editconf_vectors_is_deterministic_and_never_centres_implicitly():
    req = BoxRequest(mode="vectors", vectors_nm=(12.44332, 12.4414, 19.2), center=True)
    t = (0.243338, -0.187872, -0.676504)
    assert editconf_args(req, t) == ["editconf", "-f", "input.gro", "-o", "output.gro", "-bt", "triclinic",
                                     "-box", "12.44332", "12.44140", "19.20000", "-noc",
                                     "-translate", "0.243338", "-0.187872", "-0.676504"]
    assert editconf_args(req, t) == editconf_args(BoxRequest(**req.model_dump()), t)


def test_editconf_vector_mode_always_carries_noc_and_an_explicit_translation():
    args = editconf_args(BoxRequest(mode="vectors", vectors_nm=(3, 3, 3)))
    assert "-c" not in args and "-princ" not in args
    assert args[-5:] == ["-noc", "-translate", "0.000000", "0.000000", "0.000000"]


def test_recenter_policy_and_legacy_center():
    assert BoxRequest(mode="vectors", vectors_nm=(3, 3, 3)).placement == "none"
    assert BoxRequest(mode="vectors", vectors_nm=(3, 3, 3), center=True).placement == "geometric"
    assert BoxRequest(mode="vectors", vectors_nm=(3, 3, 3), recenter="preserve_box_center").placement == \
        "preserve_box_center"
    with pytest.raises(ValidationError):
        BoxRequest(mode="vectors", vectors_nm=(3, 3, 3), center=True, recenter="none")
    with pytest.raises(ValidationError):
        BoxRequest(mode="distance", distance_nm=1.0, recenter="preserve_box_center")


def test_editconf_distance_mode_is_explicitly_centered():
    req = BoxRequest(mode="distance", distance_nm=1.2, box_type="dodecahedron")
    assert req.center is True
    assert editconf_args(req) == ["editconf", "-f", "input.gro", "-o", "output.gro", "-bt", "dodecahedron",
                                  "-d", "1.20000", "-c"]


@pytest.mark.parametrize("kw", [
    {"mode": "vectors"},                                              # no vectors
    {"mode": "vectors", "vectors_nm": (3, 3, 0)},
    {"mode": "vectors", "vectors_nm": (3, 3, 3), "distance_nm": 1.0},
    {"mode": "distance"},
    {"mode": "vectors", "vectors_nm": (3, 3, 3), "box_type": "dodecahedron"},
])
def test_box_request_has_no_implicit_box(kw):
    with pytest.raises(ValidationError):
        BoxRequest(**kw)


def test_box_request_mode_is_required():
    with pytest.raises(ValidationError):
        BoxRequest(vectors_nm=(3, 3, 19.2))


def test_solvate_args_keep_placement_template_verbatim():
    assert solvate_args("spc216.gro") == ["solvate", "-cp", "input.gro", "-cs", "spc216.gro", "-o", "output.gro",
                                          "-p", "topol.top"]


def test_seed_is_required():
    with pytest.raises(ValidationError):
        IonRequest(cation="NA", anion="CL", neutralize=True)


def test_ion_request_needs_something_to_do():
    with pytest.raises(ValidationError):
        IonRequest(cation="NA", anion="CL", neutralize=False, seed=1)


def test_genion_args_and_stdin():
    args, stdin = genion_args(cation="NA", anion="CL", cation_charge=1, anion_charge=-1, neutralize=True,
                              concentration=0.15, seed=42)
    assert args == ["genion", "-s", "ions.tpr", "-n", "genion_solvent.ndx", "-o", "output.gro", "-p", "topol.top",
                    "-pname", "NA", "-pq", "1", "-nname", "CL", "-nq", "-1", "-seed", "42", "-neutral",
                    "-conc", "0.15000"]
    assert stdin == "0\n"                                            # one-group private index, never "13"


def test_grompp_maxwarn_comes_from_the_policy_value():
    assert grompp_args(1)[-2:] == ["-maxwarn", "1"]


def test_default_ionization_protocol_keeps_pme():
    mdp = parse_mdp(DEFAULT_IONS_MDP)
    assert mdp["coulombtype"] == "PME" and mdp["rcoulomb"] == "1.0" and mdp["cutoff-scheme"] == "Verlet"


def test_caller_mdp_is_preserved_except_include_search_path():
    caller = "coulombtype = PME ; keep me\nrcoulomb = 1.2\nns_type = grid\n"
    out = with_include_path(caller, ["/abs/top"])
    assert out.startswith(caller.rstrip("\n"))
    assert parse_mdp(out)["include"] == "-I/abs/top"
    merged = with_include_path("include = -I/mine\ncoulombtype = PME\n", ["/abs/top"])
    assert parse_mdp(merged)["include"] == "-I/mine -I/abs/top"
    assert parse_mdp(merged)["coulombtype"] == "PME"


def test_index_file_names_group_after_solvent_moleculetype():
    text = index_file("SOL", 69, 100)
    assert text.splitlines()[0] == "[ SOL ]"
    ids = [int(x) for line in text.splitlines()[1:] for x in line.split()]
    assert ids == list(range(69, 101))


def test_results_round_trip_through_json():
    for cls, extra in ((SetBoxResult, {"translation_nm": [1.0, 0.0, 0.0]}),
                       (AddIonsResult, {"n_cations": 3, "n_anions": 5, "net_counterions": -2})):
        r = cls(status=OpStatus.SUCCEEDED, request={"x": 1},
                checks=[Check(name="c", passed=True, values={"a": 1})], **extra)
        again = cls.model_validate(json.loads(r.model_dump_json()))
        assert again == r and again.ok
