"""Deterministic workspace names and relative-include relocation."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from core.assembly_execution.includes import relocate_topology, verify_written
from core.assembly_execution.workspace import Workspace, call_key, slug
from core.provenance import sha256_file


def test_call_key_and_names_are_deterministic(tmp_path):
    k1 = call_key("SOLVATE", {"b": 2, "a": 1}, {"topology": "t", "coordinates": "c"})
    k2 = call_key("SOLVATE", {"a": 1, "b": 2}, {"coordinates": "c", "topology": "t"})
    assert k1 == k2
    assert call_key("SOLVATE", {"a": 1, "b": 3}, {"coordinates": "c", "topology": "t"}) != k1
    assert call_key("SOLVATE", {"a": 1, "b": 2}, {"coordinates": "X", "topology": "t"}) != k1
    ws = Workspace(tmp_path)
    p = ws.artifact_path("ADD_IONS", k1, "gro")
    assert p == tmp_path.resolve() / ".simforge/assembly/artifacts" / f"add-ions-{k1[:12]}.gro"
    assert slug("CLEAN_MEMBRANE_CORE_WATER") == "clean-membrane-core-water"


def test_snapshots_are_never_rewritten(tmp_path):
    ws = Workspace(tmp_path)
    ws.create()
    p = ws.write_once(ws.run_dir("r") / "observation-000.json", "{}\n")
    with pytest.raises(Exception):
        ws.write_once(p, "changed\n")
    assert p.read_text() == "{}\n"


@pytest.fixture
def project(tmp_path):
    root = tmp_path / "proj"
    (root / "toy.ff").mkdir(parents=True)
    (root / "toy.ff" / "forcefield.itp").write_text("[ defaults ]\n1 2 yes 0.5 0.5\n")
    (root / "mol.itp").write_text("[ moleculetype ]\nMOL 3\n")
    (root / "sub").mkdir()
    (root / "sub" / "posre.itp").write_text("; posre\n")
    lib = tmp_path / "gmxlib"
    (lib / "oplsaa.ff").mkdir(parents=True)
    (lib / "oplsaa.ff" / "tip3p.itp").write_text("; library water\n")
    top = root / "topol.top"
    top.write_text('#include "toy.ff/forcefield.itp"\n'
                   '#include "mol.itp"\n'
                   '#ifdef POSRES\n#include "sub/posre.itp"\n#endif\n'
                   '#include "oplsaa.ff/tip3p.itp"\n'
                   '#include <oplsaa.ff/ions.itp>\n'
                   "\n[ system ]\nx\n\n[ molecules ]\nMOL 1\n")
    return root, top, lib


def test_quoted_includes_are_rewritten_and_verified(project, tmp_path, monkeypatch):
    root, top, lib = project
    dest = root / ".simforge/assembly/artifacts/solvate-abc.top"
    rep = relocate_topology(top, dest, search_dirs=[lib])
    assert rep.ok, rep.problems
    by = {r.spec: r for r in rep.rewrites}
    assert by["toy.ff/forcefield.itp"].rewritten == "../../../toy.ff/forcefield.itp"
    assert by["sub/posre.itp"].action == "rewritten"            # inactive branch too: defines decide later
    assert by["oplsaa.ff/tip3p.itp"].action == "library"        # resolved via the library path: unchanged
    assert by["oplsaa.ff/ions.itp"].kind == "system" and by["oplsaa.ff/ions.itp"].action == "system"
    for r in rep.rewrites:
        if r.action == "rewritten":
            assert r.verified and r.sha256 == sha256_file(r.original)
    assert '#include <oplsaa.ff/ions.itp>' in rep.text and '#include "oplsaa.ff/tip3p.itp"' in rep.text
    dest.parent.mkdir(parents=True)
    dest.write_text(rep.text)
    elsewhere = tmp_path / "cwd"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)                                # never relies on the working directory
    assert verify_written(dest, rep) == []
    for r in rep.rewrites:
        if r.action == "rewritten":
            assert (dest.parent / r.rewritten).resolve() == Path(r.original)


def test_relocation_into_the_same_directory_changes_nothing(project):
    root, top, lib = project
    rep = relocate_topology(top, root / "copy.top", search_dirs=[lib])
    assert rep.ok and rep.text == top.read_text()
    assert all(r.action in ("unchanged", "library", "system") for r in rep.rewrites)


def test_unresolved_include_is_a_problem(project):
    root, top, lib = project
    top.write_text(top.read_text() + '#include "missing.itp"\n')
    rep = relocate_topology(top, root / ".simforge/x.top", search_dirs=[lib])
    assert not rep.ok and any("missing.itp" in p for p in rep.problems)


def test_library_include_shadowed_at_destination_is_a_problem(project):
    root, top, lib = project
    dest_dir = root / "elsewhere"
    (dest_dir / "oplsaa.ff").mkdir(parents=True)
    (dest_dir / "oplsaa.ff" / "tip3p.itp").write_text("; a different water!\n")
    rep = relocate_topology(top, dest_dir / "t.top", search_dirs=[lib])
    assert not rep.ok and any("shadow" in p for p in rep.problems)


def test_verify_written_detects_a_changed_target(project):
    root, top, lib = project
    dest = root / ".simforge/assembly/artifacts/t.top"
    rep = relocate_topology(top, dest, search_dirs=[lib])
    dest.parent.mkdir(parents=True)
    dest.write_text(rep.text)
    (root / "mol.itp").write_text("[ moleculetype ]\nMOL 3\n; edited\n")
    assert any("mol.itp" in p for p in verify_written(dest, rep))


def test_text_override_is_interpreted_at_the_source_location(project):
    root, top, lib = project
    text = top.read_text().replace("MOL 1", "MOL 2")
    rep = relocate_topology(top, root / ".simforge/assembly/artifacts/t.top", text=text, search_dirs=[lib])
    assert rep.ok and "MOL 2" in rep.text and '"../../../mol.itp"' in rep.text
    assert os.path.basename(rep.source) == "topol.top"
