"""Mandatory pose-semantics regressions: fit RMSD vs direct pose RMSD.

    correspondence_fit_rmsd  (after Kabsch)    -> geometries compatible?
    direct_pose_rmsd         (as-is, no motion) -> already in the desired pose?

Only a low *direct* RMSD may skip TRANSFER_LIGAND_POSE.
"""
from __future__ import annotations

import os
import random

import numpy as np
import pytest

from core.assembly.chemistry import graph_from_coordinates, graph_from_topology
from core.assembly.ligand_identity import DEFAULT_POSE_TRANSFER_THRESHOLD_NM, match_ligand
from core.assembly.models import Tier
from core.assembly.pipeline import AssembleOptions, reason
from tests.assembly import _toy


def _relationship(m):
    rel = [r for r in m.relationships if r.kind == "ligand_pose_parameterization"]
    assert len(rel) == 1
    return rel[0]


def _ops(m):
    return [o.operation for o in m.plan.operations]


# ── A. same geometry, same pose ─────────────────────────────────────────────

def test_A_same_geometry_same_pose_skips_transfer(tmp_path):
    _toy.build(tmp_path, ligand="pose_in_place")
    m = reason(tmp_path).manifest
    d = _relationship(m).details
    g, pt = d["geometry"], d["pose_transfer"]
    assert g["correspondence_fit_rmsd_nm"] < 1e-3
    assert g["direct_pose_rmsd_nm"] < 1e-3
    assert g["translation_nm"] < 1e-3 and g["rotation_angle_deg"] < 0.5
    assert pt["decision"] == "skip"
    assert "TRANSFER_LIGAND_POSE" not in _ops(m)
    skipped = {s.operation: s.reason for s in m.plan.skipped}
    assert "direct (in-place) heavy-atom RMSD" in skipped["TRANSFER_LIGAND_POSE"]
    assert "REPLACE_LIGAND_COORDINATES" in _ops(m)          # the coordinate-only residue still needs H


# ── B. same geometry, rotated + translated ──────────────────────────────────

def test_B_same_geometry_moved_requires_transfer(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    m = reason(tmp_path).manifest
    d = _relationship(m).details
    g, pt = d["geometry"], d["pose_transfer"]
    assert g["correspondence_fit_rmsd_nm"] < 1e-3            # geometries compatible
    assert g["direct_pose_rmsd_nm"] > 0.5                     # but not in the pose
    assert g["translation_nm"] > 0.5 and g["rotation_angle_deg"] > 5
    assert g["rotation_determinant"] == 1.0
    assert pt["decision"] == "required"
    seq = _ops(m)
    assert "TRANSFER_LIGAND_POSE" in seq
    assert seq.index("TRANSFER_LIGAND_POSE") < seq.index("REPLACE_LIGAND_COORDINATES")


def test_low_fit_rmsd_alone_never_skips_transfer():
    names, el, xyz, bonds = _toy.toluene_geometry()
    ref = graph_from_topology(names, [_toy.MASS[e] for e in el], bonds, xyz)
    seg = _toy.ligand_pose_seg(shuffle=False)                  # rigid copy, moved
    rep = match_ligand(ref, graph_from_coordinates(seg.atoms, seg.xyz))
    assert rep.correspondence_fit_rmsd_nm < DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    assert rep.direct_pose_rmsd_nm > DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    assert rep.pose_transfer == "required"


def test_pose_transfer_threshold_is_configurable(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    m = reason(tmp_path, AssembleOptions(pose_transfer_threshold_nm=100.0)).manifest
    assert _relationship(m).details["pose_transfer"]["decision"] == "skip"


# ── C. wrong identity ───────────────────────────────────────────────────────

def test_C_incompatible_graph_is_never_silently_accepted(tmp_path):
    _toy.build(tmp_path, ligand="wrong")
    m = reason(tmp_path).manifest
    st = m.initial_state
    assert st.ligands and st.ligands[0].residue_name == "HEPT"
    assert st.ligands[0].parameterization is None
    rels = [r for r in m.relationships if r.kind == "ligand_pose_parameterization"]
    assert all(r.classification.tier not in (Tier.HIGH, Tier.CERTAIN) for r in rels)
    assert all(any(e.kind == "graph_isomorphism" and e.contradiction for e in r.classification.evidence)
               for r in rels)
    rejected = st.facets["ligand_parameterization"].status.value == "absent"
    decided = any(d.id.startswith("ligand_parameterization:") for d in m.decisions)
    assert rejected or decided
    assert m.plan.status in ("blocked", "decision_required")
    assert "TRANSFER_LIGAND_POSE" not in _ops(m) or m.plan.status == "decision_required"


def test_geometry_incompatible_high_confidence_mapping_is_a_decision(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    m = reason(tmp_path, AssembleOptions(fit_threshold_nm=1e-6)).manifest
    rel = _relationship(m)
    assert rel.classification.tier == Tier.HIGH                       # identity unchanged
    assert rel.details["geometry"]["geometry_compatible"] is False
    assert any(d.id.startswith("ligand_parameterization:") for d in m.decisions)
    assert m.plan.status == "decision_required"


# ── D. symmetric ligand ─────────────────────────────────────────────────────

def test_D_symmetric_ligand_is_deterministic(tmp_path):
    _toy.build(tmp_path, ligand="pose_in_place")
    reports = []
    names = sorted(os.listdir(tmp_path))
    rng = random.Random(5)
    for _ in range(4):
        order = names[:]
        rng.shuffle(order)
        m = reason(tmp_path, listdir=lambda _p, o=order: list(o)).manifest
        reports.append(_relationship(m).details)
    first = reports[0]
    assert first["n_isomorphisms"] == 2                                # ring mirror symmetry
    assert first["mapping_confidence"] == "HIGH"
    for r in reports[1:]:
        assert r["mapping_reference_to_pose"] == first["mapping_reference_to_pose"]
        assert r["geometry"] == first["geometry"]
    # among the symmetry-equivalent mappings the in-place one (direct ~0) is chosen
    assert first["geometry"]["direct_pose_rmsd_nm"] < 1e-3


def test_D_symmetric_mappings_share_identity_and_fit():
    names, el, xyz, bonds = _toy.toluene_geometry()
    ref = graph_from_topology(names, [_toy.MASS[e] for e in el], bonds, xyz)
    seg = _toy.ligand_pose_seg(shuffle=True)
    a = match_ligand(ref, graph_from_coordinates(seg.atoms, seg.xyz))
    b = match_ligand(ref, graph_from_coordinates(seg.atoms, seg.xyz))
    assert a.n_isomorphisms == 2
    assert a.mapping == b.mapping
    assert a.classification.tier == b.classification.tier == Tier.HIGH
    assert a.second_best_fit_rmsd_nm is None or a.second_best_fit_rmsd_nm >= a.correspondence_fit_rmsd_nm
