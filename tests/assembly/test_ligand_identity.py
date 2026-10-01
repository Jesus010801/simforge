"""Ligand identity: graph isomorphism first, atom order never automatic."""
from __future__ import annotations

import numpy as np

from core.assembly.chemistry import graph_from_coordinates, graph_from_topology, perceive_bonds
from core.assembly.ligand_identity import heavy_isomorphisms, match_ligand
from core.assembly.models import Tier
from tests.assembly import _toy


def _ref(with_coords=True):
    names, el, xyz, bonds = _toy.toluene_geometry()
    return graph_from_topology(names, [_toy.MASS[e] for e in el], bonds, xyz if with_coords else None)


def _pose(shuffle=True, seed=7, **kw):
    seg = _toy.ligand_pose_seg(shuffle=shuffle, rot_seed=seed, **kw)
    return graph_from_coordinates(seg.atoms, seg.xyz), seg


def test_perceived_toluene_graph_is_clean():
    g, _ = _pose()
    hg = g.heavy_subgraph()
    assert g.connectivity == "perceived"
    assert hg.n == 7 and hg.n_bonds == 7 and hg.is_connected()
    assert not g.uncertain_pairs and not g.valence_violations and not g.clashes


def test_isomorphism_counts_graph_symmetry():
    """Toluene's heavy-atom graph has a mirror automorphism: 2 mappings, one coset."""
    isos, truncated = heavy_isomorphisms(_ref().heavy_subgraph(), _pose()[0].heavy_subgraph())
    assert len(isos) == 2 and not truncated


def test_shuffled_rotated_pose_maps_by_graph_not_order():
    ref = _ref()
    pose, seg = _pose(shuffle=True)
    rep = match_ligand(ref, pose, ref_name="TOL", pose_name="TOLU")
    assert rep.method == "graph_isomorphism"
    assert rep.classification.tier == Tier.HIGH            # perceived pose connectivity caps at HIGH
    assert rep.reference_heavy_atoms == rep.pose_heavy_atoms == 7
    assert rep.hydrogens_to_transfer == 8
    assert rep.rotation_determinant == 1.0
    assert rep.correspondence_fit_rmsd_nm < 0.01 and rep.geometry_compatible
    # the mapping is a true correspondence, not file order: the symmetry-unique
    # atoms (ipso C00, para C03, methyl C06) map to their own pose atoms; ring
    # ortho/meta pairs may map either way (graph + geometric symmetry).
    for ref_i in (0, 3, 6):
        assert seg.atoms[rep.mapping[ref_i]] == f"C{ref_i + 1}"
    assert {seg.atoms[rep.mapping[i]] for i in (1, 5)} == {"C2", "C6"}
    assert rep.mapping != {i: i for i in range(7)}


def test_explicit_connectivity_on_both_sides_is_certain():
    ref = _ref()
    names, el, xyz, bonds = _toy.toluene_geometry()
    heavy = [i for i, e in enumerate(el) if e != "H"]
    conect = [(heavy.index(i), heavy.index(j)) for i, j in bonds if i in heavy and j in heavy]
    pose = graph_from_coordinates([names[i] for i in heavy], xyz[heavy], explicit_elements=["C"] * 7,
                                  conect=conect)
    rep = match_ligand(ref, pose)
    assert rep.classification.tier == Tier.CERTAIN


def test_composition_mismatch_is_decisive_contradiction():
    ref = _ref()
    pose, _ = _pose()
    pose.elements[0] = "N"
    rep = match_ligand(ref, pose)
    assert rep.classification.tier == Tier.NONE
    assert not rep.mapping


def test_same_composition_different_graph_is_rejected():
    """C7 chain (heptane skeleton) vs toluene: equal composition, not isomorphic."""
    ref = _ref()
    chain = np.array([[0.153 * k, 0.0, 0.03 * (k % 2)] for k in range(7)])
    pose = graph_from_coordinates([f"C{k}" for k in range(7)], chain)
    rep = match_ligand(ref, pose)
    assert rep.method != "graph_isomorphism"
    assert any(e.kind == "graph_isomorphism" and e.contradiction for e in rep.classification.evidence)
    assert rep.classification.tier in (Tier.LOW, Tier.NONE)


def test_atom_order_is_only_an_explicit_opt_in():
    """Break one perceived bond so the graph cannot match; order must not be used silently."""
    ref = _ref(with_coords=False)
    pose, seg = _pose(shuffle=False)
    xyz = seg.xyz.copy()
    xyz[6] += (xyz[6] - xyz[0]) * 2.0                     # stretch C-CH3 far beyond bonding
    broken = graph_from_coordinates(seg.atoms, xyz)
    rep = match_ligand(ref, broken)
    assert rep.method not in ("graph_isomorphism", "atom_order")
    rep2 = match_ligand(ref, broken, allow_order_mapping=True)
    assert rep2.method == "atom_order"
    assert rep2.classification.tier == Tier.LOW


def test_grey_zone_distances_are_reported_not_forced():
    els = ["C", "C"]
    rsum = 0.152
    bonds, uncertain, _ = perceive_bonds(els, np.array([[0, 0, 0], [rsum + 0.05, 0, 0]]))
    assert not bonds and uncertain                        # neither bonded nor silently ignored


def test_fit_threshold_gates_geometry_only_not_identity():
    """A failed fit gate is reported as geometry incompatibility; it never edits mapping confidence."""
    ref = _ref()
    _, seg = _pose()
    noisy = seg.xyz + np.random.default_rng(3).normal(scale=0.004, size=seg.xyz.shape)
    pose = graph_from_coordinates(seg.atoms, noisy)
    loose = match_ligand(ref, pose)
    strict = match_ligand(ref, pose, fit_threshold_nm=1e-3)
    assert strict.method == loose.method == "graph_isomorphism"
    assert loose.geometry_compatible is True and strict.geometry_compatible is False
    assert strict.classification.tier == loose.classification.tier == Tier.HIGH
    assert not any("rmsd" in e.kind for e in strict.classification.evidence)
