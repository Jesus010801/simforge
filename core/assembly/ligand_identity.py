"""Ligand identity: does a coordinate pose correspond to a parameterized molecule?

Evidence priority (highest first):

1. heavy-atom graph isomorphism (element-labelled, modulo graph symmetry)
2. atom names + chemical environment (element, heavy degree)
3. element/geometry fingerprint (``ligand.pose_rewriter.match_atoms_nearest_neighbour``)
4. atom order — **only** with an explicit ``allow_order_mapping`` opt-in

Graph symmetry: all isomorphisms between two graphs form one coset of the
automorphism group, so an isomorphism is always unique *modulo symmetry*.
Among symmetry-equivalent mappings the reported one minimises
(fit RMSD, direct RMSD), with a deterministic tie-break on index order.

Four separate concepts, never collapsed into one threshold:

* **mapping confidence** — chemical identity + correspondence, from graph /
  composition / stereo evidence only (``classification.tier``).  Geometry
  never raises or lowers it.
* **correspondence_fit_rmsd** — heavy-atom RMSD *after* optimal Kabsch
  rotation + translation: are the two mapped geometries compatible
  (same conformer up to rigid motion)?  Gated by ``fit_threshold_nm``.
* **direct_pose_rmsd** — heavy-atom RMSD of the mapped coordinates *as they
  are*, with no rotation or translation: is the parameterized geometry
  already in the desired spatial pose?
* **pose-transfer decision** — ``skip`` only when ``direct_pose_rmsd`` is
  at or below the tight ``pose_transfer_threshold_nm``.  A low fit RMSD
  alone never justifies skipping transfer.

Read-only: this module reports the mapping that *would* be used for pose
transfer (S3); it never transfers coordinates.
"""
from __future__ import annotations

from collections import Counter, deque
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from core.assembly.chemistry import HeavyGraph, MolGraph
from core.assembly.models import Classification, Evidence, Strength, Tier, tier_rank
from utils.geometry_alignment import align

#: Geometry-compatibility gate on ``correspondence_fit_rmsd`` (nm).  It gates ONLY
#: whether the parameterization conformer and the pose are rigidly superposable
#: under the chosen mapping.  It does not gate chemical identity, mapping
#: quality or pose-transfer necessity.  A docked pose can legitimately differ in
#: torsions (heavy-atom transfer handles that), so failing it asks for a decision
#: rather than rejecting the identity.  Configurable.
DEFAULT_FIT_THRESHOLD_NM = 0.20
#: Pose-transfer gate on ``direct_pose_rmsd`` (nm).  Tight: about the precision
#: of a GRO file (0.001 nm) plus rounding headroom.  Below it the parameterized
#: geometry already sits in the pose and transfer is redundant.  Configurable.
DEFAULT_POSE_TRANSFER_THRESHOLD_NM = 0.01
MAX_ISOMORPHISMS = 5000
#: Stereochemistry is only questioned for a superposition this close (nm, largest heavy-atom
#: displacement) — the rigid placement tolerance; anything looser is never placed.
STEREO_FIT_TOLERANCE_NM = 0.02
#: Two role assignments are told apart by the pose's own 1-2/1-3 distances (which no mirror image
#: changes) when one deviates at least this much more (nm) AND at least twice as much.  Refusing a
#: geometry takes the larger margin: anything between is left to an explicit selection.
STEREO_ACCEPT_MARGIN_NM = 0.002
STEREO_REFUSE_MARGIN_NM = 0.004


@dataclass
class MappingReport:
    method: str                                  # graph_isomorphism | atom_names_environment | element_fingerprint | atom_order | none
    reference_heavy_atoms: int
    pose_heavy_atoms: int
    reference_hydrogens: int
    pose_hydrogens: int
    reference_connectivity: str
    pose_connectivity: str
    composition_reference: dict[str, int]
    composition_pose: dict[str, int]
    n_isomorphisms: int = 0
    enumeration_truncated: bool = False
    mapping: dict[int, int] = field(default_factory=dict)   # reference atom idx -> pose atom idx (0-based within molecule)
    correspondence_fit_rmsd_nm: Optional[float] = None
    fit_threshold_nm: float = DEFAULT_FIT_THRESHOLD_NM
    geometry_compatible: Optional[bool] = None
    direct_pose_rmsd_nm: Optional[float] = None
    pose_transfer_threshold_nm: float = DEFAULT_POSE_TRANSFER_THRESHOLD_NM
    pose_transfer: str = "undetermined"         # skip | required | undetermined
    pose_transfer_reason: str = ""
    translation_nm: Optional[float] = None       # |centroid(pose) - centroid(reference)|, mapped heavy atoms
    rotation_angle_deg: Optional[float] = None   # angle of the optimal Kabsch rotation
    rotation_determinant: Optional[float] = None
    mirror_fit_rmsd_nm: Optional[float] = None
    second_best_fit_rmsd_nm: Optional[float] = None
    hydrogens_to_transfer: int = 0
    #: would the superposed geometry have another configuration than the pose?
    stereochemistry: str = "consistent"          # consistent | incompatible | undetermined
    stereochemistry_detail: str = ""
    classification: Optional[Classification] = None

    def to_dict(self) -> dict:
        return {
            "method": self.method,
            "reference_heavy_atoms": self.reference_heavy_atoms,
            "pose_heavy_atoms": self.pose_heavy_atoms,
            "reference_hydrogens": self.reference_hydrogens,
            "pose_hydrogens": self.pose_hydrogens,
            "reference_connectivity": self.reference_connectivity,
            "pose_connectivity": self.pose_connectivity,
            "composition_reference": self.composition_reference,
            "composition_pose": self.composition_pose,
            "n_isomorphisms": self.n_isomorphisms,
            "enumeration_truncated": self.enumeration_truncated,
            "mapping_reference_to_pose": {str(k + 1): v + 1 for k, v in sorted(self.mapping.items())},
            "mapping_confidence": self.classification.tier.value if self.classification else None,
            "geometry": {
                "correspondence_fit_rmsd_nm": self.correspondence_fit_rmsd_nm,
                "fit_threshold_nm": self.fit_threshold_nm,
                "geometry_compatible": self.geometry_compatible,
                "direct_pose_rmsd_nm": self.direct_pose_rmsd_nm,
                "translation_nm": self.translation_nm,
                "rotation_angle_deg": self.rotation_angle_deg,
                "rotation_determinant": self.rotation_determinant,
                "mirror_fit_rmsd_nm": self.mirror_fit_rmsd_nm,
                "second_best_fit_rmsd_nm": self.second_best_fit_rmsd_nm,
            },
            "stereochemistry": {"status": self.stereochemistry, "detail": self.stereochemistry_detail},
            "pose_transfer": {
                "decision": self.pose_transfer,
                "threshold_nm": self.pose_transfer_threshold_nm,
                "reason": self.pose_transfer_reason,
                "hydrogens_to_transfer": self.hydrogens_to_transfer,
            },
        }


# ═══════════════════════════════════════════════════════════════════════════════
# Graph isomorphism (heavy atoms, element + degree labels, WL refinement)
# ═══════════════════════════════════════════════════════════════════════════════

def _refined_labels(g: HeavyGraph, rounds: int = 3) -> list[str]:
    labels = [f"{g.elements[i]}{len(g.adj[i])}" for i in range(g.n)]
    for _ in range(rounds):
        labels = [labels[i] + "(" + ",".join(sorted(labels[j] for j in g.adj[i])) + ")"
                  for i in range(g.n)]
        # compress to keep strings short and comparable across both graphs
        table = {lab: f"L{k}" for k, lab in enumerate(sorted(set(labels)))}
        labels = [table[lab] + ":" + str(len(lab)) for lab in labels]
    return labels


def heavy_isomorphisms(ref: HeavyGraph, pose: HeavyGraph,
                       limit: int = MAX_ISOMORPHISMS) -> tuple[list[dict[int, int]], bool]:
    """All element-preserving isomorphisms ref -> pose (up to ``limit``)."""
    if ref.n != pose.n or ref.n_bonds != pose.n_bonds:
        return [], False
    if Counter(ref.elements) != Counter(pose.elements):
        return [], False
    # Joint refinement so labels are comparable across graphs.
    joint = HeavyGraph(atom_index=[], elements=ref.elements + pose.elements, names=[],
                       adj=[set(a) for a in ref.adj] + [{j + ref.n for j in a} for a in pose.adj],
                       h_count=[])
    labels = _refined_labels(joint)
    lr, lp = labels[:ref.n], labels[ref.n:]
    if Counter(lr) != Counter(lp):
        return [], False
    rarity = Counter(lr)
    start = min(range(ref.n), key=lambda i: (rarity[lr[i]], i))
    order: list[int] = []
    seen = set()
    for root in [start] + list(range(ref.n)):
        if root in seen:
            continue
        q = deque([root]); seen.add(root)
        while q:
            u = q.popleft(); order.append(u)
            for nb in sorted(ref.adj[u], key=lambda x: (rarity[lr[x]], x)):
                if nb not in seen:
                    seen.add(nb); q.append(nb)
    by_label: dict[str, list[int]] = {}
    for v in range(pose.n):
        by_label.setdefault(lp[v], []).append(v)

    results: list[dict[int, int]] = []
    mapping: dict[int, int] = {}
    used: set[int] = set()
    truncated = False

    def extend(k: int) -> bool:
        nonlocal truncated
        if k == len(order):
            results.append(dict(mapping))
            if len(results) >= limit:
                truncated = True
                return True
            return False
        u = order[k]
        mapped_nbrs = [w for w in ref.adj[u] if w in mapping]
        for v in by_label.get(lr[u], []):
            if v in used:
                continue
            if any(mapping[w] not in pose.adj[v] for w in mapped_nbrs):
                continue
            if sum(1 for x in pose.adj[v] if x in used) != len(mapped_nbrs):
                continue
            mapping[u] = v; used.add(v)
            stop = extend(k + 1)
            del mapping[u]; used.discard(v)
            if stop:
                return True
        return False

    extend(0)
    return results, truncated


# ═══════════════════════════════════════════════════════════════════════════════
# Mapping + evidence
# ═══════════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class _Geometry:
    fit_rmsd: float
    direct_rmsd: float
    translation: float
    angle_deg: float
    det: float


def _geometry(mapping: dict[int, int], ref: HeavyGraph, pose: HeavyGraph) -> _Geometry:
    """Fit (after Kabsch) and direct (as-is) RMSD of the mapped heavy atoms."""
    idx = sorted(mapping)
    a = ref.coords[idx]
    b = pose.coords[[mapping[i] for i in idx]]
    _, R, fit = align(a, b)
    direct = float(np.sqrt(((a - b) ** 2).sum(1).mean()))
    translation = float(np.linalg.norm(b.mean(0) - a.mean(0)))
    angle = float(np.degrees(np.arccos(np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0))))
    return _Geometry(float(fit), direct, translation, angle, float(np.linalg.det(R)))


def _mirror_rmsd(mapping: dict[int, int], ref: HeavyGraph, pose: HeavyGraph) -> float:
    idx = sorted(mapping)
    a = ref.coords[idx] * np.array([1.0, 1.0, -1.0])
    b = pose.coords[[mapping[i] for i in idx]]
    return float(align(a, b)[2])


def _configuration(g: HeavyGraph, centre: int, nbrs: list[int]) -> int:
    v = g.coords[nbrs] - g.coords[centre]
    v = v / np.linalg.norm(v, axis=1)[:, None]
    vol = float(np.linalg.det(v))
    return 0 if abs(vol) < 0.2 else (1 if vol > 0 else -1)


def _stereochemistry(best: dict[int, int], isos: list[dict[int, int]], ref: HeavyGraph, pose: HeavyGraph,
                     truncated: bool, pose_has_hydrogens: bool) -> tuple[str, str]:
    """A heavy-atom isomorphism may exchange branches that differ only in hydrogens (vinyl/ethyl,
    CHO/CH2OH, NH3+/NH2): the opposite enantiomer then superposes closely on the pose.  The topology
    (hydrogens included) says which isomorphisms are real symmetries; the others assign different
    roles to the pose atoms, and only one role assignment can be the pose's.

    For every role assignment under which this geometry has another configuration than the pose,
    compare how well the pose's 1-2/1-3 distances — independent of configuration and of rigid
    motion — support it and the superposed one."""
    idx = sorted(best)
    moved, _, _ = align(ref.coords[idx], pose.coords[[best[i] for i in idx]])
    if float(np.linalg.norm(moved - pose.coords[[best[i] for i in idx]], axis=1).max()) > STEREO_FIT_TOLERANCE_NM:
        return "consistent", ""                    # never placed: the geometry gates already refuse it
    centres = [i for i in range(ref.n) if len(ref.adj[i]) >= 3 and (
        len(ref.adj[i]) + ref.h_count[i] == 4 or (ref.elements[i] in ("S", "P") and len(ref.adj[i]) == 3))]
    if not centres:
        return "consistent", ""
    if truncated:
        return "undetermined", "too many heavy-atom isomorphisms to exclude another configuration"

    def h_roles(m):                                # reference hydrogens each pose atom would carry
        return tuple(h for _, h in sorted((m[i], ref.h_count[i]) for i in m))
    classes: dict[tuple, list[dict[int, int]]] = {}
    for m in isos:
        classes.setdefault(h_roles(m), []).append(m)
    if len(classes) == 1:
        return "consistent", ""
    nbrs = {c: sorted(ref.adj[c])[:3] for c in centres}

    def same_configuration(m):
        for c in centres:
            r, p = _configuration(ref, c, nbrs[c]), _configuration(pose, m[c], [m[k] for k in nbrs[c]])
            if r and p and r != p:
                return False
        return True
    pairs = sorted({(min(i, j), max(i, j)) for c in range(ref.n) for i in ref.adj[c] for j in ref.adj[c] if i != j}
                   | {(min(i, j), max(i, j)) for i in range(ref.n) for j in ref.adj[i]})
    pi, pj = np.array(pairs).T
    dref = np.linalg.norm(ref.coords[pi] - ref.coords[pj], axis=1)

    def deviation(ms):
        return min(float(np.sqrt(((np.linalg.norm(pose.coords[[m[i] for i in pi]] - pose.coords[[m[j] for j in pj]],
                                                  axis=1) - dref) ** 2).mean())) for m in ms)
    own = h_roles(best)
    d_own, verdict, detail = deviation(classes[own]), "consistent", ""
    for roles, ms in sorted(classes.items()):
        if roles == own or any(same_configuration(m) for m in ms):
            continue
        if pose_has_hydrogens:                     # the pose says itself which atoms carry hydrogens
            seen = tuple(pose.h_count)
            if seen == own:
                continue
            if seen == roles:
                return "incompatible", "the pose's hydrogens assign its branches the other way round"
        d = deviation(ms)
        if d_own - d >= STEREO_REFUSE_MARGIN_NM and d_own >= 2 * d:
            return "incompatible", (f"opposite configuration: it superposes only by exchanging branches that differ in "
                                    f"hydrogens (1-2/1-3 distance deviation {d_own:.4f} nm, against {d:.4f} nm for the "
                                    "assignment that reveals the inversion)")
        if not (d - d_own >= STEREO_ACCEPT_MARGIN_NM and d >= 2 * d_own):
            verdict, detail = "undetermined", (
                f"branches that differ only in hydrogens cannot be told apart in the pose (1-2/1-3 distance deviation "
                f"{d_own:.4f} nm, {d:.4f} nm exchanged): either enantiomer may be meant")
    return verdict, detail


def _name_similarity(a: str, b: str) -> bool:
    a, b = a.upper(), b.upper()
    if not a or not b:
        return False
    short, long_ = sorted((a, b), key=len)
    it = iter(long_)
    return len(short) >= 3 and all(ch in it for ch in short)


def match_ligand(ref_graph: MolGraph, pose_graph: MolGraph, *,
                 ref_name: str = "", pose_name: str = "",
                 fit_threshold_nm: float = DEFAULT_FIT_THRESHOLD_NM,
                 pose_transfer_threshold_nm: float = DEFAULT_POSE_TRANSFER_THRESHOLD_NM,
                 allow_order_mapping: bool = False,
                 sources: Optional[list[str]] = None) -> MappingReport:
    sources = sources or []
    rh, ph = ref_graph.heavy_subgraph(), pose_graph.heavy_subgraph()
    rep = MappingReport(
        method="none", reference_heavy_atoms=rh.n, pose_heavy_atoms=ph.n,
        reference_hydrogens=ref_graph.hydrogen_count(), pose_hydrogens=pose_graph.hydrogen_count(),
        reference_connectivity=ref_graph.connectivity, pose_connectivity=pose_graph.connectivity,
        composition_reference=ref_graph.composition(), composition_pose=pose_graph.composition(),
        fit_threshold_nm=fit_threshold_nm, pose_transfer_threshold_nm=pose_transfer_threshold_nm,
    )
    ev: list[Evidence] = []

    def add(kind, detail, strength, contradiction=False, value=None):
        ev.append(Evidence(kind=kind, detail=detail, strength=strength,
                           contradiction=contradiction, sources=list(sources), value=value))

    comp_ok = rep.composition_reference == rep.composition_pose
    if comp_ok:
        add("heavy_composition", f"heavy elemental composition matches {rep.composition_reference}",
            Strength.MODERATE, value=rep.composition_reference)
    else:
        add("heavy_composition", f"heavy elemental composition differs: reference "
            f"{rep.composition_reference} vs pose {rep.composition_pose}", Strength.DECISIVE, True)
    if rh.n == ph.n:
        add("heavy_atom_count", f"heavy atom count {rh.n} == {ph.n}", Strength.MODERATE)
    else:
        add("heavy_atom_count", f"heavy atom count {rh.n} != {ph.n}", Strength.DECISIVE, True)
    if rep.pose_hydrogens and rep.pose_hydrogens != rep.reference_hydrogens:
        add("hydrogen_count", f"pose carries {rep.pose_hydrogens} H vs {rep.reference_hydrogens} in "
            "the parameterization (protonation/hydrogenation differs)", Strength.MODERATE, True)
    if pose_graph.element_source == "atom_name":
        add("pose_elements", "pose elements inferred from atom names (no element column)", Strength.WEAK)

    perceived = "perceived" in (ref_graph.connectivity, pose_graph.connectivity)
    uncertain = bool(pose_graph.uncertain_pairs or pose_graph.valence_violations or pose_graph.clashes
                     or ref_graph.valence_violations)
    if pose_graph.connectivity == "perceived":
        if uncertain:
            add("perceived_connectivity", f"perceived pose bonds are uncertain: "
                f"{len(pose_graph.uncertain_pairs)} grey-zone pair(s), "
                f"{len(pose_graph.valence_violations)} valence violation(s), "
                f"{len(pose_graph.clashes)} clash(es)", Strength.MODERATE, True)
        elif not ph.is_connected():
            add("perceived_connectivity", "perceived pose heavy-atom graph is disconnected",
                Strength.MODERATE, True)

    if comp_ok and rh.n == ph.n:
        isos, truncated = heavy_isomorphisms(rh, ph)
        rep.n_isomorphisms, rep.enumeration_truncated = len(isos), truncated
        if isos:
            rep.method = "graph_isomorphism"
            strength = (Strength.DECISIVE if not perceived else
                        Strength.STRONG if not uncertain else Strength.MODERATE)
            kind_txt = "explicit" if not perceived else "perceived"
            add("graph_isomorphism",
                f"heavy-atom graph isomorphism on {kind_txt} connectivity "
                f"({len(isos)} symmetry-equivalent mapping(s); unique modulo symmetry)",
                strength, value={"n_isomorphisms": len(isos), "truncated": truncated})
            if rh.coords is not None and ph.coords is not None:
                scored = sorted(((_geometry(m, rh, ph), tuple(sorted(m.items()))) for m in isos),
                                key=lambda t: (round(t[0].fit_rmsd, 6), round(t[0].direct_rmsd, 6), t[1]))
                best, key = scored[0]
                rep.mapping = {i: j for i, j in key}
                distinct = [g for g, _ in scored if abs(g.fit_rmsd - best.fit_rmsd) > 1e-6]
                rep.second_best_fit_rmsd_nm = round(distinct[0].fit_rmsd, 5) if distinct else None
                rep.mirror_fit_rmsd_nm = round(_mirror_rmsd(dict(key), rh, ph), 5)
                rep.stereochemistry, rep.stereochemistry_detail = _stereochemistry(
                    dict(key), isos, rh, ph, truncated,
                    pose_has_hydrogens=bool(rep.pose_hydrogens) and rep.pose_hydrogens == rep.reference_hydrogens)
            else:
                rep.mapping = dict(sorted(isos[0].items()))
        else:
            add("graph_isomorphism", "same heavy composition but the bond graphs are not isomorphic",
                Strength.MODERATE if (perceived and uncertain) else Strength.STRONG, True)

    if rep.method == "none" and comp_ok and rh.n == ph.n:
        _fallback_mappings(rep, rh, ph, allow_order_mapping, add)

    # ── geometry: fit vs direct, reported separately (never part of identity) ──
    if rep.mapping and rh.coords is not None and ph.coords is not None:
        g = _geometry(rep.mapping, rh, ph)
        rep.correspondence_fit_rmsd_nm = round(g.fit_rmsd, 5)
        rep.direct_pose_rmsd_nm = round(g.direct_rmsd, 5)
        rep.translation_nm = round(g.translation, 4)
        rep.rotation_angle_deg = round(g.angle_deg, 2)
        rep.rotation_determinant = round(g.det, 6)
        rep.geometry_compatible = g.fit_rmsd <= fit_threshold_nm
        if g.direct_rmsd <= pose_transfer_threshold_nm:
            rep.pose_transfer = "skip"
            rep.pose_transfer_reason = (f"direct (in-place) heavy-atom RMSD {g.direct_rmsd:.4f} nm <= "
                                        f"{pose_transfer_threshold_nm} nm: the parameterized geometry already "
                                        "occupies the pose")
        else:
            rep.pose_transfer = "required"
            rep.pose_transfer_reason = (f"direct heavy-atom RMSD {g.direct_rmsd:.4f} nm > "
                                        f"{pose_transfer_threshold_nm} nm (translation {g.translation:.3f} nm, "
                                        f"rotation {g.angle_deg:.1f} deg): the parameterized geometry is not "
                                        "in the pose frame")
        if rep.mirror_fit_rmsd_nm is not None and rep.mirror_fit_rmsd_nm + 0.05 < rep.correspondence_fit_rmsd_nm:
            add("stereochemistry", f"mirror image fits better ({rep.mirror_fit_rmsd_nm:.4f} nm) than the "
                "proper rotation — possible inverted stereocentre", Strength.STRONG, True)
    elif rep.mapping:
        rep.pose_transfer = "required"
        rep.pose_transfer_reason = ("no parameterized reference geometry available: pose transfer is "
                                    "required and needs one (reference .gro) in a later slice")
    # map heavy-subgraph indices back to molecule atom indices
    if rep.mapping:
        rep.mapping = {rh.atom_index[i]: ph.atom_index[j] for i, j in rep.mapping.items()}
    if ref_name and pose_name and _name_similarity(ref_name, pose_name):
        add("name_similarity", f"residue names {pose_name!r} / {ref_name!r} are similar "
            "(weak; names never decide identity)", Strength.WEAK)

    rep.hydrogens_to_transfer = rep.reference_hydrogens if rep.mapping else 0
    rep.classification = Classification.from_evidence("same_molecule", ev)
    if rep.method in ("element_fingerprint", "atom_order") and tier_rank(rep.classification.tier) > tier_rank(Tier.LOW):
        rep.classification.tier = Tier.LOW
    if rep.method == "atom_names_environment" and tier_rank(rep.classification.tier) > tier_rank(Tier.MEDIUM):
        rep.classification.tier = Tier.MEDIUM
    if rep.method == "none" and tier_rank(rep.classification.tier) > tier_rank(Tier.LOW):
        rep.classification.tier = Tier.LOW
    return rep


def _fallback_mappings(rep: MappingReport, rh: HeavyGraph, ph: HeavyGraph,
                       allow_order_mapping: bool, add) -> None:
    env_r = [(rh.elements[i], len(rh.adj[i])) for i in range(rh.n)]
    env_p = [(ph.elements[i], len(ph.adj[i])) for i in range(ph.n)]
    # 2. atom names + environment
    names_r, names_p = [n.upper() for n in rh.names], [n.upper() for n in ph.names]
    if len(set(names_r)) == rh.n and set(names_r) == set(names_p):
        pidx = {n: k for k, n in enumerate(names_p)}
        m = {i: pidx[n] for i, n in enumerate(names_r)}
        if all(env_r[i] == env_p[j] for i, j in m.items()):
            rep.method, rep.mapping = "atom_names_environment", m
            add("atom_names_environment", "unique atom names agree and every pair shares "
                "element + heavy degree", Strength.MODERATE)
            return
    # 3. element / geometry fingerprint (existing nearest-neighbour matcher)
    if rh.coords is not None and ph.coords is not None:
        from ligand.pose_rewriter import (
            MAX_GEOMETRIC_MATCH_DEVIATION_NM, match_atoms_nearest_neighbour,
        )
        try:
            order = match_atoms_nearest_neighbour(rh.elements, rh.coords, ph.elements, ph.coords)
        except ValueError:
            order = None
        if order is not None:
            dev = np.linalg.norm((rh.coords - rh.coords.mean(0)) - (ph.coords[order] - ph.coords[order].mean(0)), axis=1)
            if float(dev.max()) <= MAX_GEOMETRIC_MATCH_DEVIATION_NM:
                rep.method, rep.mapping = "element_fingerprint", {i: order[i] for i in range(rh.n)}
                add("element_fingerprint", f"centroid-aligned nearest-neighbour element match "
                    f"(max deviation {float(dev.max()):.3f} nm) — low confidence", Strength.WEAK)
                return
    # 4. atom order — explicit opt-in only; validated per position by element
    same_elements = rh.elements == ph.elements
    if allow_order_mapping and same_elements:
        rep.method, rep.mapping = "atom_order", {i: i for i in range(rh.n)}
        add("atom_order", "atom-order correspondence (element-validated per position) accepted by "
            "explicit --allow-order-mapping", Strength.WEAK)
    elif same_elements:
        add("atom_order", "atom order would be element-compatible but is not used without "
            "--allow-order-mapping", Strength.WEAK)
