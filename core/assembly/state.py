"""Resolution -> ``MolecularState`` (facets with evidence).

``UNKNOWN`` is never ``ABSENT``: when the evidence cannot establish a facet the
planner schedules a validation (or a decision), never a construction.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

from analysis.campaign.models import ComponentType
from analysis.campaign.structure.entities import LIGAND_MIN_HEAVY_ATOMS
from analysis.campaign.structure.residue_classes import classify_resname
from core.assembly.adapters.forcefield import atomtype_collisions
from core.assembly.adapters.topology import MoleculeType
from core.assembly.box import target_compliance as box_target_compliance
from core.assembly.classify import generic_name, moleculetype_kind, partition_solvent
from core.assembly.models import (
    ArtifactStatus, Classification, Evidence, Facet, FacetStatus, LigandState, MolecularState,
    Progress, StateComponent, Strength,
)
from core.assembly.resolve import Resolution
from core.assembly.topology_alignment import net_charge

S, A, I, U, NA = (FacetStatus.SATISFIED, FacetStatus.ABSENT, FacetStatus.INCONSISTENT,
                  FacetStatus.UNKNOWN, FacetStatus.NOT_APPLICABLE)

@dataclass
class TargetOptions:
    """Predicate parameters.  The defaults reproduce the S1 ``--dry-run`` flags; an
    ``AssemblyTarget`` maps onto this with ``None`` for anything it leaves
    unspecified (``None`` = that check is not performed / not assumed)."""
    ion_concentration_M: Optional[float] = 0.15
    box_padding_nm: Optional[float] = 1.0
    cutoff_nm: Optional[float] = 1.2
    neutral_tolerance_e: float = 0.5
    solvent_required: bool = True
    box_vectors_nm: Optional[tuple[float, float, float]] = None
    box_tolerance_nm: float = 1e-3
    box_mode: Optional[str] = None                   # explicit BoxTarget mode (None: legacy reasoning)
    box_normal_length_nm: Optional[float] = None
    box_normal_padding_nm: Optional[float] = None
    expected_forcefield: Optional[str] = None
    #: the target states ionic requirements (species / concentration): ions present
    #: with a neutral system are UNKNOWN until validated against that target
    ions_validation_required: bool = False
    #: explicit solvent / ion definition includes of the target (paths relative to the project
    #: root or the GROMACS library) and the bulk ion species
    water_include: Optional[str] = None
    ions_include: Optional[str] = None
    cation: Optional[str] = None
    anion: Optional[str] = None

    @classmethod
    def from_target(cls, target) -> "TargetOptions":
        return cls(ion_concentration_M=target.ions.concentration_M,
                   box_padding_nm=target.box.padding_nm if target.box.mode == "padding" else None,
                   cutoff_nm=target.box.cutoff_nm,
                   neutral_tolerance_e=target.ions.neutral_tolerance_e,
                   solvent_required=target.solvent.mode == "explicit",
                   box_vectors_nm=target.box.vectors_nm if target.box.mode == "fixed" else None,
                   box_tolerance_nm=target.box.tolerance_nm,
                   box_mode=target.box.mode,
                   box_normal_length_nm=target.box.normal_length_nm,
                   box_normal_padding_nm=target.box.normal_padding_nm,
                   expected_forcefield=target.forcefield,
                   ions_validation_required=target.ions.explicit,
                   water_include=target.solvent.water_include if target.solvent.mode == "explicit" else None,
                   ions_include=target.ions.include if target.solvent.mode == "explicit" else None,
                   cation=target.ions.cation, anion=target.ions.anion)


def _f(name, status, detail="", evidence=None) -> Facet:
    return Facet(name=name, status=status, detail=detail, evidence=evidence or [])


def _ev(kind, detail, strength=Strength.STRONG, sources=None) -> Evidence:
    return Evidence(kind=kind, detail=detail, strength=strength, sources=sources or [])


def _mt_lookup(res: Resolution) -> dict[str, MoleculeType]:
    out: dict[str, MoleculeType] = {}
    for _, mt in res.library:
        out.setdefault(mt.name, mt)
    topo = res.frontier_topology
    if topo is not None:
        for mt in topo.moleculetypes:
            out[mt.name] = mt
    return out


def _component_facet(res: Resolution, view, al, idx: list[int], covered: np.ndarray, F, name: str, kind,
                     label: str) -> None:
    """``<component>_topology``: is every atom of this component class described by a moleculetype?

    Component-agnostic (protein, membrane):

    * covered by the frontier master                       -> SATISFIED
    * the frontier master is partial (it describes other components): atoms not in it count
      as defined when existing first-class component definitions tile them -> SATISFIED
      (master_topology stays ABSENT: integrating them is ASSEMBLE_TOPOLOGY's job)
    * a master declares moleculetypes of this kind, yet the component is not (fully)
      covered -> INCONSISTENT: it claims the component; never regenerated over
    * otherwise partial -> INCONSISTENT, none -> ABSENT"""
    if not idx:
        F[name] = _f(name, NA, f"no {label}")
        return
    total = len(idx)
    cov = int(covered[idx].sum())
    if cov == total:
        F[name] = _f(name, S, f"all {total} {label} atoms covered by moleculetype definitions",
                     [_ev("topology_alignment", al.detail if al else "")])
        return
    claims = []
    for tid, t in sorted(res.topologies.items()):
        rec = res.record(tid)
        if not t.is_master or rec.status.value in ("duplicate", "simulation_product"):
            continue
        mine = [n for n, _ in t.molecules if t.moleculetype(n) is not None
                and moleculetype_kind(t.moleculetype(n)) == kind]
        if mine:
            claims.append(f"{rec.path} declares {mine[:4]}")
    if claims:
        F[name] = _f(name, I, f"{cov}/{total} {label} atoms covered, but " + "; ".join(claims[:3])
                     + f" — a master claims the {label} without reproducing it (never regenerated over)")
        return
    if al is not None and al.mode == "declared" and res.library:
        from core.assembly.topology_alignment import align_inferred
        inferred = align_inferred([mt for _, mt in res.library], view)
        comp_cov = covered.copy()
        for b in inferred.blocks:
            mt = next((m for _, m in res.library if m.name == b.moleculetype), None)
            if mt is not None and moleculetype_kind(mt) == kind:
                comp_cov[b.start:b.end] = True
        if int(comp_cov[idx].sum()) == total:
            F[name] = _f(name, S, f"all {total} {label} atoms covered: by component definitions not yet in "
                         f"the master ({sorted({b.moleculetype for b in inferred.blocks})[:6]})",
                         [_ev("topology_alignment", inferred.detail)])
            return
    if cov == 0:
        F[name] = _f(name, A, f"no moleculetype covers the {label} ({total} atoms)")
    else:
        F[name] = _f(name, I, f"{cov}/{total} {label} atoms covered")


def build_state(res: Resolution, target: Optional[TargetOptions] = None) -> MolecularState:
    target = target or TargetOptions()
    st = MolecularState(root=str(res.discovery.root), progress=Progress.EMPTY, frontier=res.frontier)
    st.warnings.extend(res.warnings)
    view, comp, al = res.frontier_view, res.frontier_comp, res.frontier_alignment
    if view is None or comp is None:
        for name in FACET_ORDER:
            st.facets[name] = _f(name, U, "no coordinate artifact")
        return st
    cid = res.frontier.coordinates
    mts = _mt_lookup(res)
    topo = res.frontier_topology

    # ── coverage per residue class ────────────────────────────────────────
    covered = np.zeros(view.n_atoms, bool)
    if al is not None:
        for b in al.blocks:
            covered[b.start:b.end] = True
    cls_atoms: dict[str, list[int]] = {}
    for r in view.residues():
        cls_atoms.setdefault(classify_resname(r.resname), []).extend(range(r.start, r.end))
    # refine the bulk/structural partition with the evidence the resolution holds: the topology
    # separates a structural water entry from the bulk one even when both are contiguous in the
    # coordinates and places ions inside solute moleculetypes; the verified SOLVATE lineage tells
    # which ions were already present before solvation
    blocks = [b for b in (al.blocks if al is not None else []) if b.moleculetype in mts]
    wblocks = [(b.start, b.end) for b in blocks if moleculetype_kind(mts[b.moleculetype]) == "water"]
    sblocks = [(b.start, b.end) for b in blocks if moleculetype_kind(mts[b.moleculetype]) not in ("water", "ions")]
    pre_ions, prov = presolvation_ions(res)
    sw, sw_prov = generated_structural_waters(res)
    partition_solvent(comp, view, wblocks or None, solute_blocks=sblocks, presolvation_ions=pre_ions,
                      provenance=prov, structural_water_resnums=sw, water_provenance=sw_prov)
    if comp.solvent_role_ambiguity:
        st.warnings.append(comp.solvent_role_ambiguity)

    def coverage(cls: str) -> tuple[int, int]:
        idx = cls_atoms.get(cls, [])
        return int(covered[idx].sum()) if idx else 0, len(idx)

    def kind_molecules(kind: str) -> int:
        if al is None:
            return 0
        return sum(b.matched_count for b in al.blocks
                   if b.moleculetype in mts and moleculetype_kind(mts[b.moleculetype]) == kind)

    # ── components ────────────────────────────────────────────────────────
    def add_component(cid_, kind, label, cls, segments=None):
        cov, total = coverage(cls)
        names = comp.resnames_by_class.get(cls, [])
        ev = [_ev("residue_class", f"{comp.residues_by_class.get(cls, 0)} {cls} residue(s) {names[:6]}",
                  Strength.MODERATE, [cid])]
        if total and cov == total:
            ev.append(_ev("topology_coverage", f"all {total} atoms covered by moleculetype definitions"))
        tmols = sorted({b.moleculetype for b in (al.blocks if al else [])
                        if any(covered[i] for i in cls_atoms.get(cls, [])[:1]) or
                        (b.moleculetype in mts and moleculetype_kind(mts[b.moleculetype]) == kind)})
        st.components.append(StateComponent(
            id=cid_, kind=kind, label=label, resnames=names,
            residue_count=comp.residues_by_class.get(cls, 0), atom_count=total, segments=segments,
            topology_molecules=[m for m in tmols if m in mts and moleculetype_kind(mts[m]) == kind],
            topology_covered=(cov == total) if total else None,
            classification=Classification.from_evidence(kind, ev)))

    if comp.residues_by_class.get("amino_acid"):
        segs = kind_molecules("protein") or (len(comp.chain_ids) or None)
        add_component("protein", "protein", "protein", "amino_acid", segs)
    if comp.residues_by_class.get("nucleotide"):
        add_component("nucleic_acid", "nucleic_acid", "nucleic acid", "nucleotide")
    if comp.residues_by_class.get("lipid"):
        add_component("membrane", "membrane", "membrane (" + ",".join(comp.resnames_by_class["lipid"]) + ")",
                      "lipid", kind_molecules("membrane") or None)
    structural_idx = {i for r in comp.structural for i in range(r.start, r.end)}

    def bulk_component(cid_, kind, label, cls, n):
        idx = [i for i in cls_atoms.get(cls, []) if i not in structural_idx]
        cov = int(covered[idx].sum()) if idx else 0
        st.components.append(StateComponent(
            id=cid_, kind=kind, label=label, resnames=sorted({view.resname[i] for i in idx}),
            residue_count=n, atom_count=len(idx), segments=n, topology_covered=(cov == len(idx)) if idx else None,
            topology_molecules=sorted({b.moleculetype for b in (al.blocks if al else [])
                                       if b.moleculetype in mts and moleculetype_kind(mts[b.moleculetype]) == kind
                                       and b.start not in structural_idx}),
            classification=Classification.from_evidence(kind, [_ev(
                "solvent_partition", f"{n} bulk {cls} residue(s); {comp.partition_basis}", Strength.MODERATE, [cid])])))

    if comp.water_molecules:
        bulk_component("water", "water", "water (bulk solvent)", "water", comp.water_molecules)
    if comp.ions:
        bulk_component("ions", "ions", "ions " + ", ".join(f"{k}:{v}" for k, v in sorted(comp.bulk_ion_counts.items())),
                       "ion", comp.ions)
    for sr in comp.structural:
        kind = "structural_ion" if sr.cls == "ion" else "structural_water"
        coord = _coordination(view, sr, structural_idx)
        cov_ = bool(covered[sr.start:sr.end].all())
        blk = al.block_for_atom(sr.start) if al is not None else None
        st.components.append(StateComponent(
            id=f"{kind}:{sr.resname}{sr.resnum}{(':' + sr.chain) if sr.chain else ''}:{sr.start + 1}", kind=kind,
            label=f"structural {sr.cls} {sr.resname} {sr.resnum}", resnames=[sr.resname], residue_count=1,
            atom_count=sr.end - sr.start, topology_covered=cov_,
            topology_molecules=[blk.moleculetype] if (blk is not None and cov_) else [],
            classification=Classification.from_evidence(kind, [
                _ev("solvent_partition", comp.partition_basis, Strength.STRONG, [cid]),
                _ev("coordination", coord, Strength.MODERATE, [cid])])))

    # ── ligands ───────────────────────────────────────────────────────────
    in_place: dict[str, Evidence] = {}
    for lr in res.ligands:
        sm = lr.molecule
        lid = f"ligand:{sm.resname}{sm.resnum}"
        rep = lr.reports.get(lr.accepted) if lr.accepted else None
        coverage = "none" if not lr.covered else "master" if res.frontier.topology is not None else "inferred"
        st.ligands.append(LigandState(
            component_id=lid, residue_name=sm.resname, residue_number=sm.resnum, atom_count=sm.n_atoms,
            heavy_atoms=sm.heavy_atoms, hydrogens=sm.hydrogens,
            pose_kind="parameterized_geometry" if lr.covered or _complete_geometry(lr, view) else "coordinates_only",
            topology_covered=lr.covered, parameterization=lr.accepted,
            parameterization_molecule=lr.covering_moleculetype or (lr.accepted_moleculetype.name
                                                                   if lr.accepted_moleculetype else None),
            topology_coverage=coverage,
            preparation_required=coverage == "inferred" and _definition_needs_preparation(
                res, lr.covering_moleculetype)))
        st.components.append(StateComponent(
            id=lid, kind=sm.kind, label=f"{sm.kind} {sm.resname} {sm.resnum}", resnames=[sm.resname],
            residue_count=1, atom_count=sm.n_atoms, heavy_atom_count=sm.heavy_atoms,
            hydrogen_count=sm.hydrogens, topology_covered=lr.covered,
            topology_molecules=[lr.covering_moleculetype] if lr.covering_moleculetype else [],
            classification=Classification.from_evidence(sm.kind, [_ev(
                "non_polymer_entity", f"unknown-class residue with {sm.heavy_atoms} heavy atoms "
                + ("(>= ligand screening threshold)" if sm.heavy_atoms >= LIGAND_MIN_HEAVY_ATOMS else
                   "(below the ligand screening threshold; requested by target.ligand.moleculetype_name)"), Strength.MODERATE, [cid])])))
        if rep is not None and rep.pose_transfer == "skip":
            in_place[lid] = _ev("geometry_in_pose_frame", rep.pose_transfer_reason, Strength.STRONG, [cid])

    # ── facets ────────────────────────────────────────────────────────────
    F = st.facets

    _component_facet(res, view, al, cls_atoms.get("amino_acid", []), covered, F, "protein_topology", "protein",
                     "protein")
    _component_facet(res, view, al, cls_atoms.get("lipid", []), covered, F, "membrane_topology",
                     ComponentType.MEMBRANE, "membrane")
    _structural_facet(res, view, comp, covered, target, F)

    ligs = res.ligands
    if not ligs:
        for n in ("ligand_parameterization", "ligand_topology_normalized", "ligand_parameterized_pose",
                  "ligand_pose_geometry"):
            F[n] = _f(n, NA, "no ligand in the frontier")
    else:
        statuses, notes = [], []
        for lr in ligs:
            tag = f"{lr.molecule.resname} {lr.molecule.resnum}"
            if lr.covered:
                statuses.append(S); notes.append(f"{tag}: covered by moleculetype {lr.covering_moleculetype}")
            elif lr.accepted:
                rep = lr.reports[lr.accepted]
                statuses.append(S); notes.append(f"{tag}: {lr.accepted_moleculetype.name} "
                                                 f"[{rep.method}, {rep.classification.tier.value}]")
            elif lr.decision:
                d = res.decision(lr.decision)
                if d and d.resolved_key == "none":
                    statuses.append(A); notes.append(f"{tag}: user rejected available parameterizations")
                else:
                    statuses.append(U); notes.append(f"{tag}: decision {lr.decision} pending")
            else:
                statuses.append(A); notes.append(f"{tag}: no compatible parameterization found")
        agg = A if A in statuses else U if U in statuses else S
        F["ligand_parameterization"] = _f("ligand_parameterization", agg, "; ".join(notes))

        norm, nnotes = [], []
        for lr in ligs:
            tag = f"{lr.molecule.resname} {lr.molecule.resnum}"
            if lr.covered:
                norm.append(S); nnotes.append(f"{tag}: integrated")
            elif lr.accepted_moleculetype is not None:
                t = res.topologies[lr.accepted_artifact]
                issues = []
                if t.inline_atomtypes:
                    issues.append(f"inline [ atomtypes ] ({len(t.inline_atomtypes)}) in the molecule file")
                if generic_name(lr.accepted_moleculetype.name):
                    issues.append(f"generic moleculetype name {lr.accepted_moleculetype.name!r}")
                norm.append(A if issues else S)
                nnotes.append(f"{tag}: " + ("; ".join(issues) if issues else "already normalized"))
            else:
                norm.append(U); nnotes.append(f"{tag}: parameterization unresolved")
        F["ligand_topology_normalized"] = _f("ligand_topology_normalized",
                                             A if A in norm else U if U in norm else S, "; ".join(nnotes))

        pose, ppose, gnotes, pnotes = [], [], [], []
        for lr in ligs:
            lid = f"ligand:{lr.molecule.resname}{lr.molecule.resnum}"
            if lr.covered:
                pose.append(S); ppose.append(S)
                gnotes.append(f"{lid}: full parameterized geometry in the frontier")
                pnotes.append(f"{lid}: integrated")
                continue
            if _complete_geometry(lr, view):
                # the frontier already holds the full parameterized atom sequence (e.g. placed by
                # place_ligand); the pose IS these coordinates — only topology integration is pending
                pose.append(S); ppose.append(S)
                gnotes.append(f"{lid}: complete parameterized geometry ({lr.molecule.n_atoms} atoms) in the "
                              "frontier; topology integration pending")
                pnotes.append(f"{lid}: pose defined by the frontier coordinates")
                continue
            pose.append(A)
            gnotes.append(f"{lid}: coordinate-only pose ({lr.molecule.n_atoms} atoms, "
                          f"{lr.molecule.hydrogens} H)")
            if lid in in_place:
                ppose.append(S); pnotes.append(in_place[lid].detail)
            elif lr.accepted:
                ppose.append(A); pnotes.append(f"{lid}: {lr.reports[lr.accepted].pose_transfer_reason}")
            else:
                ppose.append(A); pnotes.append(f"{lid}: no parameterization to transfer onto")
        F["ligand_pose_geometry"] = _f("ligand_pose_geometry", A if A in pose else S, "; ".join(gnotes))
        F["ligand_parameterized_pose"] = _f("ligand_parameterized_pose", A if A in ppose else S,
                                            "; ".join(pnotes), list(in_place.values()))

    _atomtype_facet(res, st)

    # master topology / sync / validation
    lacking = [m for _, m in _missing_definitions(res, topo, comp, target)] if topo is not None else []
    if topo is not None and al is not None and al.mode == "declared" and not al.uncovered and lacking:
        # the master reproduces the coordinates but cannot describe what the target adds next:
        # extending it with the target's explicit includes is ASSEMBLE_TOPOLOGY's job
        F["master_topology"] = _f("master_topology", A, f"{res.record(res.frontier.topology).path} covers every "
                                  "frontier residue but lacks the target's " + "; ".join(lacking))
        F["topology_synchronized"] = _f("topology_synchronized", S if al.consistent else I,
                                        "[ molecules ] reproduces the coordinates" if al.consistent else "count drift")
        F["topology_validated"] = _f("topology_validated", A, "master incomplete for the target: " + "; ".join(lacking))
    elif topo is not None and al is not None and al.mode == "declared" and not al.uncovered:
        F["master_topology"] = _f("master_topology", S, f"{res.record(res.frontier.topology).path} covers "
                                  "every frontier residue", [_ev("topology_alignment", al.detail)])
        if al.consistent:
            F["topology_synchronized"] = _f("topology_synchronized", S, "[ molecules ] reproduces the coordinates")
        else:
            F["topology_synchronized"] = _f("topology_synchronized", I, "count drift: " + ", ".join(
                f"{d['moleculetype']} declared {d['declared']} vs observed {d['observed']}"
                for d in al.count_discrepancies))
        problems = []
        if topo.missing_includes:
            problems.append(f"unresolved #include {topo.missing_includes}")
        undefined = sorted({a.atype for n, _ in topo.molecules if topo.moleculetype(n)
                            for a in topo.moleculetype(n).atoms if a.atype not in topo.atomtypes})
        if undefined:
            problems.append(f"undefined atomtypes {undefined[:8]}")
        conflicts = [r for r in topo.atomtype_redefinitions]
        if conflicts:
            problems.append(f"conflicting atomtype redefinitions {[c['name'] for c in conflicts][:8]}")
        F["topology_validated"] = _f("topology_validated", I if problems else S,
                                     "; ".join(problems) or "includes resolve, every atomtype defined, "
                                     "no conflicting redefinitions")
    else:
        why = ("no master topology" if topo is None else
               f"master topology leaves {len(al.uncovered)} residue(s) uncovered")
        F["master_topology"] = _f("master_topology", A, why)
        F["topology_synchronized"] = _f("topology_synchronized", A, why)
        F["topology_validated"] = _f("topology_validated", A, why)

    _box_facet(view, comp, target, F)

    if not target.solvent_required:
        F["solvent"] = _f("solvent", NA if not comp.water_molecules else S,
                          "explicit solvent not required by the assembly target"
                          + (f" ({comp.water_molecules} water molecules present)" if comp.water_molecules else ""))
    elif comp.water_molecules:
        F["solvent"] = _f("solvent", S, f"{comp.water_molecules} water molecules"
                          + (f" — {comp.solvent_role_ambiguity}" if comp.solvent_role_ambiguity else ""))
    else:
        F["solvent"] = _f("solvent", A, "no water molecules in the frontier")

    if not comp.residues_by_class.get("lipid"):
        F["membrane_core_water"] = _f("membrane_core_water", NA, "no membrane")
    elif not target.solvent_required and not comp.water_molecules:
        F["membrane_core_water"] = _f("membrane_core_water", NA, "no explicit solvent required")
    elif not comp.water_molecules:
        F["membrane_core_water"] = _f("membrane_core_water", S, "no solvent present, hence no water in the "
                                      "membrane core (vacuously satisfied; solvation will invalidate this)")
    else:
        F["membrane_core_water"] = _f("membrane_core_water", U, "solvated membrane system: core water not "
                                      "yet classified (core/exterior fast path)")

    q = None
    if topo is not None and al is not None and al.consistent:
        q = net_charge(topo, al.blocks)
    st.net_charge = None if q is None else round(q, 4)
    F["ions"] = _ions_facet(comp, comp.ions, q, target)
    if comp.unresolved_ions:
        alt = _ions_facet(comp, comp.ions - len(comp.unresolved_ions), q, target)
        if alt.status != F["ions"].status:
            # the role decides whether ions are added: say so, and keep the non-mutating reading
            tags = ", ".join(f"{r.resname}{r.resnum}" for r in comp.unresolved_ions[:8]) + (
                " ..." if len(comp.unresolved_ions) > 8 else "")
            what = {A: "ADD_IONS would run (a second ionization)", I: "the ion state would be inconsistent",
                    U: "VALIDATE_ION_STATE would check it", S: "it would be satisfied"}.get(alt.status, alt.status.value)
            msg = (f"ion role ambiguous: {len(comp.unresolved_ions)} ion(s) listed before the bulk solvent ({tags}) "
                   "have no role evidence (assembly provenance, solute moleculetype); counted as bulk electrolyte "
                   f"(ions {F['ions'].status.value}); as structural ions {what}")
            F["ions"] = _f("ions", F["ions"].status, F["ions"].detail + f" — {msg}", F["ions"].evidence)
            st.warnings.append(msg)

    sim = res.simulation_evidence
    if sim:
        F["preflight"] = _f("preflight", S, "grompp output was executed by mdrun on this exact system", sim)
    else:
        F["preflight"] = _f("preflight", U, "grompp preflight not yet run")

    # ── forcefield / progress ─────────────────────────────────────────────
    if topo is not None and topo.forcefield_dirs:
        st.forcefield = Path(topo.forcefield_dirs[0]).name
    elif len(res.forcefields) == 1:
        st.forcefield = next(iter(res.forcefields.values())).path.name
    if target.expected_forcefield and st.forcefield and target.expected_forcefield != st.forcefield:
        st.warnings.append(f"assembly target expects force field {target.expected_forcefield!r}; "
                           f"the frontier uses {st.forcefield!r}")
    if sim:
        st.progress = Progress.SIMULATION_STARTED
        st.progress_evidence = sim
    elif comp.level == 3:
        st.progress = Progress.IONIZED
    elif comp.level == 2:
        st.progress = Progress.SOLVATED
    elif comp.level == 1:
        st.progress = (Progress.ASSEMBLED if F["master_topology"].status == S
                       and F["ligand_pose_geometry"].status in (S, NA) else Progress.PARTIALLY_ASSEMBLED)
    else:
        st.progress = Progress.INPUTS
    st.facets = {k: F[k] for k in FACET_ORDER if k in F}
    return st


def _ions_facet(comp, n_ions: int, q, target: TargetOptions) -> Facet:
    """The ``ions`` facet for ``n_ions`` bulk ions (structural ions never count; their charge is in q)."""
    conc = ("unspecified" if target.ion_concentration_M is None else f"{target.ion_concentration_M} M")
    if not target.solvent_required and not comp.water_molecules:
        return _f("ions", NA, "no explicit solvent required by the assembly target")
    if not comp.water_molecules:
        return _f("ions", A, "unsolvated system")
    if q is None:
        return _f("ions", U if n_ions else A, "net charge unknown (no consistent topology)")
    if n_ions and target.ions_validation_required:
        # an explicit ion target decides conformance (integral balance, residue, species,
        # concentration) — never a charge threshold
        return _f("ions", U, f"{n_ions} ions, net charge {q:+.4f} e; conformance to the assembly "
                  "target (neutralization, species, concentration) not yet validated")
    if abs(q) <= target.neutral_tolerance_e and (n_ions or target.ion_concentration_M == 0):
        return _f("ions", S, f"net charge {q:+.4f} e with {n_ions} ions"
                  + (" (non-integral residue reported, never altered)" if abs(q - round(q)) > 1e-3 else ""))
    if n_ions:
        return _f("ions", I, f"ions present but net charge {q:+.4f} e")
    return _f("ions", A, f"no ions; net charge {q:+.4f} e; target concentration {conc}")


def _frontier_ancestor_edges(res: Resolution, operation: str) -> list:
    """Verified, succeeded provenance-sidecar edges of ``operation`` whose output coordinates are the
    frontier coordinates or one of their verified lineage ancestors."""
    from core.assembly.resolve import _sha
    lin, cid = res.options.lineage, res.frontier.coordinates
    if lin is None or not cid:
        return []
    fsha = _sha(res, cid)
    out = []
    for e in sorted(lin.verified, key=lambda x: x.origin):
        if e.operation != operation or e.source != "sidecar" or e.status != "succeeded":
            continue
        sha = next((sh for role, _, sh in e.outputs if role == "output_coordinates"), None)
        if sha is not None and (sha == fsha or lin.path_between(sha, fsha)):
            out.append(e)
    return out


def generated_structural_waters(res: Resolution) -> tuple[Optional[list[int]], str]:
    """Output residue numbers of the structural waters pdb2gmx processed (verified
    GENERATE_PROTEIN_TOPOLOGY sidecar of a frontier ancestor), with the evidence."""
    import json
    for e in _frontier_ancestor_edges(res, "generate_protein_topology"):
        try:
            sidecar = Path(res.discovery.root) / e.origin                  # origin is project-relative
            waters = json.loads(sidecar.read_text()).get("result", {}).get("structural_waters") or {}
        except (OSError, ValueError):
            continue
        if waters and dict(e.checks).get("structural_waters_preserved"):
            return sorted(int(v) for v in waters.values()), f"verified GENERATE_PROTEIN_TOPOLOGY provenance ({Path(e.origin).name})"
    return None, ""


def presolvation_ions(res: Resolution) -> tuple[Optional[list[str]], str]:
    """Ion residue names (in order) of the unsolvated input of the verified SOLVATE edge the
    frontier coordinates descend from, with the evidence; (None, why) without such provenance.

    Only a succeeded provenance sidecar whose ``input_atoms_preserved`` postcheck passed counts,
    and its input coordinates must be a discovered artifact: every ion it holds was there before
    the assembly solvated the system (SOLVATE never runs on a solvated frontier)."""
    from core.assembly.resolve import _sha
    by_sha = {_sha(res, a): a for a in res.views}
    for e in _frontier_ancestor_edges(res, "solvate"):
        inp = next((sh for role, sh in e.inputs if role == "input_coordinates"), None)
        if inp is None or not dict(e.checks).get("input_atoms_preserved"):
            continue
        aid = by_sha.get(inp)
        if aid is None or aid not in res.views:
            return None, "the verified SOLVATE input coordinates are not available"
        seq = [r.resname for r in res.views[aid].residues() if classify_resname(r.resname) == "ion"]
        return seq, f"verified SOLVATE lineage: {res.record(aid).path} held ions {seq} before solvation"
    return None, "no verified SOLVATE lineage leads to the frontier"


def _coordination(view, sr, structural_idx: set, cutoff_nm: float = 0.30) -> str:
    """Evidence only: solute N/O/S atoms and structural/bulk water oxygens within ``cutoff_nm``."""
    from utils.atom_names import is_heavy_atom_name
    c = view.coords[sr.start]
    d = np.linalg.norm(view.coords - c, axis=1)
    near = [i for i in np.nonzero(d < cutoff_nm)[0] if not (sr.start <= i < sr.end)
            and is_heavy_atom_name(view.atomname[i]) and view.atomname[i][:1] in "NOS"]
    solute = [f"{view.resname[i]}{view.resnum[i]}:{view.atomname[i]} {d[i]:.3f}" for i in near
              if classify_resname(view.resname[i]) not in ("water", "ion")]
    water = [f"{view.resname[i]}{view.resnum[i]}:{view.atomname[i]} {d[i]:.3f}" for i in near
             if classify_resname(view.resname[i]) == "water"]
    return (f"within {cutoff_nm} nm: {len(solute)} solute N/O/S {solute[:8]}; {len(water)} water O {water[:6]}")


def _target_definitions(res: Resolution, target: TargetOptions) -> list[MoleculeType]:
    """Moleculetypes of the target's explicit water / ion includes (root-relative, else library)."""
    from core.assembly.adapters.topology import parse_topology
    out: list[MoleculeType] = []
    root, data = Path(res.discovery.root), res.options.data_dir
    for spec in (target.ions_include, target.water_include):
        if not spec:
            continue
        for base in (root, data):
            if base is not None and (Path(base) / spec).is_file():
                out += parse_topology(Path(base) / spec, project_root=root, data_dir=data).moleculetypes
                break
    return out


def _structural_facet(res: Resolution, view, comp, covered: np.ndarray, target: TargetOptions, F) -> None:
    """``structural_topology``: every structural (solute) ion / water residue is described by the
    frontier master, or a moleculetype whose atom sequence is exactly the residue's exists (project
    topologies, the master's includes, the target's explicit includes), or — water only — its
    hydrogens will be built by protein topology generation with the target's water model.
    Otherwise ABSENT, and nothing may establish it automatically: planning blocks instead of
    reporting ready."""
    sr = comp.structural
    if not sr:
        F["structural_topology"] = _f("structural_topology", NA, "no structural water or ion")
        return
    defs = [mt for _, mt in res.library] + _target_definitions(res, target)
    pdb_frontier = str(res.record(res.frontier.coordinates).path).lower().endswith((".pdb", ".ent"))
    ok, missing = [], []
    for r in sr:
        tag = f"{r.cls} {r.resname} {r.resnum}{(' chain ' + r.chain) if r.chain else ''} (atoms {r.start + 1}-{r.end})"
        if covered[r.start:r.end].all():
            ok.append(f"{tag}: in the master")
            continue
        seq = [(view.resname[i][:5], view.atomname[i][:5]) for i in range(r.start, r.end)]
        hit = next((mt for mt in defs if mt.n_atoms == len(seq)
                    and [(a.resname[:5], a.name[:5]) for a in mt.atoms] == seq), None)
        if hit is not None:
            ok.append(f"{tag}: moleculetype {hit.name} ({Path(hit.source).name})")
        elif r.cls == "water" and pdb_frontier and target.water_include:
            ok.append(f"{tag}: hydrogens from {target.water_include} via protein topology generation")
        else:
            missing.append(tag)
    if missing:
        F["structural_topology"] = _f("structural_topology", A, f"no moleculetype definition describes structural "
                                      f"{missing[:6]} (project topologies, the master's includes, the target's "
                                      "ions.include / solvent.water_include); nothing is guessed — provide one")
    else:
        F["structural_topology"] = _f("structural_topology", S, "; ".join(ok[:8]) + (" ..." if len(ok) > 8 else ""))


def _missing_definitions(res: Resolution, topo, comp, target: TargetOptions) -> list[tuple[str, str]]:
    """(target field, explanation) for each explicit target include a (complete) master still
    lacks: the water model before solvation, the bulk ion species before ionization."""
    out = []
    kinds = {mt.name: moleculetype_kind(mt) for mt in topo.moleculetypes}
    if target.solvent_required and target.water_include and not comp.water_molecules \
            and "water" not in kinds.values():
        out.append(("solvent.water_include", f"water model (solvent.water_include {target.water_include!r}: no "
                    "water moleculetype defined)"))
    undefined = [x for x in (target.cation, target.anion) if x and x not in kinds]
    if target.solvent_required and target.ions_include and not comp.ions and undefined:
        out.append(("ions.include", f"ion definitions (ions.include {target.ions_include!r}: {undefined} undefined)"))
    return out


def _definition_needs_preparation(res: Resolution, name: Optional[str]) -> bool:
    """Whether a ligand definition named ``name`` must be normalized before a master may include
    it: a defining file with inline [ atomtypes ], or a generic moleculetype name."""
    if not name:
        return False
    if generic_name(name):
        return True
    return any(name == mt.name and aid in res.topologies and res.topologies[aid].inline_atomtypes
               for aid, mt in res.library)


def _complete_geometry(lr, view) -> bool:
    """The frontier residue carries exactly the accepted moleculetype's atom sequence."""
    mt = lr.accepted_moleculetype
    sm = lr.molecule
    if mt is None or not lr.accepted or sm.n_atoms != mt.n_atoms:
        return False
    return [n[:5] for n in view.atomname[sm.start:sm.end]] == [a.name[:5] for a in mt.atoms]


def _atomtype_facet(res: Resolution, st: MolecularState) -> None:
    F = st.facets
    pending = [lr for lr in res.ligands if not lr.covered and lr.accepted_artifact]
    topo = res.frontier_topology
    if not pending:
        if res.ligands and all(lr.covered for lr in res.ligands) and topo is not None:
            bad = topo.atomtype_redefinitions
            F["atomtype_namespace"] = _f("atomtype_namespace", I if bad else S,
                                         f"conflicting redefinitions {[b['name'] for b in bad]}" if bad
                                         else "integrated ligand atomtypes resolve without conflicts")
        elif res.ligands and any(not lr.covered for lr in res.ligands):
            F["atomtype_namespace"] = _f("atomtype_namespace", U, "ligand parameterization unresolved")
        else:
            F["atomtype_namespace"] = _f("atomtype_namespace", NA, "no ligand parameterization to integrate")
        return
    # reference atomtypes: the force field the system already uses
    from core.assembly.resolve import system_forcefield
    if topo is not None:
        ref, src = topo.atomtypes, res.record(res.frontier.topology).path
    else:
        _, ref, src = system_forcefield(res)
        if ref is None:
            F["atomtype_namespace"] = _f("atomtype_namespace", U, src)
            return
    collisions, benign, notes, ev = [], [], [], []
    for lr in pending:
        t = res.topologies[lr.accepted_artifact]
        own = {k: v for k, v in t.atomtypes.items()}
        comp = res.companions.get(lr.accepted_artifact)           # proven by provenance, not by name
        if comp is not None and comp in res.topologies:
            own.update(res.topologies[comp].atomtypes)
        elif not t.inline_atomtypes:
            used = {a.atype for a in lr.accepted_moleculetype.atoms} if lr.accepted_moleculetype else set()
            if used - set(ref):
                F["atomtype_namespace"] = _f("atomtype_namespace", U, f"{lr.accepted_moleculetype.name}: atomtypes "
                                             "are defined in no file this state can attribute to the component")
                return
        c, b = atomtype_collisions(own, ref)
        collisions += c; benign += b
        if c:
            notes.append(f"{lr.accepted_moleculetype.name}: {len(c)} atomtype name(s) collide with {src} "
                         f"(e.g. {c[0]['atomtype']}) — deterministic namespace needed "
                         f"({lr.accepted_moleculetype.name}_{c[0]['atomtype']})")
            ev.append(Evidence(kind="atomtype_collision", detail=notes[-1], strength=Strength.DECISIVE,
                               value=[x["atomtype"] for x in c]))
    if collisions:
        F["atomtype_namespace"] = _f("atomtype_namespace", A, "; ".join(notes), ev)
    else:
        F["atomtype_namespace"] = _f("atomtype_namespace", S, f"no collisions with {src}"
                                     + (f" ({len(benign)} identical duplicates)" if benign else ""))


def _box_facet(view, comp, target: TargetOptions, F) -> None:
    L = view.box_lengths()
    if L is None or (L <= 0).any():
        F["box_valid"] = _f("box_valid", A, "no simulation box")
        return
    if len(view.box) == 9 and any(abs(x) > 1e-6 for x in view.box[3:]):
        note = " (triclinic: diagonal checked)"
    else:
        note = ""
    mode = target.box_mode or ("fixed" if target.box_vectors_nm is not None else None)
    ok, why = box_target_compliance(view, L, mode, target.box_tolerance_nm, vectors=target.box_vectors_nm,
                                    normal_length=target.box_normal_length_nm,
                                    normal_padding=target.box_normal_padding_nm)
    if ok is False:
        # explicit target non-compliance (a reproducibility constraint), not generic invalidity
        F["box_valid"] = _f("box_valid", I, f"target non-compliant — {why}{note}")
        return
    if target.cutoff_nm is not None and L.min() < 2 * target.cutoff_nm:
        F["box_valid"] = _f("box_valid", I, f"smallest box vector {L.min():.3f} nm < 2 x cutoff "
                            f"({2 * target.cutoff_nm} nm){note}")
        return
    xyz = view.coords
    lo, hi = xyz.min(0), xyz.max(0)
    if comp.water_molecules:
        outside = int(((xyz < -0.5) | (xyz > L + 0.5)).any(1).sum())
        if outside > 0.01 * view.n_atoms:
            F["box_valid"] = _f("box_valid", U, f"{outside} atoms lie > 0.5 nm outside the box{note}")
        else:
            F["box_valid"] = _f("box_valid", S, f"box {L.round(3).tolist()} nm{note}")
        return
    # unsolvated: the box must leave room for solvent around the solute
    axes = [0, 1, 2]
    lipid_idx = [i for r in view.residues() if classify_resname(r.resname) == "lipid" for i in range(r.start, r.end)]
    if lipid_idx:
        lext = xyz[lipid_idx].max(0) - xyz[lipid_idx].min(0)
        normal = int(np.argmin(lext / L))
        axes = [normal]
        note += f" (membrane normal axis {'xyz'[normal]}; lateral axes periodic)"
    pad = target.box_padding_nm
    short = [] if pad is None else [
        f"{'xyz'[a]}: extent {hi[a] - lo[a]:.2f} + 2x{pad} > {L[a]:.2f}"
        for a in axes if (hi[a] - lo[a]) + 2 * pad > L[a] + 1e-6]
    outside = [f"{'xyz'[a]}: [{lo[a]:.2f}, {hi[a]:.2f}] not within [0, {L[a]:.2f}]"
               for a in axes if lo[a] < -1e-3 or hi[a] > L[a] + 1e-3]
    if short or outside:
        F["box_valid"] = _f("box_valid", I, "; ".join(short + outside) + note)
    else:
        F["box_valid"] = _f("box_valid", S, f"box {L.round(3).tolist()} nm " + (
            f"leaves >= {pad} nm solvent padding" if pad is not None else
            "preserved (solute inside the box; no padding requirement in the target)") + note)


FACET_ORDER = [
    "protein_topology", "membrane_topology", "structural_topology", "ligand_parameterization", "ligand_topology_normalized",
    "ligand_parameterized_pose", "ligand_pose_geometry", "atomtype_namespace", "master_topology",
    "topology_synchronized", "topology_validated", "box_valid", "solvent", "membrane_core_water",
    "ions", "preflight",
]
