"""``add_ions`` — replace solvent by ions with explicit seed and semantic group.

* The solvent group is resolved semantically: the topology's water
  ``[ molecules ]`` block, aligned to the coordinates by the S1 rule, gives an
  exact atom range written to a private one-group index file (selection ``0``).
  No installation-specific group number is ever used.
* ``seed`` is required (see ``IonRequest``); the primitive never invents one.
* The ionization run input keeps the protocol's electrostatics (caller MDP
  verbatim, or the default PME protocol); it is never weakened to dodge a
  warning.  grompp warnings follow a semantic policy: ``-maxwarn`` equals the
  number of *expected* warnings (a charged system under Ewald-family
  electrostatics must emit exactly the "net charge before ionization"
  warning), every observed warning is parsed and classified, and any
  unexpected or missing warning fails the operation.  Full warning texts are
  kept in the result and provenance.
* Neutralization counterions and concentration salt pairs are reported
  separately; rounded partial-charge residuals are reported, never altered.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from core.assembly.classify import moleculetype_kind
from core.assembly.topology_alignment import net_charge
from core.gromacs import checks as C
from core.gromacs.commands import (
    DEFAULT_IONS_MDP, GENION_NDX, IN_GRO, IONS_MDP, IONS_TPR, OUT_GRO, TOPOL, genion_args, grompp_args, index_file,
    parse_mdp, with_include_path,
)
from core.gromacs.models import (
    AddIonsResult, Check, GmxInvocation, GromppWarningPolicy, IonRequest, OpStatus, Violation,
)
from core.gromacs.runner import gmx_available, gmx_version
from core.gromacs.solvate import _relative_include_violations
from core.gromacs.staging import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, run_staged, target_violations,
    try_reuse,
)
from core.provenance import simforge_version

AVOGADRO_PER_NM3_L = 0.602214076          # N_A x 1e-24 L/nm^3
WATER_MOLARITY = 55.5


def _ion_charge(top, name: str, V: list, field: str, sign: int) -> Optional[int]:
    mt = top.moleculetype(name)
    if mt is None:
        V.append(Violation(field=field, message=f"ion moleculetype {name!r} is not defined in the topology "
                           "(is the ions .itp #included?)"))
        return None
    q = mt.total_charge
    if mt.n_atoms != 1 or abs(q - round(q)) > 1e-6 or round(q) == 0 or (round(q) > 0) != (sign > 0):
        V.append(Violation(field=field, message=f"{name!r} is not a single-atom {'cation' if sign > 0 else 'anion'} "
                           f"with integral charge (atoms={mt.n_atoms}, charge={q:+.4f})"))
        return None
    if mt.atoms[0].resname != name or mt.atoms[0].name != name:
        V.append(Violation(field=field, message=f"genion writes residue/atom name {name!r}; moleculetype {name!r} "
                           f"uses {mt.atoms[0].resname}/{mt.atoms[0].name}"))
    return int(round(q))


def add_ions(input_gro: Path, topology_in: Path, output_gro: Path, topology_out: Path, request: IonRequest, *,
             overwrite: bool = False, reuse: bool = False, execute: bool = True, gmx: str = "gmx",
             provenance_path: Optional[Path] = None) -> AddIonsResult:
    input_gro, topology_in = Path(input_gro), Path(topology_in)
    output_gro, topology_out = Path(output_gro), Path(topology_out)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_gro)
    res = AddIonsResult(status=OpStatus.PRECONDITION_FAILED, request=request.model_dump(mode="json"),
                        neutralize=request.neutralize, requested_concentration_molar=request.target_concentration_molar,
                        seed=request.seed, cation=request.cation, anion=request.anion,
                        simforge_version=simforge_version(),
                        mdp_source=request.mdp or "simforge_default_ionization_protocol",
                        staged_files={IN_GRO: "input coordinates (copy)", TOPOL: "topology (copy; updated by genion)",
                                      IONS_MDP: "ionization run input (+ include search path only)",
                                      IONS_TPR: "genion run input",
                                      GENION_NDX: "generated one-group solvent index", OUT_GRO: "ionized coordinates"})
    inputs = {"input_coordinates": input_gro, "input_topology": topology_in}
    if request.mdp:
        inputs["ionization_mdp"] = Path(request.mdp)
    outputs = {"output_coordinates": output_gro, "output_topology": topology_out}
    V = res.preconditions

    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res
    view = C.read(input_gro)
    top = C.load_topology(topology_in, topology_in.parent)
    chk, al = C.alignment_check("input_topology_consistent", top, view)
    if not chk.passed:
        V.append(Violation(field="input_topology", message=f"topology does not reproduce the input coordinates "
                           f"({chk.detail})"))
    qc = _ion_charge(top, request.cation, V, "cation", +1)
    qa = _ion_charge(top, request.anion, V, "anion", -1)
    res.cation_charge, res.anion_charge = qc, qa
    water_blocks = [b for b in al.blocks if top.moleculetype(b.moleculetype) is not None
                    and moleculetype_kind(top.moleculetype(b.moleculetype)) == "water"] if chk.passed else []
    preserved: list = []
    if chk.passed and request.solvent_block == "last" and water_blocks:
        last = water_blocks[-1]
        after_last = [b for b in al.blocks if b.start >= last.end and top.moleculetype(b.moleculetype) is not None
                      and moleculetype_kind(top.moleculetype(b.moleculetype)) == "water"]
        later_same = [b for b in al.blocks if b.start >= last.end and b.moleculetype == last.moleculetype]
        if after_last or later_same:
            V.append(Violation(field="solvent", message="the bulk solvent block is not the last water block"))
        preserved = water_blocks[:-1]
        water_blocks = [last]
        res.preserved_water_blocks = [[b.moleculetype, b.matched_count, b.start + 1, b.end] for b in preserved]
    if chk.passed and len(water_blocks) != 1:
        V.append(Violation(field="solvent", message=f"genion needs one contiguous solvent block; found "
                           f"{len(water_blocks)} water [ molecules ] block(s)"
                           + (" (name the bulk block: solvent_block='last')" if len(water_blocks) > 1 else "")))
    if view.box_lengths() is None:
        V.append(Violation(field="input_coordinates", message="no simulation box"))
    V.extend(_relative_include_violations(top, topology_in, topology_out))
    if V:
        return res
    mdp_text = Path(request.mdp).read_text() if request.mdp else DEFAULT_IONS_MDP
    res.coulombtype = parse_mdp(mdp_text).get("coulombtype")
    q0 = net_charge(top, al.blocks)
    res.net_charge_before_e = None if q0 is None else round(q0, 4)
    # semantic warning policy: maxwarn is exactly the number of *expected* warnings
    expected = C.expected_ionization_warnings(res.coulombtype, q0)
    policy = GromppWarningPolicy(coulombtype=res.coulombtype, maxwarn_used=len(expected), expected=expected)
    res.grompp_warning_policy = policy
    args_g = grompp_args(policy.maxwarn_used)
    args_i, stdin = genion_args(cation=request.cation, anion=request.anion, cation_charge=qc or 1,
                                anion_charge=qa or -1, neutralize=request.neutralize,
                                concentration=request.target_concentration_molar, seed=request.seed)
    res.invocations = [GmxInvocation(argv=[gmx, *args_g]), GmxInvocation(argv=[gmx, *args_i], stdin=stdin)]
    wb = water_blocks[0] if len(water_blocks) == 1 else None
    if wb is not None:
        res.solvent_moleculetype = wb.moleculetype
        res.solvent_group_atom_range = [wb.start + 1, wb.end]
        res.solvent_before = wb.matched_count
    if not execute:
        res.status = OpStatus.RENDERED if not V else OpStatus.PRECONDITION_FAILED
        return res
    if reuse:
        doc, why = try_reuse("add_ions", res.request, inputs, outputs, prov, gmx_version(gmx))
        if doc is not None:
            return result_from_sidecar(AddIonsResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    if not gmx_available(gmx):
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.append(f"GROMACS binary '{gmx}' not found")
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]

    # ── execute ─────────────────────────────────────────────────────────
    st = Staging(output_gro.parent, "add_ions")
    st.stage(input_gro, IN_GRO)
    st.stage(topology_in, TOPOL)
    st.write(IONS_MDP, with_include_path(mdp_text, [str(topology_in.parent.resolve())]))
    st.write(GENION_NDX, index_file(wb.moleculetype, wb.start + 1, wb.end))
    res.staging_dir = str(st.path)
    r1, inv1 = run_staged(args_g, st, gmx=gmx)
    res.invocations = [inv1, GmxInvocation(argv=[gmx, *args_i], stdin=stdin)]
    res.gromacs_version = inv1.gmx_version
    C.evaluate_warning_policy(policy, (r1.stdout or "") + "\n" + (r1.stderr or ""))
    res.checks.append(Check(
        name="grompp_warning_policy", passed=bool(policy.passed),
        detail=f"maxwarn {policy.maxwarn_used}; expected {policy.expected}; observed "
               f"{[w.category for w in policy.observed]}; unexpected {[w.category for w in policy.unexpected]}"))
    failed_msg = f"gmx grompp failed (-maxwarn {policy.maxwarn_used}): {inv1.error_summary}"
    policy_msg = ("grompp warnings do not match the policy: unexpected "
                  f"{[w.text[:120] for w in policy.unexpected]}; expected {policy.expected}")
    if not r1.ok and not policy.unexpected:
        # grompp stopped on a fatal error before (or without) any unexpected warning: that error
        # is the diagnosis; the unmet warning expectation is only its consequence
        res.status = OpStatus.FAILED
        res.warnings.append(failed_msg)
        if not policy.passed:
            res.warnings.append(policy_msg)
        return res
    if not policy.passed:
        res.status = OpStatus.FAILED
        res.warnings.append(policy_msg)
        return res
    if not r1.ok:
        res.status = OpStatus.FAILED
        res.warnings.append(failed_msg)
        return res
    r2, inv2 = run_staged(args_i, st, gmx=gmx, stdin=stdin)
    res.invocations = [inv1, inv2]
    if not r2.ok:
        res.status = OpStatus.FAILED
        res.warnings.append(f"gmx genion failed: {inv2.error_summary}")
        return res

    # ── postconditions ──────────────────────────────────────────────────
    out_path = st.path / OUT_GRO
    res.checks.append(Check(name="output_exists", passed=out_path.is_file()))
    if out_path.is_file():
        _postconditions(res, view, top, wb, C.read(out_path), C.load_topology(st.path / TOPOL, topology_in.parent),
                        request)
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res

    return commit(res, st, {OUT_GRO: ("output_coordinates", output_gro),
                            TOPOL: ("output_topology", topology_out)}, prov)


def _postconditions(res: AddIonsResult, before, top_in, wb, after, top_out, req: IonRequest) -> None:
    apw = top_in.moleculetype(wb.moleculetype).n_atoms
    n_cat = C.molecules_count(top_out, req.cation) - C.molecules_count(top_in, req.cation)
    n_an = C.molecules_count(top_out, req.anion) - C.molecules_count(top_in, req.anion)
    n_ions = n_cat + n_an
    res.n_cations, res.n_anions = n_cat, n_an
    res.checks.append(Check(name="ions_added", passed=n_ions > 0, values={"cations": n_cat, "anions": n_an}))

    # the replaced block's own [ molecules ] entry (the last one of its moleculetype): earlier
    # entries of the same moleculetype are structural water and must keep their counts
    entries = [n for name, n in top_out.molecules if name == wb.moleculetype]
    before_entries = [n for name, n in top_in.molecules if name == wb.moleculetype]
    sol_after = entries[-1] if entries else 0
    res.solvent_after = sol_after
    res.checks.append(Check(name="earlier_water_entries_unchanged", passed=entries[:-1] == before_entries[:-1],
                            detail="genion changed only the bulk solvent entry",
                            values={"before": before_entries, "after": entries}))
    res.checks.append(Check(name="solvent_decreased_by_ion_count", passed=wb.matched_count - sol_after == n_ions,
                            values={"before": wb.matched_count, "after": sol_after, "ions": n_ions}))
    expected_atoms = before.n_atoms - n_ions * (apw - 1)
    res.checks.append(Check(name="atom_count_accounting", passed=after.n_atoms == expected_atoms,
                            values={"before": before.n_atoms, "after": after.n_atoms, "expected": expected_atoms}))
    prefix = wb.start
    kept = after.n_atoms >= prefix and C.same_identity(before, after, prefix) and bool(
        np.abs(after.coords[:prefix] - before.coords[:prefix]).max(initial=0.0) <= C.GRO_POSITION_TOL_NM)
    res.checks.append(Check(name="non_solvent_atoms_preserved", passed=kept,
                            detail=f"atoms 1..{prefix} keep identity and position"
                                   + (" (including the preserved structural water blocks "
                                      f"{res.preserved_water_blocks})" if res.preserved_water_blocks else "")))
    chk, al = C.alignment_check("topology_coordinates_consistent", top_out, after)
    res.checks.append(chk)

    # replaced solvent identities (positions of retained waters are untouched by genion)
    o_before = {tuple(np.round(before.coords[wb.start + k * apw], 3)): k for k in range(wb.matched_count)}
    o_after = set()
    for r in after.residues():
        if r.resname == before.resname[wb.start]:
            o_after.add(tuple(np.round(after.coords[r.start], 3)))
    res.replaced_solvent_indices = sorted(k for xyz, k in o_before.items() if xyz not in o_after)
    res.checks.append(Check(name="replaced_solvent_identified", passed=len(res.replaced_solvent_indices) == n_ions,
                            severity="advisory", values={"replaced": len(res.replaced_solvent_indices)}))

    q = net_charge(top_out, al.blocks) if chk.passed else None
    res.net_charge_after_e = None if q is None else round(q, 4)
    if req.neutralize:
        res.checks.append(Check(name="neutralized", passed=q is not None and abs(q) <= 0.5,
                                detail="|net charge| <= 0.5 e (residuals from rounded partial charges are "
                                       "reported, never altered)", values={"net_charge_e": res.net_charge_after_e}))
    if q is not None and abs(q - round(q)) > 1e-6:
        res.warnings.append(f"non-integral net charge {q:+.4f} e from rounded partial charges (reported, not altered)")

    # composition vs concentration — reported separately
    if res.cation_charge == 1 and res.anion_charge == -1:
        res.n_salt_pairs = min(n_cat, n_an)
        res.net_counterions = n_cat - n_an
    else:
        res.warnings.append("salt-pair accounting is defined here for monovalent ions only; counts reported")
    vol = C.box_volume_nm3(after)
    res.box_volume_nm3 = None if vol is None else round(vol, 4)
    if vol and res.n_salt_pairs is not None:
        res.salt_pair_molarity_from_box_volume = round(res.n_salt_pairs / (AVOGADRO_PER_NM3_L * vol), 5)
        if sol_after:
            res.salt_pair_molarity_from_water_ratio_estimate = round(res.n_salt_pairs * WATER_MOLARITY / sol_after, 5)
        if req.target_concentration_molar:
            one_pair = 1.0 / (AVOGADRO_PER_NM3_L * vol)
            dev = abs(res.salt_pair_molarity_from_box_volume - req.target_concentration_molar)
            res.checks.append(Check(name="concentration_matches_request", severity="advisory",
                                    passed=dev <= one_pair + 1e-9,
                                    detail="box-volume molarity within one salt pair of the request "
                                           "(GROMACS -conc uses the box volume)",
                                    values={"requested_M": req.target_concentration_molar,
                                            "box_volume_M": res.salt_pair_molarity_from_box_volume,
                                            "one_pair_M": round(one_pair, 5)}))
