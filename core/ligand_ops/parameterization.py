"""``prepare_ligand_parameterization`` — normalize + namespace an external ligand topology.

    external parameterization
    -> normalize component identity (generic LigParGen names need an explicit name)
    -> separate the inline [ atomtypes ] (ligand.integrate.extract_atomtypes_section)
    -> apply the component namespace (section-aware rewrite)
    -> validate references / parameters / charges / bonded-term safety
    -> promote <MOL>_atomtypes.itp + <MOL>.itp (+ provenance) as one transaction

Charges and bonded parameters are never modified; a rounded-charge residual
(e.g. +0.0001 e for MUG) is reported exactly as imported.
"""
from __future__ import annotations

from pathlib import Path
from typing import Literal, Optional

from core.assembly.adapters.forcefield import read_forcefield
from core.assembly.adapters.topology import AtomType, parse_topology
from core.ligand_ops.atomtypes import (
    atomtype_references, classify_bonded_terms, forcefield_gen_pairs, plan_namespace,
    rewrite_atomtype_references, sanitize_prefix,
)
from core.ligand_ops.models import PrepareParameterizationResult
from core.provenance import gromacs_data_prefix, simforge_version
from core.transaction.files import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.transaction.models import Check, OpStatus, Violation
from ligand.integrate import extract_atomtypes_section
from ligand.normalization import GENERIC_LIGPARGEN_NAMES, rewrite_itp_identity

STAGED_ITP = "ligand.itp"
STAGED_ATOMTYPES = "ligand_atomtypes.itp"


def _reference_atomtypes(forcefield_dir: Optional[Path], reference_topologies: list[Path]) -> dict[str, AtomType]:
    ref: dict[str, AtomType] = {}
    if forcefield_dir is not None:
        ref.update(read_forcefield(Path(forcefield_dir), data_dir=gromacs_data_prefix(),
                                   with_molecules=False).atomtypes)
    for top in reference_topologies:
        t = parse_topology(Path(top), project_root=Path(top).parent, data_dir=gromacs_data_prefix())
        for k, v in t.atomtypes.items():
            ref.setdefault(k, v)
    return ref


def _section_of_lines(text: str) -> list[Optional[str]]:
    secs, cur = [], None
    for raw in text.splitlines():
        code = raw.split(";", 1)[0].strip()
        if code.startswith("[") and "]" in code:
            cur = code.strip("[] ").lower()
        secs.append(cur)
    return secs


def prepare_ligand_parameterization(itp: Path, output_itp: Path, output_atomtypes_itp: Path, *,
                                    forcefield_dir: Optional[Path], reference_topologies: Optional[list[Path]] = None,
                                    ns_policy: Literal["component", "colliding"] = "component",
                                    prefix: Optional[str] = None, moleculetype_name: Optional[str] = None,
                                    companion_atomtypes: Optional[Path] = None, overwrite: bool = False,
                                    reuse: bool = False, execute: bool = True,
                                    provenance_path: Optional[Path] = None) -> PrepareParameterizationResult:
    itp, output_itp, output_atomtypes_itp = Path(itp), Path(output_itp), Path(output_atomtypes_itp)
    refs = [Path(p) for p in (reference_topologies or [])]
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_itp)
    req = {"ns_policy": ns_policy, "prefix": prefix, "moleculetype_name": moleculetype_name,
           "forcefield_dir": str(forcefield_dir) if forcefield_dir else None,
           "reference_topologies": [str(p) for p in refs],
           "companion_atomtypes": str(companion_atomtypes) if companion_atomtypes else None}
    res = PrepareParameterizationResult(status=OpStatus.PRECONDITION_FAILED, request=req, ns_policy=ns_policy,
                                        simforge_version=simforge_version(),
                                        staged_files={STAGED_ITP: "ligand moleculetype (namespaced)",
                                                      STAGED_ATOMTYPES: "ligand atomtypes (namespaced)"})
    inputs = {"input_itp": itp}
    if companion_atomtypes:
        inputs["companion_atomtypes"] = Path(companion_atomtypes)
    outputs = {"output_itp": output_itp, "output_atomtypes": output_atomtypes_itp}
    V = res.preconditions
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res

    topo = parse_topology(itp)
    if len(topo.moleculetypes) != 1:
        V.append(Violation(field="input_itp", message=f"expected exactly one moleculetype, found "
                           f"{[m.name for m in topo.moleculetypes]}"))
        return res
    mt = topo.moleculetypes[0]
    name = mt.name
    if name.upper() in GENERIC_LIGPARGEN_NAMES:
        if not moleculetype_name:
            V.append(Violation(field="moleculetype_name", message=f"generic LigParGen moleculetype {name!r}: give the "
                               "component identity explicitly (moleculetype_name)"))
            return res
        name = moleculetype_name
    pre = sanitize_prefix(prefix or name)
    res.moleculetype, res.namespace_prefix, res.n_atoms = name, pre, mt.n_atoms
    res.total_charge_before_e = round(mt.total_charge, 6)
    text = itp.read_text()
    block, remaining = extract_atomtypes_section(text)
    own_block = block
    if not block.strip() and companion_atomtypes:
        own_block = Path(companion_atomtypes).read_text()
    own = parse_topology(Path(companion_atomtypes)).atomtypes if (not block.strip() and companion_atomtypes) \
        else {k: v for k, v in topo.atomtypes.items() if k in topo.inline_atomtypes}
    reference = _reference_atomtypes(forcefield_dir, refs)
    for k in own:                     # the component's own definitions are not "reference"
        if k in reference and reference[k].source == own[k].source:
            del reference[k]

    ff_gen_pairs = forcefield_gen_pairs(Path(forcefield_dir)) if forcefield_dir else None
    bonded = classify_bonded_terms(remaining, ff_gen_pairs)
    res.bonded_terms = bonded
    if not bonded.safe:
        why = []
        if bonded.implicit_type_lookup:
            why.append(f"bonded terms without explicit parameters {bonded.implicit_type_lookup} rely on "
                       "bonded-type lookup")
        if bonded.generated_pairs and bonded.gen_pairs is not True:
            why.append(f"{bonded.generated_pairs} [ pairs ] lines need gen-pairs=yes "
                       f"(force field: {bonded.gen_pairs})")
        V.append(Violation(field="bonded_terms", message="implicit bonded-type dependency requiring additional "
                           "handling: " + "; ".join(why)))

    refs_used = atomtype_references(remaining)
    undefined = sorted(r for r in refs_used if r not in own and r not in reference)
    if undefined:
        V.append(Violation(field="input_itp", message=f"atom types not defined anywhere: {undefined[:8]}"))
    plan = plan_namespace(own, reference, pre, ns_policy)
    res.atomtype_renames, res.reused_definitions = dict(plan.renames), list(plan.reused)
    for msg in plan.violations:
        V.append(Violation(field="atomtype_namespace", message=msg))
    if ns_policy == "component":
        foreign = sorted(r for r in refs_used if r not in own)
        if foreign:
            V.append(Violation(field="atomtype_namespace", message=f"component atoms use types the component does "
                               f"not define {foreign[:6]}; cannot isolate its namespace"))

    # ── C: already normalized + namespaced -> NOT_REQUIRED ──────────────
    if not V and not block.strip() and not plan.renames and name == mt.name:
        res.status = OpStatus.NOT_REQUIRED
        res.total_charge_after_e = res.total_charge_before_e
        res.warnings.append("no inline [ atomtypes ] and the namespace is already applied")
        return res
    if not block.strip() and not companion_atomtypes:
        V.append(Violation(field="input_itp", message="no inline [ atomtypes ] and no companion atomtypes file"))
    if V:
        return res
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("prepare_ligand_parameterization", res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(PrepareParameterizationResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]

    # ── transform in staging ────────────────────────────────────────────
    st = Staging(output_itp.parent, "prepare_ligand")
    res.staging_dir = str(st.path)
    body = remaining
    if name != mt.name:
        src = st.write("source.itp", remaining)
        rewrite_itp_identity(src, st.path / "identity.itp", new_moleculetype_name=name, new_residue_name=name)
        body = (st.path / "identity.itp").read_text()
    new_itp = rewrite_atomtype_references(body, plan.renames)
    new_types = rewrite_atomtype_references(own_block, plan.renames)
    if not new_types.lstrip().startswith("[") and new_types.strip():
        new_types = "[ atomtypes ]\n" + new_types
    st.write(STAGED_ITP, new_itp)
    st.write(STAGED_ATOMTYPES, new_types if new_types.endswith("\n") else new_types + "\n")

    # ── blocking postconditions ─────────────────────────────────────────
    t_types = parse_topology(st.path / STAGED_ATOMTYPES).atomtypes
    t_itp = parse_topology(st.path / STAGED_ITP)
    mt2 = t_itp.moleculetypes[0] if len(t_itp.moleculetypes) == 1 else None
    C = res.checks.append
    C(Check(name="single_moleculetype", passed=mt2 is not None and mt2.name == name,
            detail=f"moleculetype {name}"))
    if mt2 is not None:
        res.total_charge_after_e = round(mt2.total_charge, 6)
        C(Check(name="charges_unchanged", passed=[a.charge for a in mt2.atoms] == [a.charge for a in mt.atoms],
                detail="per-atom charges identical to the import (residual reported, never repaired)",
                values={"total_before_e": res.total_charge_before_e, "total_after_e": res.total_charge_after_e}))
        C(Check(name="masses_and_names_unchanged",
                passed=[(a.name, a.mass) for a in mt2.atoms] == [(a.name, a.mass) for a in mt.atoms]))
        refs_new = atomtype_references(new_itp)
        unresolved = sorted(r for r in refs_new if r not in t_types and r not in reference)
        C(Check(name="atomtype_references_resolve", passed=not unresolved, values={"unresolved": unresolved[:8]}))
        C(Check(name="atoms_use_renamed_types",
                passed=all(plan.renames.get(a.atype, a.atype) == b.atype for a, b in zip(mt.atoms, mt2.atoms))))
    params_ok = all(old in own and new in t_types and own[old].params == t_types[new].params
                    for old, new in plan.renames.items()) and len(t_types) == len(own)
    C(Check(name="atomtype_parameters_unchanged", passed=params_ok, detail="only names changed"))
    clash = sorted(n for n, at in t_types.items() if n in reference and reference[n].params != at.params)
    C(Check(name="no_conflicting_definitions", passed=not clash, values={"conflicts": clash[:8]}))
    # every line outside the rewritten fields is byte-identical (comments, bonded terms, ...)
    old_lines, new_lines = body.splitlines(), new_itp.splitlines()
    secs = _section_of_lines(body)
    diff_ok = len(old_lines) == len(new_lines) and all(
        o == n or (s in ("atoms", "pairtypes", "nonbond_params") and o.split(";", 1)[1:] == n.split(";", 1)[1:])
        for o, n, s in zip(old_lines, new_lines, secs))
    C(Check(name="other_lines_byte_identical", passed=diff_ok,
            detail="comments, bonded terms and every non-type field unchanged"))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    return commit(res, st, {STAGED_ITP: ("output_itp", output_itp),
                            STAGED_ATOMTYPES: ("output_atomtypes", output_atomtypes_itp)}, prov)
