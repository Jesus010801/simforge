"""Ligand topology integration — two explicit modes, one validation.

* ``integrate_into_existing_master`` — preferred.  The ``[ molecules ]`` entry
  is inserted where the *coordinates* put the ligand (cumulative atom count of
  the declared molecules, the S1 rule), the atomtypes include right after the
  force-field include, the ligand include after the last top-level include.
  The existing writer (``ligand.integrate.inject_components_into_master_topol``)
  performs the edit with these explicit insertion points; its filename/
  position heuristics are not used.
* ``compose_master_from_resolved_components`` — only from explicitly resolved
  inputs (``ComposeMasterRequest``), rendered by the existing
  ``generate_topol_top_preparameterized``.  Nothing is guessed (no water model,
  ion include, force field or ordering).

Both are transactional (core.transaction), idempotent (already integrated ->
NOT_REQUIRED, no writes) and refuse partially integrated topologies.
"""
from __future__ import annotations

import os
import re
import shutil
from pathlib import Path
from typing import Optional

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import ParsedTopology, parse_topology
from core.assembly.topology_alignment import align_declared, net_charge
from core.ligand_ops.models import ComposeMasterRequest, IntegrateTopologyResult
from core.provenance import gromacs_data_prefix, simforge_version
from core.transaction.files import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.transaction.models import Check, OpStatus, Violation
from ligand.integrate import generate_topol_top_preparameterized, inject_components_into_master_topol

STAGED_TOP = "topol.top"
_INCLUDE = re.compile(r'^\s*#include\s+["<](.+?)[">]')
_SECTION = re.compile(r"^\s*\[\s*([^\]]+?)\s*\]")


def _parse(top: Path, root: Path) -> ParsedTopology:
    from core.assembly.adapters.topology import clear_cache
    clear_cache()
    return parse_topology(top, project_root=root, data_dir=gromacs_data_prefix())


def _spec(target: Path, top_dir: Path) -> str:
    return os.path.relpath(Path(target).resolve(), Path(top_dir).resolve())


def _top_level_includes(text: str) -> list[tuple[int, str]]:
    return [(i, m.group(1)) for i, line in enumerate(text.splitlines()) if (m := _INCLUDE.match(line))]


def _ligand_moleculetype(ligand_itp: Path, V: list):
    t = parse_topology(Path(ligand_itp))
    if len(t.moleculetypes) != 1:
        V.append(Violation(field="ligand_itp", message="ligand topology must define exactly one moleculetype"))
        return None, t
    return t.moleculetypes[0], t


def _validate(res: IntegrateTopologyResult, staged_top: Path, root: Path, view, mt_name: str,
              atomtypes_spec: str, ligand_spec: str) -> Optional[ParsedTopology]:
    C = res.checks.append
    top = _parse(staged_top, root)
    al = align_declared(top, view)
    C(Check(name="topology_coordinates_consistent", passed=al.consistent, detail=f"{al.status}: {al.detail}",
            values={"count_discrepancies": al.count_discrepancies, "uncovered": al.uncovered[:3]}))
    entries = [n for n, _ in top.molecules]
    C(Check(name="single_molecules_entry", passed=entries.count(mt_name) == 1,
            values={"entries": entries.count(mt_name)}))
    text = staged_top.read_text()
    incs = _top_level_includes(text)
    specs = [s for _, s in incs]
    C(Check(name="includes_present_once", passed=specs.count(atomtypes_spec) == 1 and specs.count(ligand_spec) == 1,
            values={"atomtypes": specs.count(atomtypes_spec), "ligand": specs.count(ligand_spec)}))
    ff_i = next((i for i, s in incs if s.endswith("forcefield.itp")), None)
    at_i = next((i for i, s in incs if s == atomtypes_spec), None)
    mol_def_files = {Path(m.source).resolve() for m in top.moleculetypes}
    first_mol_inc = next((i for i, s in incs if (root / s).resolve() in mol_def_files
                          or (staged_top.parent / s).resolve() in mol_def_files), None)
    first_moltype_line = next((i for i, line in enumerate(text.splitlines())
                               if (m := _SECTION.match(line.split(";", 1)[0])) and m.group(1).lower() == "moleculetype"),
                              None)
    order_ok = ff_i is not None and at_i is not None and ff_i < at_i and \
        (first_mol_inc is None or at_i < first_mol_inc) and (first_moltype_line is None or at_i < first_moltype_line)
    C(Check(name="include_order_valid", passed=order_ok,
            detail="force field, then ligand atomtypes, before any moleculetype",
            values={"forcefield_line": ff_i, "atomtypes_line": at_i, "first_moleculetype_include": first_mol_inc}))
    used = {a.atype for n, _ in top.molecules if top.moleculetype(n) for a in top.moleculetype(n).atoms}
    undefined = sorted(t for t in used if t not in top.atomtypes)
    C(Check(name="atomtypes_resolve", passed=not undefined, values={"undefined": undefined[:8]}))
    C(Check(name="no_conflicting_atomtype_definitions", passed=not top.atomtype_redefinitions,
            values={"redefinitions": top.atomtype_redefinitions[:5]}))
    C(Check(name="all_includes_resolve", passed=not top.missing_includes, values={"missing": top.missing_includes}))
    if al.consistent:
        q = net_charge(top, al.blocks)
        res.system_net_charge_e = None if q is None else round(q, 4)
        res.molecules_entry_index = entries.index(mt_name)
    return top


def _preflight(res: IntegrateTopologyResult, st: Staging, gro: Path, root: Path, gmx: str) -> None:
    """grompp with the default (PME) protocol + S2's semantic warning policy."""
    from core.gromacs import checks as GC
    from core.gromacs.commands import DEFAULT_IONS_MDP, parse_mdp, with_include_path
    from core.gromacs.models import GromppWarningPolicy
    from core.gromacs.runner import gmx_available, gmx_error_summary, run_gmx
    if not gmx_available(gmx):
        res.checks.append(Check(name="grompp_preflight", passed=True, severity="advisory",
                                detail="GROMACS not available: preflight skipped"))
        res.preflight = {"ran": False, "reason": "gmx not available"}
        return
    pf = st.path / "preflight"
    pf.mkdir()
    shutil.copy(gro, pf / "conf.gro")
    shutil.copy(st.path / STAGED_TOP, pf / "topol.top")
    (pf / "pre.mdp").write_text(with_include_path(DEFAULT_IONS_MDP, [str(root.resolve())]))
    q = res.system_net_charge_e
    expected = GC.expected_ionization_warnings(parse_mdp(DEFAULT_IONS_MDP).get("coulombtype"), q)
    policy = GromppWarningPolicy(coulombtype="PME", maxwarn_used=len(expected), expected=expected)
    r = run_gmx(["grompp", "-f", "pre.mdp", "-c", "conf.gro", "-p", "topol.top", "-o", "pre.tpr",
                 "-maxwarn", str(policy.maxwarn_used)], gmx=gmx, cwd=pf, timeout=600)
    GC.evaluate_warning_policy(policy, (r.stdout or "") + "\n" + (r.stderr or ""))
    ok = r.ok and bool(policy.passed)
    res.preflight = {"ran": True, "returncode": r.returncode, "gmx_version": r.gmx_version,
                     "warning_policy": policy.model_dump(mode="json"),
                     "error": "" if r.ok else gmx_error_summary(r.stderr)}
    res.gromacs_version = r.gmx_version
    res.checks.append(Check(name="grompp_preflight", passed=ok, severity="blocking",
                            detail="grompp (PME protocol) accepted the integrated topology" if ok else
                            f"grompp rejected the topology: {res.preflight['error'] or 'warning policy failed'}"))


def _finish(res, st, view_gro, root, staged_top, mt_name, at_spec, lig_spec, master_out, prov, preflight, gmx):
    view = read_gro(view_gro)
    _validate(res, staged_top, root, view, mt_name, at_spec, lig_spec)
    if preflight and all(c.passed for c in res.checks if c.severity == "blocking"):
        _preflight(res, st, view_gro, root, gmx)
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    return commit(res, st, {STAGED_TOP: ("output_topology", master_out)}, prov)


def integrate_into_existing_master(system_gro: Path, master_top: Path, ligand_itp: Path, ligand_atomtypes_itp: Path,
                                   master_out: Path, *, preflight: bool = False, gmx: str = "gmx",
                                   overwrite: bool = False, reuse: bool = False, execute: bool = True,
                                   provenance_path: Optional[Path] = None) -> IntegrateTopologyResult:
    system_gro, master_top, master_out = Path(system_gro), Path(master_top), Path(master_out)
    ligand_itp, ligand_atomtypes_itp = Path(ligand_itp), Path(ligand_atomtypes_itp)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(master_out)
    root = master_out.parent
    at_spec, lig_spec = _spec(ligand_atomtypes_itp, root), _spec(ligand_itp, root)
    res = IntegrateTopologyResult(status=OpStatus.PRECONDITION_FAILED, mode="integrate_into_existing_master",
                                  request={"preflight": preflight, "atomtypes_include": at_spec,
                                           "ligand_include": lig_spec},
                                  simforge_version=simforge_version(),
                                  staged_files={STAGED_TOP: "master topology with the ligand integrated"})
    inputs = {"system_coordinates": system_gro, "master_topology": master_top, "ligand_itp": ligand_itp,
              "ligand_atomtypes": ligand_atomtypes_itp}
    outputs = {"output_topology": master_out}
    V = res.preconditions
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res
    mt, lt = _ligand_moleculetype(ligand_itp, V)
    if mt is None:
        return res
    res.moleculetype, res.ligand_charge_e = mt.name, round(mt.total_charge, 6)
    view = read_gro(system_gro)
    top = _parse(master_top, master_top.parent)
    al = align_declared(top, view)
    text = master_top.read_text()
    specs = [(Path(master_top.parent) / s).resolve() for _, s in _top_level_includes(text)]
    has_lig = ligand_itp.resolve() in specs
    has_at = ligand_atomtypes_itp.resolve() in specs
    has_entry = mt.name in [n for n, _ in top.molecules]

    # ── D / E: idempotency ──────────────────────────────────────────────
    if has_lig and has_at and has_entry:
        if al.consistent:
            res.status = OpStatus.NOT_REQUIRED
            res.molecules_entry_index = [n for n, _ in top.molecules].index(mt.name)
            res.warnings.append("ligand already integrated and the topology reproduces the coordinates")
            return res
        V.append(Violation(field="master_topology", message=f"ligand included but the topology does not reproduce "
                           f"the coordinates ({al.status}: {al.detail}) — not repaired automatically"))
        return res
    if has_lig or has_at or has_entry:
        V.append(Violation(field="master_topology", message=f"partially integrated ligand (ligand include={has_lig}, "
                           f"atomtypes include={has_at}, [ molecules ] entry={has_entry}) — not guessed into "
                           "correctness"))
        return res
    # the only acceptable gap: exactly the ligand residue is uncovered
    lig_res = [u for u in al.uncovered]
    if al.count_discrepancies or len(lig_res) != 1 or lig_res[0]["n_atoms"] != mt.n_atoms:
        V.append(Violation(field="master_topology", message=f"expected the topology to miss exactly the {mt.n_atoms}-"
                           f"atom ligand; found {al.status}: uncovered {[(u['resname'], u['n_atoms']) for u in lig_res][:3]}, "
                           f"count discrepancies {al.count_discrepancies}"))
        return res
    lig_start = lig_res[0]["atom_range"][0] - 1
    lig_names = view.atomname[lig_start:lig_start + mt.n_atoms]
    if [n[:5] for n in lig_names] != [a.name[:5] for a in mt.atoms]:
        V.append(Violation(field="system_coordinates", message="the uncovered residue does not have the ligand "
                           "moleculetype's atom sequence (run place_ligand first)"))
    # coordinate-driven insertion points
    lines = text.splitlines()
    incs = _top_level_includes(text)
    ff_line = next((i for i, s in incs if s.endswith("forcefield.itp")), None)
    if ff_line is None:
        V.append(Violation(field="master_topology", message="no top-level force-field #include"))
    sys_line = next((i for i, line in enumerate(lines)
                     if (m := _SECTION.match(line.split(";", 1)[0])) and m.group(1).lower() == "system"), None)
    last_inc = max((i for i, _ in incs if sys_line is None or i < sys_line), default=None)
    mol_insert = _molecules_insert_line(lines, top, lig_start)
    if mol_insert is None:
        V.append(Violation(field="master_topology", message="cannot place the ligand in [ molecules ] at the "
                           "coordinate position (it would split a declared molecule block)"))
    for spec, p in ((at_spec, ligand_atomtypes_itp), (lig_spec, ligand_itp)):
        if not (root / spec).resolve() == p.resolve():
            V.append(Violation(field="includes", message=f"{spec} does not resolve from {root}"))
    if V:
        return res
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("integrate_ligand_topology", res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(IntegrateTopologyResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]
    st = Staging(root, "integrate_ligand")
    res.staging_dir = str(st.path)
    staged = st.stage(master_top, STAGED_TOP)
    inject_components_into_master_topol(staged, at_spec, [(lig_spec, mt.name, 1)],
                                        insertion_points=(ff_line, last_inc, mol_insert))
    res.includes_added = [at_spec, lig_spec]
    return _finish(res, st, system_gro, root, staged, mt.name, at_spec, lig_spec, master_out, prov, preflight, gmx)


def _molecules_insert_line(lines: list[str], top: ParsedTopology, lig_start: int) -> Optional[int]:
    """Line index before which the ligand entry goes, from cumulative declared atoms."""
    section, cum = None, 0
    last_data = None
    for i, line in enumerate(lines):
        code = line.split(";", 1)[0].strip()
        if not code or code.startswith("#"):
            continue
        m = _SECTION.match(code)
        if m:
            section = m.group(1).strip().lower()
            continue
        if section != "molecules":
            continue
        tok = code.split()
        if len(tok) < 2:
            continue
        if cum == lig_start:
            return i
        mtp = top.moleculetype(tok[0])
        if mtp is None:
            return None
        cum += mtp.n_atoms * int(tok[1])
        last_data = i
        if cum > lig_start:
            return None
    return (last_data + 1) if (last_data is not None and cum == lig_start) else None


def compose_master_from_resolved_components(system_gro: Path, compose: ComposeMasterRequest, ligand_itp: Path,
                                            ligand_atomtypes_itp: Path, master_out: Path, *,
                                            preflight: bool = False, gmx: str = "gmx", overwrite: bool = False,
                                            reuse: bool = False, execute: bool = True,
                                            provenance_path: Optional[Path] = None) -> IntegrateTopologyResult:
    system_gro, master_out = Path(system_gro), Path(master_out)
    ligand_itp, ligand_atomtypes_itp = Path(ligand_itp), Path(ligand_atomtypes_itp)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(master_out)
    root = master_out.parent
    at_spec, lig_spec = _spec(ligand_atomtypes_itp, root), _spec(ligand_itp, root)
    res = IntegrateTopologyResult(status=OpStatus.PRECONDITION_FAILED, mode="compose_master_from_resolved_components",
                                  request={"compose": compose.model_dump(mode="json"), "preflight": preflight,
                                           "atomtypes_include": at_spec, "ligand_include": lig_spec},
                                  simforge_version=simforge_version(),
                                  staged_files={STAGED_TOP: "composed master topology"})
    inputs = {"system_coordinates": system_gro, "ligand_itp": ligand_itp, "ligand_atomtypes": ligand_atomtypes_itp}
    outputs = {"output_topology": master_out}
    V = res.preconditions
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res
    mt, _ = _ligand_moleculetype(ligand_itp, V)
    if mt is None:
        return res
    res.moleculetype, res.ligand_charge_e = mt.name, round(mt.total_charge, 6)
    ff = compose.forcefield_include.removeprefix("./")
    m = re.fullmatch(r"(.+)\.ff/forcefield\.itp", ff)
    if not m:
        V.append(Violation(field="forcefield_include", message=f"{compose.forcefield_include!r} is not "
                           "'<name>.ff/forcefield.itp'"))
        return res
    for spec in [ff, *compose.moleculetype_includes, *compose.solvent_ion_includes]:
        if not (root / spec).is_file() and not (gromacs_data_prefix() and (gromacs_data_prefix() / spec).is_file()):
            V.append(Violation(field="compose", message=f"include {spec!r} does not resolve from {root}"))
    # the existing renderer appends components after the listed molecules: the ligand must follow them
    view = read_gro(system_gro)
    probe_root = root
    names_defined: dict[str, int] = {}
    for spec in compose.moleculetype_includes:
        p = (probe_root / spec)
        if p.is_file():
            for mtp in parse_topology(p, project_root=probe_root, data_dir=gromacs_data_prefix()).moleculetypes:
                names_defined[mtp.name] = mtp.n_atoms
    missing = [n for n, _ in compose.molecules if n not in names_defined]
    if missing:
        V.append(Violation(field="compose", message=f"molecules {missing} are not defined by the listed includes"))
    if V:
        return res
    declared = sum(names_defined[n] * c for n, c in compose.molecules)
    if declared + mt.n_atoms != view.n_atoms:
        V.append(Violation(field="compose", message=f"coordinate order: the resolved molecules ({declared} atoms) + "
                           f"ligand ({mt.n_atoms}) != {view.n_atoms} coordinate atoms; composition requires the "
                           "ligand to follow the listed molecules — integrate into an existing master instead"))
        return res
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("integrate_ligand_topology", res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(IntegrateTopologyResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]
    st = Staging(root, "compose_master")
    res.staging_dir = str(st.path)
    block = "\n".join(f'#include "{s}"' for s in compose.solvent_ion_includes) or \
        "; no solvent/ion definitions: none are part of the current state"
    generate_topol_top_preparameterized(st.path, m.group(1), "none", list(compose.moleculetype_includes), at_spec,
                                        list(compose.molecules), [(lig_spec, mt.name, 1)], water_ions_block=block)
    staged = st.path / STAGED_TOP
    # the renderer maps force-field names to directories; pin the explicitly resolved include instead
    text = re.sub(r'^#include\s+"[^"]*forcefield\.itp"\s*$', f'#include "{compose.forcefield_include}"',
                  staged.read_text(), count=1, flags=re.M)
    staged.write_text(text.replace("Protein-Component Complex", compose.system_name, 1))
    res.includes_added = [compose.forcefield_include, at_spec, *compose.moleculetype_includes, lig_spec,
                          *compose.solvent_ion_includes]
    return _finish(res, st, system_gro, root, staged, mt.name, at_spec, lig_spec, master_out, prov, preflight, gmx)
