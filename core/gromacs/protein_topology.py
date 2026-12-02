"""``generate_protein_topology`` — deterministic, non-interactive ``pdb2gmx`` (S6a).

    PDB (immutable) -> plan (pure inspection; nothing guessed) -> staging PDB
    (altloc resolved, explicit histidine states written into residue names, one
    TER per chain) -> ``gmx pdb2gmx`` with every choice explicit and a
    precomputed stdin -> GROMACS's questions and echo must equal the request ->
    heavy-atom / hydrogen / chain / residue-state / topology postconditions -> the
    whole bundle (coordinates, master topology, per-chain ITPs, posre ITPs,
    provenance) promoted as one unit

``-water none`` always (the solvent model belongs to the assembly target);
``-merge no -chainsep id_or_ter`` explicit; ``-ignh`` only for ``hydrogens=rebuild``;
never ``-missing``.  There is no adaptive retry.  Choices that GROMACS would make
silently are either encoded in the staged input (histidine states as RTP residue
names — GROMACS keeps them) or answered through a precomputed stdin (protonation
menus via ``-lys/-arg/-asp/-glu``, disulfides via ``-ss``, termini via ``-ter``;
GROMACS reverts encoded protonation names without the flags).  The questions GROMACS
asked are read back and must be exactly the answered ones; the realised states are
then read from the generated topology (side-chain atoms, SG-SG bonds), never from
residue names.  Anything unexpected fails the operation with the staging directory
kept; an unanswerable prompt is bounded by ``PDB2GMX_TIMEOUT_S``.

Residue identity is ``(chain, number, insertion code)``.  GRO and ``[ atoms ]`` cannot carry an
insertion code (pdb2gmx keeps it only in comments), so a chain containing one is renumbered
sequentially in the staged input and the explicit mapping is recorded (``residue_numbering``).

Initial limitations (explicit, never silent):

* input residue names that already encode a protonation state (ASPH, GLUH, LYSN, ARGN, ASH, LYN,
  ...) are refused: pdb2gmx reverts them to the default without the interactive flags, so
  ``from_input_names`` applies to histidines only.  State them with ``titratable=explicit``.
* ``-gln`` is never used: its alternative glutamine state (QLN) has no building block in the
  installed force fields (OPLS-AA, AMBER, CHARMM, GROMOS), so there is no supported choice to
  make; GLN is always the neutral RTP entry.
* integrating generated protein components into an existing system master (component mode) is
  left to ASSEMBLE_TOPOLOGY, which does not implement it yet and stops explicitly.

A contiguous non-protein remainder after the protein (e.g. a ligand pose, a structural ion) is
not passed to pdb2gmx; it is appended unchanged to the generated coordinates.  A residue is never
protein when its canonical class is ion or water, even if the force field's amino-acid database
defines a building block for it (AMBER's aminoacids.rtp defines CA, NA, CL, HOH, ...).

Structural (e.g. crystallographic) waters of that tail need hydrogens: they are passed to pdb2gmx
after the protein chains with the assembly target's water model (``-water <model>``, never
guessed), renamed to the water moleculetype's residue name, and kept as their own
``[ molecules ]`` entry; output order = protein chains, structural waters, remainder.

Termini come either from the force field's termini database (``.tdb`` menu, answered through
``-ter``) or — when the database defines no entry, as in AMBER — from the terminal residue
building blocks of the ``.r2b`` table (NALA/CALA...): pdb2gmx then asks and echoes nothing, so
the request is checked against the terminal blocks' charges and the realised termini are
verified from the generated atoms.

Coordinate tolerance: PDB stores 0.001 A (1e-4 nm), GRO 0.001 nm; one rounding
each side -> ``COORD_TOL_NM = 0.0006`` nm.
"""
from __future__ import annotations

import os
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from core.gromacs import checks as C
from core.gromacs import pdb_inspect as PI
from core.gromacs.models import (
    Check, GmxInvocation, OpStatus, ProteinChainRecord, ProteinTopologyRequest, ProteinTopologyResult, Violation,
)
from core.gromacs.runner import gmx_available, gmx_error_summary, gmx_version, run_gmx
from core.gromacs.staging import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.provenance import gromacs_data_prefix, sha256_file, simforge_version

COORD_TOL_NM = 0.0006
STAGED_PDB = "protein_in.pdb"
#: an unanswerable prompt makes pdb2gmx re-ask forever on EOF: bounded, and a timeout is a failure
PDB2GMX_TIMEOUT_S = 600.0

#: pdb2gmx's protonation menus (-lys/-arg/-asp/-glu), in prompt order: GROMACS-internal names
#: (index 0, index 1) mapped through the force field's .r2b to the RTP names it prints; the
#: default (no flag) state is what ``titratable=standard`` means.  Residues whose input name
#: encodes another state are reverted silently by GROMACS without the flag, so S6a refuses them.
TITRATABLE_MENU = {"LYS": ("LYSINE", ("LYSN", "LYS"), 1), "ARG": ("ARGININE", ("ARGN", "ARG"), 1),
                   "ASP": ("ASPARTIC ACID", ("ASP", "ASPH"), 0), "GLU": ("GLUTAMIC ACID", ("GLU", "GLUH"), 0)}
_POSRE_BLOCK = re.compile(r'(?:;[^\n]*\n)?#ifdef POSRES\n#include "[^"]+"\n#endif\n?')


# ═══════════════════════════════════════════════════════════════════════════════
# plan (pure)
# ═══════════════════════════════════════════════════════════════════════════════

@dataclass
class ProteinPlan:
    structure: PI.PdbStructure
    ff: PI.ForceFieldLibrary
    keep: Optional[set[int]]
    layout: Optional[PI.Layout] = None
    chains: list[PI.Chain] = field(default_factory=list)
    chain_of: dict[int, str] = field(default_factory=dict)
    his_generic: list[str] = field(default_factory=list)            # residue keys named HIS
    his_named: dict[str, str] = field(default_factory=dict)         # key -> state name in the input
    titratable_generic: list[str] = field(default_factory=list)
    titratable_named: dict[str, str] = field(default_factory=dict)
    ss_candidates: list[tuple[str, str, float, bool]] = field(default_factory=list)
    has_hydrogens: bool = False
    diagnostics: list[dict] = field(default_factory=list)
    #: residue identity is (chain, number, insertion code) — ``PdbResidue.key``.  GRO files and
    #: [ atoms ] resnr cannot carry insertion codes, so a chain containing any is renumbered
    #: sequentially in the staged input; ``out_num`` (residue index -> output number) is that
    #: explicit one-to-one mapping and every input <-> output correspondence goes through it
    out_num: dict[int, int] = field(default_factory=dict)
    by_key: dict[str, int] = field(default_factory=dict)            # residue key -> residue index (kept)

    def of(self, kind: str) -> list[dict]:
        return [d for d in self.diagnostics if d["kind"] == kind]

    def residue(self, key: str) -> Optional[PI.PdbResidue]:
        k = self.by_key.get(key)
        if k is not None:
            return self.structure.residues[k]
        return next((r for r in self.structure.residues if r.key == key), None)

    def num(self, key: str) -> int:
        """The output residue number of an input residue key."""
        return self.out_num[self.by_key[key]]

    @property
    def renumbered(self) -> dict[str, int]:
        """Input key -> output number for every residue whose number does not survive unchanged."""
        res = self.structure.residues
        return {res[k].key: n for k, n in self.out_num.items() if res[k].icode or res[k].resnum != n}


def titratable_options(ff: PI.ForceFieldLibrary, resname: str) -> list[Optional[str]]:
    """RTP names of the protonation menu of a generic titratable residue (None: not in this force field)."""
    _, internal, _ = TITRATABLE_MENU[resname]
    return [ff.building_block(n) for n in internal]


def titratable_default(ff: PI.ForceFieldLibrary, resname: str) -> Optional[str]:
    return titratable_options(ff, resname)[TITRATABLE_MENU[resname][2]]


def _diag(plan: ProteinPlan, kind: str, reason: str, residue: Optional[PI.PdbResidue] = None, **kw) -> None:
    d = {"kind": kind, "reason": reason, **kw}
    if residue is not None:
        d.update(chain=residue.chain or "_", residue_number=f"{residue.resnum}{residue.icode}", residue_name=residue.resname)
    plan.diagnostics.append(d)


def plan_protein(structure_pdb: Path, ff_dir: Path, altloc_policy: Optional[str] = None) -> ProteinPlan:
    """Everything the request must resolve, and everything that makes S6a refuse."""
    st = PI.read_pdb(Path(structure_pdb))
    data = gromacs_data_prefix()
    ff = PI.load_forcefield(Path(ff_dir), data)
    keep, alt_problems = PI.resolve_altloc(st, altloc_policy)
    plan = ProteinPlan(structure=st, ff=ff, keep=keep)
    if st.n_models > 1:
        _diag(plan, "unsupported", f"{st.n_models} MODEL records (multi-model input)")
    for p in alt_problems:
        _diag(plan, "decision", f"alternate locations: {p}")
    if keep is None:
        return plan
    lay = PI.classify_layout(st, ff, keep)
    plan.layout = lay
    if not lay.protein:
        _diag(plan, "unsupported", "no protein residue known to the force field")
        return plan
    for p in lay.problems:
        _diag(plan, "unsupported", p)
    plan.chains = PI.chains(st, lay.protein)
    plan.chain_of = {k: c.label for c in plan.chains for k in c.residues}
    seen: dict[str, int] = {}
    for k in lay.protein + lay.remainder + lay.waters:
        key = st.residues[k].key
        if key in seen:
            _diag(plan, "unsupported", f"residue identity {key} occurs more than once (chain, number and "
                  "insertion code do not identify one residue)", st.residues[k])
        seen.setdefault(key, k)
    plan.by_key = seen
    for k in lay.remainder + lay.waters:
        if st.residues[k].icode:
            _diag(plan, "unsupported", "insertion code in the non-protein remainder (GRO cannot carry it and the "
                  "remainder is copied unchanged)", st.residues[k])
    for ch in plan.chains:
        coded = any(st.residues[k].icode for k in ch.residues)
        first = st.residues[ch.residues[0]].resnum
        for i, k in enumerate(ch.residues):
            plan.out_num[k] = first + i if coded else st.residues[k].resnum
    ids = [c.label for c in plan.chains]
    if len(plan.chains) > 1 and (any(not st.residues[c.residues[0]].chain for c in plan.chains)
                                 or len(set(ids)) != len(ids) or any(any(ch.isdigit() for ch in i[1:]) for i in ids)):
        _diag(plan, "unsupported", f"chain identity is ambiguous (blank or repeated chain ids: {ids})")
    for ch in plan.chains:
        for b in PI.chain_breaks(st, ch, keep):
            _diag(plan, "unsupported", f"chain {ch.label}: {b}")
    for k in lay.waters:
        heavy = [st.atoms[i].name for i in st.residues[k].atoms if i in keep and not st.atoms[i].is_hydrogen]
        if heavy != ["O"] and heavy != ["OW"]:
            _diag(plan, "unsupported", f"water residue with heavy atoms {heavy} (one oxygen expected)",
                  st.residues[k])
        plan.out_num[k] = st.residues[k].resnum
    for p in PI.covalent_contacts(st, lay.protein, lay.remainder, keep):
        _diag(plan, "unsupported", f"protein/non-protein link: {p}")
    his_states = set(ff.histidine_states())
    for ch in plan.chains:
        for pos, k in enumerate(ch.residues):
            r = st.residues[k]
            bb = ff.building_block(r.resname)
            if r.resname == PI.HISTIDINE_GENERIC and bb is None and ff.histidine_states():
                bb = PI.HISTIDINE_GENERIC                    # generic HIS: its state is a policy decision
            if bb is None:
                _diag(plan, "unsupported", "residue unknown to the force field (no RTP entry / .r2b mapping); "
                      "S6a never parameterizes residues", r)
                continue
            if r.resname == PI.HISTIDINE_GENERIC:
                plan.his_generic.append(r.key)
            elif bb in his_states or r.resname in his_states:
                plan.his_named[r.key] = r.resname
            if r.resname in PI.TITRATABLE_GENERIC:
                plan.titratable_generic.append(r.key)
            else:
                for gen, (_, internal, d) in TITRATABLE_MENU.items():
                    other = internal[1 - d]
                    if r.resname == other or (bb is not None and bb == ff.building_block(other)
                                              and bb != ff.building_block(gen)):
                        plan.titratable_named[r.key] = r.resname
            check_bb = ff.histidine_states()[0] if bb == PI.HISTIDINE_GENERIC else bb
            missing, extra = PI.heavy_atom_problems(st, r, check_bb, ff, keep, c_terminal=pos == len(ch.residues) - 1)
            if missing:
                _diag(plan, "precondition", f"missing heavy atoms {missing} (RTP {check_bb})", r, atoms=missing)
            if extra:
                _diag(plan, "precondition", f"heavy atoms not in RTP {check_bb}: {extra}", r, atoms=extra)
    plan.has_hydrogens = any(st.atoms[i].is_hydrogen for k in lay.protein for i in st.residues[k].atoms if i in keep)
    plan.ss_candidates = PI.disulfide_candidates(st, lay.protein, plan.chain_of, keep)
    for a, b, d, same in plan.ss_candidates:
        if not same:
            _diag(plan, "unsupported", f"inter-chain disulfide candidate {a}-{b} ({d} nm): one moleculetype per "
                  "chain cannot represent it in S6a")
    return plan


def request_violations(plan: ProteinPlan, req: ProteinTopologyRequest) -> list[Violation]:
    """Applicability-aware: a choice is required exactly when the structure makes it arise."""
    V: list[Violation] = []
    ff = plan.ff
    if req.histidines == "not_applicable" and plan.his_generic:
        V.append(Violation(field="histidines", message=f"{len(plan.his_generic)} generic HIS residue(s) need a "
                           "histidine policy"))
    if req.histidines == "from_input_names" and plan.his_generic:
        V.append(Violation(field="histidines", message=f"from_input_names: {plan.his_generic[:6]} are generic HIS "
                           "(no state encoded)"))
    if req.histidines == "explicit":
        missing = sorted(set(plan.his_generic) - set(req.histidine_states))
        bad = {k: v for k, v in req.histidine_states.items() if v not in ff.histidine_states()}
        unknown = sorted(k for k in req.histidine_states if plan.residue(k) is None
                         or not plan.residue(k).resname.startswith("HI"))
        if missing:
            V.append(Violation(field="histidine_states", message=f"no state for {missing[:6]}"))
        if bad:
            V.append(Violation(field="histidine_states", message=f"not histidine states of {ff.name}: {bad}"))
        if unknown:
            V.append(Violation(field="histidine_states", message=f"not histidines in the structure: {unknown}"))
    if req.titratable == "not_applicable" and plan.titratable_generic:
        V.append(Violation(field="titratable", message=f"{len(plan.titratable_generic)} generic titratable "
                           "residue(s) need a protonation policy"))
    if plan.titratable_named:
        V.append(Violation(field="titratable", message=f"input residue names encode protonation states "
                           f"{dict(list(plan.titratable_named.items())[:6])}; pdb2gmx would silently revert them "
                           "to the default — rename them to the generic residue and state them in "
                           "titratable_states (titratable=explicit)"))
    for k in sorted({k for k in plan.titratable_generic
                     if titratable_default(ff, plan.residue(k).resname) is None}):
        V.append(Violation(field="titratable", message=f"{k}: the default protonation state of "
                           f"{plan.residue(k).resname} is not defined by {ff.name}"))
    if req.titratable == "explicit":
        for k, v in req.titratable_states.items():
            r = plan.residue(k)
            if r is None or r.resname not in PI.TITRATABLE_GENERIC or k not in plan.titratable_generic:
                V.append(Violation(field="titratable_states", message=f"{k} is not a generic titratable residue"))
            elif v not in [o for o in titratable_options(ff, r.resname) if o]:
                V.append(Violation(field="titratable_states", message=f"{k}: {v!r} is not a protonation state of "
                                   f"{r.resname} in {ff.name} ({[o for o in titratable_options(ff, r.resname) if o]})"))
    same = [c for c in plan.ss_candidates if c[3]]
    if req.disulfides == "not_applicable" and same:
        V.append(Violation(field="disulfides", message=f"{len(same)} disulfide candidate(s) need a policy"))
    if req.disulfides == "explicit":
        cand = {frozenset((a, b)) for a, b, _, s in same}
        for a, b in req.disulfide_pairs:
            if frozenset((a, b)) not in cand:
                V.append(Violation(field="disulfide_pairs", message=f"{a}-{b} is not a geometrically plausible "
                                   "intra-chain CYS SG pair"))
    if req.hydrogens == "preserve" and not plan.has_hydrogens:
        pass                                    # nothing to preserve: pdb2gmx builds them either way
    if plan.layout is not None and plan.layout.waters and not req.structural_water_model:
        V.append(Violation(field="structural_water_model", message=f"{len(plan.layout.waters)} structural water "
                           "residue(s) need a water model to build their hydrogens (the assembly target's "
                           "solvent.water_model)"))
    if plan.layout is not None and not plan.layout.waters and req.structural_water_model:
        V.append(Violation(field="structural_water_model", message="no structural water in the structure"))
    for ch in plan.chains:
        first, last = plan.structure.residues[ch.residues[0]], plan.structure.residues[ch.residues[-1]]
        if ff.terminal_blocks:
            for kind, r in (("start", first), ("end", last)):
                choice, menu = _terminus_choice(plan, req, ch, kind)
                if choice is None:
                    V.append(Violation(field="termini" if req.termini != "explicit" else "terminus_choices",
                                       message=f"chain {ch.label} {kind} {r.resname}: {ff.name} defines termini by "
                                       f"terminal building blocks {menu} (charge change "
                                       f"{ff.terminal_charge_delta(r.resname, kind)}); no {req.termini} terminus "
                                       + (f"{(req.terminus_choices.get(ch.label) or [None, None])[0 if kind == 'start' else 1]!r}"
                                          if req.termini == "explicit" else "") + " is available"))
            continue
        for kind, r in (("start", first), ("end", last)):
            menu = ff.terminus_menu(r.resname, kind)
            if req.termini == "neutral" and _neutral(menu, kind) is None:
                V.append(Violation(field="termini", message=f"chain {ch.label} {kind} {r.resname}: no neutral "
                                   f"terminus in {menu}"))
            if req.termini == "explicit":
                choice = req.terminus_choices.get(ch.label)
                name = None if choice is None else choice[0 if kind == "start" else 1]
                if name not in menu:
                    V.append(Violation(field="terminus_choices", message=f"chain {ch.label} {kind} {r.resname}: "
                                       f"{name!r} not in {menu}"))
    if req.altloc is None and plan.structure.altloc_atoms:
        V.append(Violation(field="altloc", message="alternate locations present; an altloc policy is required"))
    return V


def _charged(name: str, kind: str) -> bool:
    return "ZWITTERION" not in name and (name.endswith(("NH3+", "NH2+")) if kind == "start" else name.endswith("COO-"))


def _neutral(menu: list[str], kind: str) -> Optional[str]:
    ok = [m for m in menu if (m.endswith(("NH2", "-NH")) if kind == "start" else m.endswith("COOH"))]
    return ok[0] if len(ok) == 1 else None


def _terminus_choice(plan: ProteinPlan, req: ProteinTopologyRequest, ch: PI.Chain, kind: str) -> tuple[Optional[str], list[str]]:
    r = plan.structure.residues[ch.residues[0 if kind == "start" else -1]]
    ff = plan.ff
    if ff.terminal_blocks:
        # the terminus IS the terminal building block: the request selects nothing, it is checked
        name = req.histidine_states.get(r.key, r.resname) if req.histidines == "explicit" else r.resname
        block = ff.terminal_block(name, kind)
        delta = ff.terminal_charge_delta(name, kind)
        menu = [block] if block else ["None"]
        if req.termini == "charged":
            return (block if delta == (1.0 if kind == "start" else -1.0) else None), menu
        if req.termini == "neutral":
            return (block if delta == 0.0 else None), menu
        want = (req.terminus_choices.get(ch.label) or (None, None))[0 if kind == "start" else 1]
        return (want if want == menu[0] else None), menu
    menu = ff.terminus_menu(r.resname, kind)
    if req.termini == "charged":
        return next((m for m in menu if _charged(m, kind)), None), menu
    if req.termini == "neutral":
        return _neutral(menu, kind), menu
    return req.terminus_choices[ch.label][0 if kind == "start" else 1], menu


# ═══════════════════════════════════════════════════════════════════════════════
# primitive
# ═══════════════════════════════════════════════════════════════════════════════

def generate_protein_topology(structure_pdb: Path, request: ProteinTopologyRequest, output_dir: Path, prefix: str, *,
                              reuse: bool = False, overwrite: bool = False, execute: bool = True, gmx: str = "gmx",
                              provenance_path: Optional[Path] = None,
                              timeout_s: Optional[float] = None) -> ProteinTopologyResult:
    """``timeout_s`` (default ``PDB2GMX_TIMEOUT_S``) bounds the pdb2gmx process: a question the
    precomputed stdin does not answer makes it re-ask forever, which must end as FAILED.

    ``request.system_master=False`` (an existing system master describes the other components):
    the per-chain ITPs, position restraints and coordinates are the bundle; the master pdb2gmx
    must write is validated in staging and recorded by hash only — never promoted, so it can never
    compete with the system master.  Integrating the chains into that master is ASSEMBLE_TOPOLOGY's job."""
    pdb, out_dir = Path(structure_pdb), Path(output_dir)
    ffd = Path(request.forcefield_dir)
    res = ProteinTopologyResult(status=OpStatus.PRECONDITION_FAILED, request=request.model_dump(mode="json"),
                                forcefield=request.forcefield, forcefield_dir=str(ffd),
                                altloc_policy=request.altloc, simforge_version=simforge_version())
    V = res.preconditions
    if not pdb.is_file():
        V.append(Violation(field="structure", message=f"not found: {pdb}"))
        return res
    if pdb.suffix.lower() not in (".pdb", ".ent"):
        V.append(Violation(field="structure", message=f"UNSUPPORTED input format {pdb.suffix!r}: S6a generates "
                           "protein topologies from PDB only (chain / TER / altloc evidence is required)"))
        return res
    if not (ffd / "forcefield.itp").is_file() or ffd.name != f"{request.forcefield}.ff":
        V.append(Violation(field="forcefield_dir", message=f"{ffd} is not the {request.forcefield}.ff directory"))
        return res
    plan = plan_protein(pdb, ffd, request.altloc)
    res.diagnostics = plan.diagnostics
    res.disulfide_candidates = [list(c) for c in plan.ss_candidates]
    if plan.keep is not None:
        res.altloc_atoms_removed = len(plan.structure.atoms) - len(plan.keep)
    for d in plan.diagnostics:
        V.append(Violation(field=d["kind"], message=d["reason"] + (f" [{d['chain']}:{d['residue_number']} "
                                                                    f"{d['residue_name']}]" if "chain" in d else "")))
    if V:
        return res
    if not request.system_master and request.extra_includes:
        V.append(Violation(field="extra_includes", message="component mode writes no master topology"))
        return res
    V.extend(request_violations(plan, request))
    if V:
        return res
    names = _output_names(prefix, plan, request)
    outputs = {role: out_dir / name for role, name in names.items()}
    inputs = {"structure": pdb}
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("generate_protein_topology", res.request, inputs, outputs,
                             default_provenance_path(outputs["output_coordinates"]) if provenance_path is None
                             else Path(provenance_path), gmx_version(gmx))
        if doc is not None:
            return result_from_sidecar(ProteinTopologyResult, doc, Path(provenance_path) if provenance_path else
                                       default_provenance_path(outputs["output_coordinates"]))
        res.warnings.append(f"reuse not possible: {why}")
    prov = Path(provenance_path) if provenance_path else default_provenance_path(outputs["output_coordinates"])
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    if not gmx_available(gmx):
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.append(f"GROMACS binary '{gmx}' not found")
        return res
    res.inputs = [fingerprint("structure", pdb)]

    # ── staging input ───────────────────────────────────────────────────
    st = Staging(out_dir, "protein_topology")
    res.staging_dir = str(st.path)
    renames = dict(request.histidine_states if request.histidines == "explicit" else {})
    st.write(STAGED_PDB, _staged_pdb(plan, renames))

    # ── command + precomputed stdin ─────────────────────────────────────
    args = ["pdb2gmx", "-f", STAGED_PDB, "-o", names["output_coordinates"] if not plan.layout.remainder else
            "protein_only.gro", "-p", f"{prefix}.top", "-i", f"{prefix}_posre.itp", "-ff",
            request.forcefield, "-water", request.structural_water_model or "none", "-merge", "no",
            "-chainsep", "id_or_ter"]
    if request.hydrogens == "rebuild":
        args.append("-ignh")
    same = [c for c in plan.ss_candidates if c[3]]
    answers, prompts, expected_termini = _dialogue(plan, request, same)
    flags = sorted({plan.residue(k).resname for k in plan.titratable_generic}) if request.titratable == "explicit" else []
    args += [f"-{t.lower()}" for t in TITRATABLE_MENU if t in flags]
    if request.disulfides in ("none", "explicit") and same:
        args.append("-ss")
    if request.termini != "charged" and not plan.ff.terminal_blocks:
        args.append("-ter")
    res.termini_source = "terminal_blocks" if plan.ff.terminal_blocks else "termini_database"
    res.stdin = "".join(a + "\n" for a in answers)
    data = gromacs_data_prefix()
    if data is None or ffd.parent.resolve() != Path(data).resolve():
        # a project-local force field: pdb2gmx prefers the working directory over the library,
        # so the staging directory links exactly this one (never promoted, never ambiguous)
        os.symlink(ffd.resolve(), st.path / ffd.name, target_is_directory=True)
    r = run_gmx(args, stdin=res.stdin,             # empty stdin: an unexpected prompt hits EOF, never a terminal
                 gmx=gmx, cwd=st.path, timeout=PDB2GMX_TIMEOUT_S if timeout_s is None else timeout_s)
    inv = GmxInvocation(argv=[gmx, *args], stdin=res.stdin or None, returncode=r.returncode,
                        duration_s=round(r.duration_s, 3), gmx_version=r.gmx_version, stdout_tail=r.tail("stdout"),
                        stderr_tail=r.tail("stderr"), error_summary="" if r.ok else gmx_error_summary(r.stderr))
    res.invocations, res.gromacs_version = [inv], r.gmx_version
    output = (r.stdout or "") + "\n" + (r.stderr or "")
    if not r.ok:
        res.status = OpStatus.FAILED
        why = r.warnings[0] if r.returncode == 124 and r.warnings else inv.error_summary
        res.warnings.append(f"gmx pdb2gmx failed (no fallback is attempted): {why}")
        return res

    # ── echo == request ────────────────────────────────────────────────
    _check_echo(res, output, plan, request, expected_termini, prompts, same)

    # ── outputs: remainder splice, includes, posre ─────────────────────
    gro_name = names["output_coordinates"]
    prot_gro = st.path / ("protein_only.gro" if plan.layout.remainder else gro_name)
    if plan.layout.waters and prot_gro.is_file() and (st.path / f"{prefix}.top").is_file():
        _rename_structural_waters(prot_gro, st.path / f"{prefix}.top", plan)
    if plan.layout.remainder and prot_gro.is_file():
        (st.path / gro_name).write_text(_with_remainder(prot_gro, plan))
    if len(plan.chains) == 1 and (st.path / f"{prefix}.top").is_file():
        _split_single_chain(st.path, prefix, plan.chains[0].label)
    produced = {p.name for p in st.path.iterdir()}
    for role, name in names.items():
        res.checks.append(Check(name=f"produced:{role}", passed=name in produced, detail=name))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    _finalize_text(st.path, names if request.system_master else {**names, "pdb2gmx_master": f"{prefix}.top"},
                   request, ffd, out_dir, data)

    # ── postconditions ─────────────────────────────────────────────────
    _postconditions(res, plan, request, st.path, names, out_dir, data, f"{prefix}.top")
    if not request.system_master:
        res.pdb2gmx_master_sha256 = sha256_file(st.path / f"{prefix}.top")
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    res.residue_numbering = plan.renumbered
    mapping = {name: (role, outputs[role]) for role, name in names.items()}
    return commit(res, st, mapping, prov)


def _output_names(prefix: str, plan: ProteinPlan, req: ProteinTopologyRequest) -> dict[str, str]:
    """Promoted bundle: coordinates, one component ITP (+ restraints) per chain, and the protein
    master only when it is to be the system master."""
    names = {"output_coordinates": f"{prefix}.gro"}
    if req.system_master:
        names["output_topology"] = f"{prefix}.top"
    for ch in plan.chains:
        names[f"chain_topology:{ch.label}"] = f"{prefix}_Protein_chain_{ch.label}.itp"
        if req.posre:
            names[f"position_restraints:{ch.label}"] = f"{prefix}_posre_Protein_chain_{ch.label}.itp"
    return names


def _split_single_chain(stage: Path, prefix: str, label: str) -> None:
    """pdb2gmx writes a lone chain inline in the master; move it to its own component ITP (and
    its restraints to the per-chain name) so one chain = one ITP regardless of the chain count."""
    top = stage / f"{prefix}.top"
    text = top.read_text()
    a = text.index("[ moleculetype ]")
    b = re.search(r"(?m)^\[\s*system\s*\]", text).start()
    w = re.search(r"(?m)^; Include water topology", text[a:b])       # pdb2gmx -water <model>
    if w is not None:
        b = a + w.start()
    itp_name, posre_old, posre_new = (f"{prefix}_Protein_chain_{label}.itp", f"{prefix}_posre.itp",
                                      f"{prefix}_posre_Protein_chain_{label}.itp")
    body = text[a:b].rstrip() + "\n"
    if (stage / posre_old).is_file():
        os.replace(stage / posre_old, stage / posre_new)
        body = body.replace(f'#include "{posre_old}"', f'#include "{posre_new}"')
    (stage / itp_name).write_text(body)
    top.write_text(text[:a] + f'#include "{itp_name}"\n\n' + text[b:])


def _staged_pdb(plan: ProteinPlan, renames: dict[str, str]) -> str:
    st, keep = plan.structure, plan.keep
    lines = []
    for ch in plan.chains:
        for k in ch.residues:
            r = st.residues[k]
            new = renames.get(r.key)
            num = plan.out_num[k]
            for i in r.atoms:
                if i not in keep:
                    continue
                line = st.atoms[i].line.ljust(54)
                line = line[:16] + " " + line[17:]                     # altloc resolved: blank it
                line = line[:22] + f"{num:4d} " + line[27:]           # explicit numbering, no insertion code
                if new:
                    line = line[:17] + f"{new:<4s}" + line[21:]       # columns 18-21 (4-char names fit)
                lines.append(line)
        lines.append("TER")
    for k in plan.layout.waters:
        for i in st.residues[k].atoms:
            if i in keep:
                line = st.atoms[i].line.ljust(54)
                lines.append(line[:16] + " " + line[17:])
    if plan.layout.waters:
        lines.append("TER")
    head = [plan.structure.cryst1] if plan.structure.cryst1 else []
    return "\n".join(head + lines + ["END"]) + "\n"


def _dialogue(plan: ProteinPlan, req, same) -> tuple[list[str], list[tuple], list[tuple]]:
    """The precomputed answers and the exact prompt sequence they answer.

    pdb2gmx asks per chain, in this order: protonation menus (LYS, ARG, ASP, GLU, each in residue
    order, numbered 1-based within the chain), disulfide links among the chain's SG pairs, then
    the start and end terminus.  The same sequence is read back from the output and must match."""
    answers: list[str] = []
    prompts: list[tuple] = []
    expected_termini: list[tuple] = []
    st, ff = plan.structure, plan.ff
    for ch in plan.chains:
        if req.titratable == "explicit":
            present = {plan.residue(k).resname for k in plan.titratable_generic}
            for gen, (label, _, d) in TITRATABLE_MENU.items():
                if gen not in present:
                    continue
                for pos, k in enumerate(ch.residues, 1):
                    r = st.residues[k]
                    if r.resname != gen:
                        continue
                    want = req.titratable_states.get(r.key) or titratable_default(ff, gen)
                    answers.append(str(titratable_options(ff, gen).index(want)))
                    prompts.append(("titratable", label, pos))
        if req.disulfides in ("none", "explicit") and same:
            wanted = {frozenset(p) for p in req.disulfide_pairs} if req.disulfides == "explicit" else set()
            for a, b, _, _ in same:
                if plan.chain_of[next(i for i, r in enumerate(st.residues) if r.key == a)] != ch.label:
                    continue
                answers.append("y" if frozenset((a, b)) in wanted else "n")
                prompts.append(("disulfide", plan.num(a), plan.num(b)))
        for kind in ("start", "end"):
            choice, menu = _terminus_choice(plan, req, ch, kind)
            expected_termini.append((ch.label, kind, choice))
            if req.termini != "charged" and not ff.terminal_blocks:
                answers.append(str(menu.index(choice)))
                prompts.append(("terminus", kind, plan.out_num[ch.residues[0 if kind == "start" else -1]]))
    return answers, prompts, expected_termini


_PROMPT = re.compile(r"Which (LYSINE|ARGININE|ASPARTIC ACID|GLUTAMIC ACID|HISTIDINE) type do you want for residue "
                     r"(\d+)|Link \S+?-(\d+) \S+ and \S+?-(\d+) \S+ \(y/n\)|Select (start|end) terminus type for "
                     r"\S+?-(-?\d+)|Select start terminus type|Select end terminus type")


def _check_echo(res, output: str, plan: ProteinPlan, req, expected_termini, prompts, same) -> None:
    """What GROMACS asked and reported must be exactly what the request resolved."""
    Ck = res.checks.append
    seen = []
    for m in _PROMPT.finditer(output):
        if m.group(1):
            seen.append(("titratable", m.group(1), int(m.group(2))))
        elif m.group(3):
            seen.append(("disulfide", int(m.group(3)), int(m.group(4))))
        elif m.group(5):
            seen.append(("terminus", m.group(5), int(m.group(6))))
        else:
            seen.append(("unparsed", m.group(0)))
    # stdout and stderr are captured separately, so the interleaving of different prompt kinds is
    # not observable; each kind's sequence is (the per-chain kind order was verified on 2025 builds)
    by_kind = lambda seq: {k: [p for p in seq if p[0] == k] for k in ("titratable", "disulfide", "terminus", "unparsed")}
    Ck(Check(name="prompts_as_expected", passed=by_kind(seen) == by_kind(prompts),
             detail="every interactive question GROMACS asked was one the precomputed stdin answers, in order",
             values={"expected": [list(p) for p in prompts], "asked": [list(p) for p in seen]}))
    replaced = re.findall(r"Replaced \d+ residue[s]? named \S+ to the default \S+", output)
    Ck(Check(name="no_silent_residue_replacement", passed=not replaced, values={"replaced": replaced}))
    starts = re.findall(r"Start terminus (\S+)-(\S+): (\S+)", output)
    ends = re.findall(r"End terminus (\S+)-(\S+): (\S+)", output)
    links = re.findall(r"Linking (\S+?)-(\d+) \S+ and (\S+?)-(\d+) \S+", output)
    res.echo = [l.strip() for l in output.splitlines()
                if re.search(r"(Start|End) terminus |Linking |Will use |Replaced \d+ residue", l)]
    got_t = [(k, n) for k, n in zip(["start", "end"] * len(plan.chains),
                                    [x[2] for pair in zip(starts, ends) for x in pair])]
    want_t = [(kind, name) for _, kind, name in expected_termini]
    if plan.ff.terminal_blocks:
        # no terminus echo exists: the realised termini are verified from the generated atoms
        # (``terminal_blocks_realised`` in the postconditions); the echo must stay silent
        Ck(Check(name="no_terminus_echo", passed=not starts and not ends,
                 detail="terminal-block force field: pdb2gmx reports no terminus selection",
                 values={"start": starts, "end": ends}))
        for ch in plan.chains:
            s_ = next(n for c, k, n in expected_termini if c == ch.label and k == "start")
            e_ = next(n for c, k, n in expected_termini if c == ch.label and k == "end")
            res.chains.append(ProteinChainRecord(chain=ch.label, residues=len(ch.residues), start_terminus=s_,
                                                 end_terminus=e_))
    else:
        ok_t = len(starts) == len(ends) == len(plan.chains) and got_t == want_t
        Ck(Check(name="termini_as_requested", passed=ok_t, detail=f"requested {want_t}; GROMACS {got_t}"))
        for ch, s_, e in zip(plan.chains, starts, ends):
            res.chains.append(ProteinChainRecord(chain=ch.label, residues=len(ch.residues), start_terminus=s_[2],
                                                 end_terminus=e[2]))
    if req.disulfides == "geometric":                    # GROMACS linked on its own rule: it must equal ours
        want = Counter(frozenset((plan.num(a), plan.num(b))) for a, b, _, _ in same)
        got = Counter(frozenset((int(l[1]), int(l[3]))) for l in links)
        Ck(Check(name="geometric_links_match_candidates", passed=got == want,
                 detail=f"candidates {sorted(map(sorted, want.elements()))}; GROMACS {sorted(map(sorted, got.elements()))}"))
    his = re.findall(r"Will use (\S+) for residue (\d+)", output)
    if req.histidines != "hbond_network":
        Ck(Check(name="no_automatic_histidine_assignment", passed=not his, values={"assigned": his}))


def _residue_atoms(top, plan: ProteinPlan) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    for ch, (name, _) in zip(plan.chains, top.molecules):
        mt = top.moleculetype(name)
        if mt is None:
            continue
        by_nr: dict[int, set[str]] = {}
        for a in mt.atoms:
            by_nr.setdefault(a.resnr, set()).add(a.name)
        for k in ch.residues:
            if plan.out_num[k] in by_nr:
                out[plan.structure.residues[k].key] = by_nr[plan.out_num[k]]
    return out


_BACKBONE = frozenset({"N", "H", "CA", "HA", "C", "O"})


def state_of(ff: PI.ForceFieldLibrary, options, atoms: set[str]) -> Optional[str]:
    """The RTP entry (among ``options``) whose side chain the generated residue carries: the
    largest one whose non-backbone atoms are all present.  Residue names in the output are not
    evidence (pdb2gmx writes its internal names, e.g. LYS for OPLS LYSH); the atoms are."""
    fits = [o for o in options if o and set(ff.rtp.get(o, [])) - _BACKBONE <= atoms]
    return max(fits, key=lambda o: len(set(ff.rtp[o]) - _BACKBONE)) if fits else None


def _topology_disulfides(top, plan: ProteinPlan) -> list[tuple[str, str]]:
    out = []
    for ch, (name, _) in zip(plan.chains, top.molecules):
        mt = top.moleculetype(name)
        if mt is None:
            continue
        for i, j in mt.bonds:
            a, b = mt.atoms[i], mt.atoms[j]
            if a.name == "SG" and b.name == "SG":
                key_of = {plan.out_num[k]: plan.structure.residues[k].key for k in ch.residues}
                out.append((key_of[a.resnr], key_of[b.resnr]))
    return out


def _water_entry(top_path: Path) -> Optional[tuple[str, int, str]]:
    """(moleculetype, count, residue name) of the structural-water [ molecules ] entry pdb2gmx wrote."""
    from core.assembly.adapters.topology import clear_cache, parse_topology
    from core.assembly.classify import moleculetype_kind
    clear_cache()
    top = parse_topology(top_path, data_dir=gromacs_data_prefix())
    for name, n in top.molecules:
        mt = top.moleculetype(name)
        if mt is not None and moleculetype_kind(mt) == "water":
            return name, n, mt.atoms[0].resname
    return None


def _rename_structural_waters(prot_gro: Path, top_path: Path, plan: ProteinPlan) -> None:
    """pdb2gmx keeps the input residue name of waters (HOH) while the water moleculetype names its
    residue after itself (SOL): the structural-water residues (the trailing ones of pdb2gmx's
    output) take the moleculetype's residue name, so topology and coordinates agree atom by atom."""
    entry = _water_entry(top_path)
    if entry is None:
        return
    lines = prot_gro.read_text().splitlines()
    n = int(lines[1].split()[0])
    body = lines[2:2 + n]
    want = len(plan.layout.waters)
    seen, k = 0, len(body)
    last = None
    while k > 0 and seen <= want:
        key = body[k - 1][:10]
        if key != last:
            seen += 1
            last = key
        if seen > want:
            break
        k -= 1
    for j in range(k, len(body)):
        body[j] = body[j][:5] + f"{entry[2][:5]:<5s}" + body[j][10:]
    prot_gro.write_text("\n".join([lines[0], lines[1], *body, *lines[2 + n:]]) + "\n")


def _with_remainder(prot_gro: Path, plan: ProteinPlan) -> str:
    lines = prot_gro.read_text().splitlines()
    n = int(lines[1].split()[0])
    body = lines[2:2 + n]
    st = plan.structure
    serial = n
    for k in plan.layout.remainder:
        r = st.residues[k]
        for i in r.atoms:
            if i not in plan.keep:
                continue
            a = st.atoms[i]
            serial += 1
            x, y, z = a.xyz
            body.append(f"{a.resnum % 100000:5d}{a.resname[:5]:<5s}{a.name[:5]:>5s}{serial % 100000:5d}"
                        f"{x:8.3f}{y:8.3f}{z:8.3f}")
    return "\n".join([lines[0], f"{len(body):5d}", *body, lines[2 + n]]) + "\n"


def _finalize_text(stage: Path, names: dict[str, str], req, ffd: Path, out_dir: Path, data) -> None:
    """Force-field includes resolvable from the final location; requested extra includes;
    position restraints removed when not requested."""
    library = data is not None and ffd.parent.resolve() == Path(data).resolve()
    ff_rel = None if library else Path(os.path.relpath(ffd.resolve(), out_dir.resolve())).as_posix()
    for role, name in names.items():
        p = stage / name
        if not name.endswith((".top", ".itp")) or not p.is_file():
            continue
        text = p.read_text()
        if ff_rel:
            text = re.sub(r'#include "(?:[^"]*/)?' + re.escape(ffd.name) + r'/', f'#include "{ff_rel}/', text)
        if not req.posre:
            text = _POSRE_BLOCK.sub("", text)
        present = set(re.findall(r'(?m)^#include "([^"]+)"', text))
        extra = [inc for inc in req.extra_includes if inc not in present]
        if role == "output_topology" and extra:
            block = "".join(f'#include "{inc}"\n' for inc in extra)
            text = re.sub(r"(?m)^\[\s*system\s*\]", lambda m: block + "\n" + m.group(0), text, count=1)
        p.write_text(text)
    if not req.posre:
        for f in stage.glob("*posre*.itp"):
            f.unlink()


def _postconditions(res, plan: ProteinPlan, req, stage: Path, names, out_dir: Path, data, master: str) -> None:
    from core.assembly.adapters.topology import clear_cache, parse_topology
    from core.assembly.topology_alignment import align_declared, net_charge
    st, keep = plan.structure, plan.keep
    gro = C.read(stage / names["output_coordinates"])
    clear_cache()
    top = parse_topology(stage / master, project_root=out_dir.resolve(), data_dir=data)
    Ck = res.checks.append
    Ck(Check(name="includes_resolve", passed=not top.missing_includes, values={"missing": top.missing_includes}))
    used = {a.atype for n, _ in top.molecules if top.moleculetype(n) for a in top.moleculetype(n).atoms}
    undefined = sorted(t for t in used if t not in top.atomtypes)
    Ck(Check(name="atomtypes_resolve", passed=not undefined, values={"undefined": undefined[:8]}))
    Ck(Check(name="no_conflicting_atomtype_definitions", passed=not top.atomtype_redefinitions))
    n_rem = sum(1 for k in plan.layout.remainder for i in st.residues[k].atoms if i in keep)
    res.remainder_atoms = n_rem
    prot_atoms = gro.n_atoms - n_rem                       # pdb2gmx's part: protein chains + structural waters
    # the protein topology describes exactly the generated protein coordinates (the remainder is
    # another component, appended unchanged and described by its own topology)
    pgro = C.read(stage / "protein_only.gro") if n_rem else gro
    al = align_declared(top, pgro)
    Ck(Check(name="protein_topology_coordinates_consistent", passed=al.consistent and pgro.n_atoms == prot_atoms,
             detail=f"{al.status}: {al.detail}"))
    res.molecules = [[n, c] for n, c in top.molecules]
    from core.assembly.classify import moleculetype_kind
    chain_mols = [(n, c) for n, c in top.molecules
                  if top.moleculetype(n) is None or moleculetype_kind(top.moleculetype(n)) != "water"]
    water_mols = [(n, c) for n, c in top.molecules if (n, c) not in chain_mols]
    Ck(Check(name="one_moleculetype_per_chain", passed=len(chain_mols) == len(plan.chains)
             and all(c == 1 for _, c in chain_mols), values={"molecules": res.molecules,
                                                              "chains": [c.label for c in plan.chains]}))
    n_wat = len(plan.layout.waters)
    wat_res = [r for r in pgro.residues()][len(pgro.residues()) - n_wat:] if n_wat else []
    if n_wat or water_mols:
        w_in = [(st.residues[k], next(st.atoms[i] for i in st.residues[k].atoms if i in keep
                                      and not st.atoms[i].is_hydrogen)) for k in plan.layout.waters]
        ok_w = len(water_mols) == 1 and water_mols[0][1] == n_wat and len(wat_res) == n_wat
        worst_w = 0.0
        for (r_in, o_in), r_out in zip(w_in, wat_res):
            names_w = pgro.atomname[r_out.start:r_out.end]
            heavy = [j for j, nm in zip(range(r_out.start, r_out.end), names_w) if not PI.is_hydrogen_name(nm)]
            if len(heavy) != 1 or r_out.resnum != r_in.resnum:
                ok_w = False
                continue
            worst_w = max(worst_w, float(np.abs(pgro.coords[heavy[0]] - o_in.xyz).max()))
        res.structural_waters = {r_in.key: r_out.resnum for (r_in, _), r_out in zip(w_in, wat_res)}
        Ck(Check(name="structural_waters_preserved", passed=ok_w and worst_w <= COORD_TOL_NM,
                 detail="each structural water keeps its oxygen position and residue number; hydrogens built "
                        "by pdb2gmx with the requested water model; one water [ molecules ] entry",
                 values={"waters": n_wat, "molecules": [list(m) for m in water_mols],
                         "max_oxygen_deviation_nm": round(worst_w, 5), "model": req.structural_water_model}))
    if al.consistent:
        res.component_blocks = [{"moleculetype": blk.moleculetype, "topology": names[f"chain_topology:{ch.label}"],
                                 "start": blk.start, "end": blk.end} for ch, blk in zip(plan.chains, al.blocks)]
    for rec, (name, _), blk in zip(res.chains, top.molecules, al.blocks):
        rec.moleculetype, rec.atoms_out = name, blk.end - blk.start
        mt = top.moleculetype(name)
        rec.charge_e = None if mt is None else round(mt.total_charge, 4)
        rec.itp = names.get(f"chain_topology:{rec.chain}")
        rec.posre = names.get(f"position_restraints:{rec.chain}")
    # residue states and links as realised in the topology (the authority, not the echo)
    atoms_top = _residue_atoms(top, plan)
    want_tit = {}
    for k in plan.titratable_generic:
        gen = plan.residue(k).resname
        want_tit[k] = (req.titratable_states.get(k) if req.titratable == "explicit" else None) or \
            titratable_default(plan.ff, gen)
    got_tit = {k: state_of(plan.ff, titratable_options(plan.ff, plan.residue(k).resname), atoms_top.get(k, set()))
               for k in want_tit}
    res.titratable_renames = {k: v for k, v in got_tit.items() if v != titratable_default(plan.ff, plan.residue(k).resname)}
    Ck(Check(name="titratable_states_as_requested", passed=got_tit == want_tit,
             values={"mismatch": {k: [want_tit[k], got_tit[k]] for k in want_tit if want_tit[k] != got_tit[k]}}))
    his_keys = plan.his_generic + list(plan.his_named)
    res.histidines = {k: state_of(plan.ff, plan.ff.histidine_states(), atoms_top.get(k, set())) for k in his_keys}
    want_his = dict(plan.his_named)
    if req.histidines == "explicit":
        want_his.update(req.histidine_states)
    if req.histidines == "hbond_network":
        ok_his = all(res.histidines[k] in plan.ff.histidine_states() for k in his_keys) and \
            all(res.histidines[k] == v for k, v in plan.his_named.items())
    else:
        ok_his = all(res.histidines[k] == plan.ff.building_block(v) or res.histidines[k] == v
                     for k, v in want_his.items()) and set(want_his) == set(his_keys)
    if req.histidines == "hbond_network":                # the echo and the topology must tell the same story
        echoed = [m.group(1) for l in res.echo for m in [re.search(r"Will use (\S+) for residue", l)] if m]
        realised = [res.histidines[k] for k in plan.his_generic]
        Ck(Check(name="histidine_echo_matches_topology",
                 passed=[plan.ff.building_block(e) or e for e in echoed] == realised,
                 values={"echo": echoed, "topology": realised}))
    Ck(Check(name="histidine_states_as_requested", passed=ok_his, values={"policy": req.histidines,
                                                                          "states": res.histidines}))
    if plan.ff.terminal_blocks:
        realised, ok_tb = {}, True
        for ch, rec in zip(plan.chains, res.chains):
            for kind, k, want in (("start", ch.residues[0], rec.start_terminus),
                                  ("end", ch.residues[-1], rec.end_terminus)):
                r = st.residues[k]
                main = plan.ff.building_block(r.resname) or (plan.ff.histidine_states() or [r.resname])[0]
                if r.key in plan.his_named or r.key in plan.his_generic:
                    main = res.histidines.get(r.key) or main
                block = plan.ff.terminal_block(main, kind)
                have = atoms_top.get(r.key, set())
                tb, mb = set(plan.ff.rtp.get(block or "", [])), set(plan.ff.rtp.get(main, []))
                got = block if block and (tb - mb) <= have and not ((mb - tb) & have) else None
                realised[f"{ch.label}:{kind}"] = got
                ok_tb = ok_tb and got is not None and got == want
        Ck(Check(name="terminal_blocks_realised", passed=ok_tb,
                 detail="terminal-block force field: each chain end carries exactly its terminal building block's "
                        "atoms (and none of the main block's that the terminal block replaces)",
                 values={"realised": realised, "requested": {f"{c.chain}:{k}": (c.start_terminus if k == "start"
                                                                                else c.end_terminus)
                                                             for c in res.chains for k in ("start", "end")}}))
    got_ss = {frozenset(p) for p in _topology_disulfides(top, plan)}
    same = [c for c in plan.ss_candidates if c[3]]
    want_ss = ({frozenset((a, b)) for a, b, _, _ in same} if req.disulfides == "geometric" else
               {frozenset(p) for p in req.disulfide_pairs} if req.disulfides == "explicit" else set())
    res.disulfides = [sorted(p) for p in got_ss]
    Ck(Check(name="disulfides_as_requested", passed=got_ss == want_ss,
             detail="SG-SG bonds in the generated topology", values={"requested": sorted(map(sorted, want_ss)),
                                                                      "topology": sorted(map(sorted, got_ss))}))
    q = net_charge(top, al.blocks) if al.consistent else None
    res.net_charge_e = None if q is None else round(q, 4)

    # residue-level semantic mapping: same residues in the same order; heavy atoms by name
    # (terminal O/OXT -> force-field terminal names matched by coordinates), coordinates within COORD_TOL_NM
    wat_atoms = sum(r.end - r.start for r in wat_res)
    out_res = [r for r in gro.residues() if r.start < prot_atoms - wat_atoms]
    in_res = [st.residues[k] for ch in plan.chains for k in ch.residues]
    ok_count = len(out_res) == len(in_res)
    Ck(Check(name="residue_count_preserved", passed=ok_count, values={"in": len(in_res), "out": len(out_res)}))
    heavy_ok, worst, lost, created, h_in, h_out, h_lost = True, 0.0, [], [], 0, 0, []
    terminal_added: list[str] = []
    misplaced: list[str] = []
    last_of_chain = {ch.residues[-1] for ch in plan.chains}
    first_of_chain = {ch.residues[0] for ch in plan.chains}
    k_order = [k for ch in plan.chains for k in ch.residues]
    for k, ri, ro in zip(k_order, in_res, out_res):
        a_in = [st.atoms[i] for i in ri.atoms if i in keep]
        heavy_in = {plan.ff.translate(ri.resname, a.name): a.xyz for a in a_in if not a.is_hydrogen}
        hyd_in = {a.name for a in a_in if a.is_hydrogen}
        names_out = gro.atomname[ro.start:ro.end]
        xyz_out = gro.coords[ro.start:ro.end]
        heavy_out = {n: x for n, x in zip(names_out, xyz_out) if not PI.is_hydrogen_name(n)}
        hyd_out = {n for n in names_out if PI.is_hydrogen_name(n)}
        h_in += len(hyd_in)
        h_out += len(hyd_out)
        if plan.out_num[k] != ro.resnum:
            heavy_ok = False
            misplaced.append(f"{ri.key}->{ro.resnum}{ro.resname}")
        # C-terminal carboxyl oxygens are renamed by the terminus database (O/OXT -> O1/O2, OC1/OC2,
        # O/OT for COOH, ...): matched one-to-one by position instead of by name.  The only atom a
        # terminus may add is the second carboxyl oxygen when the input carried just O.
        core = set(heavy_in) | set(heavy_out)
        if k in last_of_chain:
            bb = plan.ff.building_block(ri.resname) or (plan.ff.histidine_states() or [ri.resname])[0]
            core = {n for n in plan.ff.rtp.get(bb, []) if not PI.is_hydrogen_name(n)} - {"O"}
        term_in = {n: x for n, x in heavy_in.items() if n not in core}
        term_out = {n: x for n, x in heavy_out.items() if n not in core}
        for n, x in heavy_in.items():
            if n in term_in:
                continue
            if n in heavy_out:
                worst = max(worst, float(np.abs(heavy_out[n] - x).max()))
            else:
                lost.append(f"{ri.key}:{n}")
        created += [f"{ri.key}:{n}" for n in heavy_out if n not in heavy_in and n not in term_out]
        free = dict(term_out)
        for n, x in term_in.items():
            m = min(free, key=lambda m: float(np.abs(free[m] - x).max()), default=None)
            d = 9.9 if m is None else float(np.abs(free[m] - x).max())
            if d > COORD_TOL_NM:
                lost.append(f"{ri.key}:{n}")
            else:
                worst = max(worst, d)
                del free[m]
        if free and not (len(term_in) == 1 and len(free) == 1):
            created += [f"{ri.key}:{n}" for n in free]
        elif free:
            terminal_added.append(f"{ri.key}:{next(iter(free))}")
        if req.hydrogens == "preserve" and k not in first_of_chain and k not in last_of_chain:
            h_lost += [f"{ri.key}:{n}" for n in sorted(hyd_in - hyd_out)]
    res.heavy_atoms = sum(1 for k in plan.layout.protein for i in st.residues[k].atoms
                          if i in keep and not st.atoms[i].is_hydrogen)
    res.hydrogens_in, res.hydrogens_out = h_in, h_out
    Ck(Check(name="heavy_atoms_preserved", passed=ok_count and heavy_ok and not lost and not created
             and worst <= COORD_TOL_NM,
             detail="residue order, heavy-atom identity and coordinates (terminal oxygens matched by position)",
             values={"lost": lost[:8], "created": created[:8], "terminal_oxygens_added": terminal_added,
                     "residue_mapping_mismatch": misplaced[:8], "renumbered": plan.renumbered,
                     "max_deviation_nm": round(worst, 5),
                     "tolerance_nm": COORD_TOL_NM}))
    if req.hydrogens == "preserve":
        Ck(Check(name="input_hydrogens_preserved", passed=not h_lost,
                 detail="every input hydrogen of non-terminal residues kept (no silent rebuild)",
                 values={"lost": h_lost[:8], "in": h_in, "out": h_out}))
    # the non-protein remainder must be unchanged
    if n_rem:
        rem_out = list(zip(gro.resname[prot_atoms:], gro.atomname[prot_atoms:], gro.coords[prot_atoms:]))
        rem_in = [(st.atoms[i].resname[:5], st.atoms[i].name[:5], st.atoms[i].xyz)
                  for k in plan.layout.remainder for i in st.residues[k].atoms if i in keep]
        same = len(rem_in) == len(rem_out) and all(a[0] == b[0] and a[1] == b[1] and
                                                   float(np.abs(a[2] - b[2]).max()) <= COORD_TOL_NM
                                                   for a, b in zip(rem_in, rem_out))
        Ck(Check(name="remainder_unchanged", passed=same, values={"atoms": n_rem}))
    if not req.posre:
        posre_left = [i["spec"] for i in top.includes if "posre" in i["spec"]]
        Ck(Check(name="no_position_restraints", passed=not posre_left, values={"left": posre_left}))
