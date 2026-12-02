"""``grompp_preflight`` — read-only GROMACS preprocessing check of one exact system.

    preconditions (files, topology <-> coordinates by the S1 rule, known warning
    categories) -> private staging directory OUTSIDE the project ->
    ``gmx grompp`` on the caller's own GRO / TOP (so every relative #include
    resolves from its real location) with the caller's MDP verbatim (only the
    ``include`` search path is added) -> semantic warning policy -> discard
    the staging TPR

The user's coordinate, topology and MDP files are never written (verified by
hash).  ``-maxwarn`` is exactly the number of *expected* warning categories
named in the request; any unexpected or missing warning fails the preflight
(``checks.evaluate_warning_policy``, the S2 semantic policy).  There is no
default MDP: the run input is an explicit scientific choice of the caller.

``SUCCEEDED`` here means "the system passes preprocessing"; nothing is
promoted and no output file is produced.
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Optional

from pydantic import BaseModel, Field

from core.assembly.topology_alignment import net_charge
from core.gromacs import checks as C
from core.gromacs.commands import parse_mdp, with_include_path
from core.gromacs.models import Check, GmxInvocation, GromppWarningPolicy, OperationResult, OpStatus, Violation
from core.gromacs.runner import gmx_available, gmx_version
from core.gromacs.staging import Staging, fingerprint, run_staged
from core.provenance import sha256_file, simforge_version

PREFLIGHT_MDP = "preflight.mdp"
PREFLIGHT_TPR = "preflight.tpr"
MDOUT = "mdout.mdp"
#: GROMACS emits one Ewald net-charge warning for both situations; the preflight
#: separates them by decomposing q = integral balance + fractional residue:
#:   net_charge_residual          — integral balance 0 AND |residue| <= the precision bound
#:                                  (rounded partial charges; reported, never altered)
#:   net_charge_before_ionization — anything else (an integral imbalance, e.g. a missing
#:                                  counterion, or a fraction too large to be rounding)
#: The residual category is never a tolerance for an incorrectly neutralized system.
NET_CHARGE_RESIDUAL = "net_charge_residual"
#: numerical-precision bound for the residue of rounded partial charges (not a protocol value)
RESIDUAL_CHARGE_TOLERANCE_E = 0.01


def split_net_charge(q: float) -> tuple[int, float]:
    """``(integral ion balance, fractional residue)`` with ``q = integral + residue``."""
    integral = int(round(q))
    return integral, q - integral


def is_precision_residual(q, tolerance_e: float = RESIDUAL_CHARGE_TOLERANCE_E) -> bool:
    if q is None:
        return False
    integral, residue = split_net_charge(q)
    return integral == 0 and abs(residue) <= tolerance_e
KNOWN_WARNING_CATEGORIES = frozenset({C.NET_CHARGE_BEFORE_IONIZATION, NET_CHARGE_RESIDUAL})


class PreflightRequest(BaseModel):
    """``mdp``: the run input to preprocess with (path; required — no default protocol).
    ``expected_warnings``: semantic warning categories that are allowed *and required*."""
    mdp: str
    expected_warnings: list[str] = Field(default_factory=list)
    residual_charge_tolerance_e: float = RESIDUAL_CHARGE_TOLERANCE_E


class PreflightResult(OperationResult):
    operation: str = "grompp_preflight"
    mdp_source: Optional[str] = None
    coulombtype: Optional[str] = None
    n_atoms: Optional[int] = None
    net_charge_e: Optional[float] = None
    net_charge_integral_e: Optional[int] = None          # integral ion balance
    net_charge_residual_e: Optional[float] = None        # fractional residue (reported, never altered)
    grompp_warning_policy: Optional[GromppWarningPolicy] = None
    notes: list[str] = Field(default_factory=list)            # GROMACS NOTE headers (diagnostic)
    diagnostics: list[str] = Field(default_factory=list)


def grompp_preflight(coordinates: Path, topology: Path, request: PreflightRequest, *, gmx: str = "gmx",
                     workdir: Optional[Path] = None) -> PreflightResult:
    gro, top, mdp = Path(coordinates).resolve(), Path(topology).resolve(), Path(request.mdp).resolve()
    res = PreflightResult(status=OpStatus.PRECONDITION_FAILED, request=request.model_dump(mode="json"),
                          mdp_source=str(mdp), simforge_version=simforge_version(),
                          staged_files={PREFLIGHT_MDP: "caller MDP (+ include search path only)",
                                        PREFLIGHT_TPR: "preprocessed run input (discarded)",
                                        MDOUT: "grompp processed parameters (discarded)"})
    V = res.preconditions
    inputs = {"coordinates": gro, "topology": top, "mdp": mdp}
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    unknown = sorted(set(request.expected_warnings) - KNOWN_WARNING_CATEGORIES)
    if unknown:
        V.append(Violation(field="expected_warnings", message=f"unknown warning categories {unknown} "
                           f"(known: {sorted(KNOWN_WARNING_CATEGORIES)})"))
    if V:
        return res
    view = C.read(gro)
    topo = C.load_topology(top, top.parent)
    res.n_atoms = view.n_atoms
    if topo.missing_includes:
        V.append(Violation(field="topology", message=f"unresolved #include {topo.missing_includes} "
                           f"from {top.parent}"))
    chk, al = C.alignment_check("topology_coordinates_consistent", topo, view)
    res.checks.append(chk)
    if not chk.passed:
        V.append(Violation(field="topology", message=f"topology does not reproduce the coordinates ({chk.detail})"))
    if V:
        return res
    q = net_charge(topo, al.blocks)
    res.net_charge_e = None if q is None else round(q, 4)
    if q is not None:
        integral, residue = split_net_charge(q)
        res.net_charge_integral_e, res.net_charge_residual_e = integral, round(residue, 6)
    mdp_text = mdp.read_text()
    res.coulombtype = parse_mdp(mdp_text).get("coulombtype")
    # the S2 classifier names the Ewald net-charge warning by its text; which semantic
    # category it is depends on q: only the matching requested category may accept it
    residual = is_precision_residual(q, request.residual_charge_tolerance_e)
    semantic = NET_CHARGE_RESIDUAL if residual else C.NET_CHARGE_BEFORE_IONIZATION
    family = {C.NET_CHARGE_BEFORE_IONIZATION, NET_CHARGE_RESIDUAL}
    as_text = [C.NET_CHARGE_BEFORE_IONIZATION if c == semantic else
               (f"{c} (inapplicable: net charge {q})" if c in family else c)     # can never be matched
               for c in request.expected_warnings]
    policy = GromppWarningPolicy(coulombtype=res.coulombtype, maxwarn_used=len(request.expected_warnings),
                                 expected=as_text)
    res.grompp_warning_policy = policy
    args = ["grompp", "-f", PREFLIGHT_MDP, "-c", str(gro), "-p", str(top), "-o", PREFLIGHT_TPR, "-po", MDOUT,
            "-maxwarn", str(policy.maxwarn_used)]
    res.invocations = [GmxInvocation(argv=[gmx, *args])]
    if not gmx_available(gmx):
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.append(f"GROMACS binary '{gmx}' not found")
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]
    before = {r: sha256_file(p) for r, p in inputs.items()}

    st = Staging(Path(workdir) if workdir else Path(tempfile.gettempdir()), "preflight")
    st.write(PREFLIGHT_MDP, with_include_path(mdp_text, [str(top.parent)]))
    res.staging_dir = str(st.path)
    r, inv = run_staged(args, st, gmx=gmx)
    res.invocations, res.gromacs_version = [inv], inv.gmx_version or gmx_version(gmx)
    output = (r.stdout or "") + "\n" + (r.stderr or "")
    C.evaluate_warning_policy(policy, output)
    policy.expected = list(request.expected_warnings)
    for w in policy.observed:                                # report the semantic category
        if w.category == C.NET_CHARGE_BEFORE_IONIZATION:
            w.category = semantic
    res.notes = [l.strip() for l in output.splitlines() if C._ANY_HEAD.match(l.strip()) and l.strip().startswith("NOTE")]
    res.checks.append(Check(
        name="grompp_warning_policy", passed=bool(policy.passed),
        detail=f"maxwarn {policy.maxwarn_used}; expected {policy.expected}; observed "
               f"{[w.category for w in policy.observed]}; unexpected {[w.category for w in policy.unexpected]}"))
    res.checks.append(Check(name="grompp_succeeded", passed=r.ok, detail=inv.error_summary))
    res.checks.append(Check(name="run_input_written", passed=(st.path / PREFLIGHT_TPR).is_file()))
    after = {role: sha256_file(p) for role, p in inputs.items()}
    res.checks.append(Check(name="inputs_unchanged", passed=after == before,
                            detail="coordinates, topology and MDP are byte-identical after preprocessing"))
    fatal_first = not r.ok and not policy.unexpected       # a fatal error, not a warning, stopped grompp
    if fatal_first:
        res.diagnostics.append(f"gmx grompp failed: {inv.error_summary}")
    if not policy.passed:
        res.diagnostics += [f"unexpected warning [{w.location}]: {w.text}" for w in policy.unexpected]
        missing = list(policy.expected)
        for w in policy.observed:
            if w.accepted and w.category in missing:
                missing.remove(w.category)
        res.diagnostics += [f"expected warning not emitted: {m}" for m in missing]
    if not r.ok and not fatal_first:
        res.diagnostics.append(f"gmx grompp failed: {inv.error_summary}")
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED                        # staging kept for diagnosis
        return res
    st.discard()
    res.staging_dir = None
    res.status = OpStatus.SUCCEEDED
    return res
