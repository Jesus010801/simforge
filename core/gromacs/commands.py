"""Pure, deterministic GROMACS argv builders (no I/O, no execution).

Every path is a fixed staging-relative name so the same request always yields
the same argv, independent of where the project lives.  The ``gmx`` binary is
prepended by the runner.
"""
from __future__ import annotations

from core.gromacs.models import BoxRequest

# fixed staging names
IN_GRO = "input.gro"
OUT_GRO = "output.gro"
TOPOL = "topol.top"
IONS_MDP = "ions.mdp"
IONS_TPR = "ions.tpr"
GENION_NDX = "genion_solvent.ndx"

_BT = {"rectangular": "triclinic", "cubic": "cubic", "dodecahedron": "dodecahedron",
       "octahedron": "octahedron"}


def _f(x: float) -> str:
    return format(float(x), ".5f")


def editconf_args(req: BoxRequest, translation_nm=(0.0, 0.0, 0.0)) -> list[str]:
    """``-box`` makes ``gmx editconf`` centre the system implicitly unless ``-noc`` is given,
    and ``-translate`` is silently ignored while centring.  Vector mode therefore ALWAYS
    emits ``-noc -translate tx ty tz`` with the placement computed by SimForge."""
    args = ["editconf", "-f", IN_GRO, "-o", OUT_GRO, "-bt", _BT[req.box_type]]
    if req.mode == "vectors":
        args += ["-box", *(_f(v) for v in req.vectors_nm), "-noc",
                 "-translate", *(format(float(t), ".6f") for t in translation_nm)]
    else:
        args += ["-d", _f(req.distance_nm), "-c"]
    return args


def solvate_args(water_template: str) -> list[str]:
    return ["solvate", "-cp", IN_GRO, "-cs", water_template, "-o", OUT_GRO, "-p", TOPOL]


def grompp_args(maxwarn: int) -> list[str]:
    return ["grompp", "-f", IONS_MDP, "-c", IN_GRO, "-p", TOPOL, "-o", IONS_TPR, "-maxwarn", str(int(maxwarn))]


def genion_args(*, cation: str, anion: str, cation_charge: int, anion_charge: int, neutralize: bool,
                concentration: float | None, seed: int) -> tuple[list[str], str]:
    """``(args, stdin)``.  The solvent group is the single group of a private,
    generated index file, so the selection is ``0`` by construction — never an
    installation-dependent default group number.  (With ``-p`` genion locates the
    ``[ molecules ]`` line to decrement by that group's *name*, so the group is
    named after the solvent moleculetype: see ``index_file``.)"""
    args = ["genion", "-s", IONS_TPR, "-n", GENION_NDX, "-o", OUT_GRO, "-p", TOPOL,
            "-pname", cation, "-pq", str(int(cation_charge)), "-nname", anion, "-nq", str(int(anion_charge)),
            "-seed", str(int(seed))]
    if neutralize:
        args.append("-neutral")
    if concentration:
        args += ["-conc", _f(concentration)]
    return args, "0\n"


#: SimForge's default ionization protocol: the electrostatics of the established
#: membrane/channel workflow (PME, 1.0 nm cut-offs, Verlet, full PBC).  genion
#: itself does not integrate, but the run input keeps the protocol's physics —
#: it is never weakened to avoid a grompp warning.
DEFAULT_IONS_MDP = ("; SimForge default ionization protocol (run input for gmx genion)\n"
                    "integrator    = steep\n"
                    "nsteps        = 0\n"
                    "cutoff-scheme = Verlet\n"
                    "pbc           = xyz\n"
                    "coulombtype   = PME\n"
                    "rcoulomb      = 1.0\n"
                    "rvdw          = 1.0\n")


def parse_mdp(text: str) -> dict[str, str]:
    """``key = value`` pairs, keys normalized (lower case, ``_`` -> ``-``)."""
    out: dict[str, str] = {}
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            out[k.strip().lower().replace("_", "-")] = v.strip()
    return out


def with_include_path(mdp_text: str, include_dirs: list[str]) -> str:
    """Add the topology's directory to the ``include`` search path — the only
    change ever made to an MDP.  Existing include flags are kept first."""
    flags = " ".join(f"-I{d}" for d in include_dirs)
    lines = mdp_text.splitlines()
    for k, raw in enumerate(lines):
        key = raw.split(";", 1)[0].split("=", 1)[0].strip().lower()
        if key == "include" and "=" in raw:
            existing = raw.split(";", 1)[0].split("=", 1)[1].strip()
            lines[k] = f"include       = {(existing + ' ' + flags).strip()}"
            return "\n".join(lines) + "\n"
    return mdp_text.rstrip("\n") + f"\n; added by SimForge: resolve relative #include files\ninclude       = {flags}\n"


def index_file(group_name: str, start_1based: int, end_1based: int, per_line: int = 15) -> str:
    """One-group index; ``group_name`` must be the solvent moleculetype name."""
    ids = list(range(start_1based, end_1based + 1))
    lines = [f"[ {group_name} ]"]
    for k in range(0, len(ids), per_line):
        lines.append(" ".join(str(i) for i in ids[k:k + per_line]))
    return "\n".join(lines) + "\n"
