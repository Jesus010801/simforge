# gromacs_tiny — minimal system for `core.gromacs` integration tests

Isolates `set_box`, `solvate` and `add_ions`; topology generation is **not**
re-run by the tests.

| item | value |
|---|---|
| composition | one peptide, Lys–Arg–Ile (residues 14–16 of chain A of the R2 channel used in the MEUG study), 68 atoms |
| termini | pdb2gmx defaults: NH3+ / COO- |
| net charge | **+2.000 e** (exercises neutralization) |
| force field | `oplsaa` (GROMACS share directory) |
| water model in topology | `tip3p` (`#include "oplsaa.ff/tip3p.itp"`; 3-site, `SOL` = OW HW1 HW2) |
| ions in topology | `oplsaa.ff/ions.itp` (`NA`, `CL`) |
| box | 5 × 5 × 5 nm (from the input PDB; tests set their own box explicitly) |
| generated with | GROMACS 2025.2 |

Generation (once; the files are versioned):

```bash
# heavy+H atoms of residues 14-16 from R2_MEUG_M2_hydrogenated.gro -> window.gro
gmx editconf -f window.gro -o window.pdb
gmx pdb2gmx -f window.pdb -o tiny.gro -p topol.top -i posre.itp \
            -ff oplsaa -water tip3p -ignh
```

Machine-specific header comments (user, host, date, working directory,
executable path) were removed from `topol.top`/`posre.itp`; no topology content
was changed.  Note the deliberate placement/model split exercised by the tests:
water is *placed* from `spc216.gro` while its interactions come from the
topology's 3-site `tip3p` moleculetype.
