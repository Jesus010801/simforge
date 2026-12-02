# protein_small — S6a protein-topology fixtures

Small fragments cut from local structures (ATOM records verbatim except the noted renumbering), one
`TER` per chain:

| file | source | content |
|---|---|---|
| `single_his.pdb` | PTP1B (`PTP1B_clean_noAlt.pdb`) A:20–30 | 1 chain, 11 residues, one generic HIS (A:25), LYS-free, ARG/ASP/GLU present, no hydrogens |
| `two_chains.pdb` | HMG-CoA reductase (`HMGCoA.pdb`) A:462–468 + B:462–470 | 2 chains, no HIS, no CYS, no hydrogens |
| `disulfide.pdb` | DPP4 (`DPP4.pdb`) A:326–341 | 1 chain, CYS328–CYS339 SG–SG 0.205 nm (one disulfide candidate) |
| `insertion_codes.pdb` | `two_chains.pdb` chain A, renumbered | residues 462, 463, 464, 464A, 464B, 467, 467A — ILE 467 and ILE 467A share number and name, so only the insertion code distinguishes them |

Termini of a fragment are ordinary chain termini; no residue is modified.
Variants (altloc, MODEL, hydrogens, ligand remainder, interleaving, ...) are
derived from these inside the tests.
