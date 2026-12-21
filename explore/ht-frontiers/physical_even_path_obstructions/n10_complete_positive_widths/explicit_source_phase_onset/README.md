# Explicit positive-source phase at the compact-source cutoff

Run the exact stored checks with only Python 3:
```
bash run.sh smoke
```
This checks the pinned **directed limiting coefficient interval**, the small exact rates, all inequalities used in the root-count proof, and the independent finite-count crossing at r≥359. It does not recompute the upstream limiting coefficient enclosure. See PROOF.md and FINITE_COUNTS.md.

To independently generate both exact compact-majorant rate tables from the 32 old determinant controls, install SymPy and run:
```
bash run.sh regenerate-rates
```
The executable is a small, one-core old geometric coefficient bound. It does not compute any new physical source lattice or any full signed integral. Every input to the numerical phase tests is an exact rational interval; the limiting box SHA is checked directly in both phase and finite-count scripts. The r≥2^63 result bounds physical positive-source roots for all positive g at a conservative sufficient count; it does not assign a physical order of onset. The finite-count crossing is a separate existence statement with an exact fixed-source sign anchor, independent of that asymptotic bound. It does not settle arbitrary-root topology for r=2,…,358.

All paths are relative to this directory. Original HT source repository: https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams.
