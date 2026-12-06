# Two-loop lifts of local operators in three-dimensional holomorphic–topological gauge theory

[Manuscript (10 pages)](paper.pdf) · [LaTeX source](paper.tex) · [Internal review and replay](verification/REVIEW.md)

At spin five and zero monopole charge, consider the holomorphic–topological twist of three-dimensional $\mathcal N=2$ gauge theory with complexified group $\mathrm{GL}(2)$, one fundamental chiral multiplet, and zero superpotential. At zero Chern–Simons level the gauge-invariant complex contains 488 cochains. Write $R$ for the charge and $d_2$ for the two-loop differential on classical cohomology.

| $R$ | Classical classes | Incoming rank of $d_2$ | Outgoing rank of $d_2$ | Perturbative classes |
|---:|---:|---:|---:|---:|
| 1 | 5 | 0 | 3 | 2 |
| 2 | 10 | 3 | 1 | 6 |
| 3 | 1 | 1 | 0 | 0 |

All other degrees vanish in classical cohomology. Each surviving representative contains at most three dual fields. An $n$-loop term consumes $n$ dual fields, and the real Gaussian kills odd orders. This gives eight classes over formal Laurent series in $\hbar$. Over $\mathbb C[[\hbar]]$ the four two-loop pairs also give three copies of $\mathbb C[[\hbar]]/(\hbar^2)$ at $R=2$ and one at $R=3$. [Relative matrices](verification/relative_complex.json)

Including the two constant-ghost classes $\operatorname{tr}c$ and $\operatorname{tr}(c^3)$ multiplies the relative charge polynomial $2x+6x^2$ by $(1+x)(1+x^3)$, where $x$ counts $R$. This gives 32 perturbative absolute classes. [Corrected representatives](verification/closed_lifts.json) · [Explicit lifted product and diagonal detector](verification/spin_five_witness.json)

For the classical Chern–Simons form $k(X,Y)=s_1\operatorname{tr}(XY)+s_2\operatorname{tr}(X)\operatorname{tr}(Y)$, every $(s_1,s_2)\ne(0,0)$ gives the same relative graded dimensions $2,6$ at this spin. Polynomial identities between maximal minors cover all finite $s_2/s_1$. Direct elimination covers $s_1=0$. This comparison determines graded dimensions. [Level matrices and minor identities](verification/level_comparison.json)

The two-loop integration reproduces 756 source polynomials, comprising 17,856 coefficient slots. At four loops, take the fan coefficient $u$ relative to its integrated magnitude and the tadpole coefficient $v$ relative to the unit kernel, as in Eq. (6.3) of the manuscript. On one ordered five-letter input, two components of the Ward identity give

$$
\frac4{15}-\frac4{15}u=0,\qquad
\frac4{315}-8v=0,\qquad
u=1,\quad v=\frac1{630}.
$$

The direct tadpole integral at unit source is $\pi^2/630$. [Two independent Wick rows](checks/four_loop_rows.py) · [All 55 original-edge moments](../../explore/taxonomy/higher-order-completion/tadpole_moments.json)

## Reproduce

Run from the repository root with Python 3.10 or later, python-flint, NumPy, SciPy, SymPy and NetworkX. The paper-specific checks below compare against their saved certificates or independently recompute the stated identities.

```sh
python3 notes/3d-supercharge/checks/bitriangle.py
python3 notes/3d-supercharge/checks/spin_five_witness.py
python3 notes/3d-supercharge/checks/closed_lifts.py
python3 notes/3d-supercharge/checks/level_comparison.py
python3 notes/3d-supercharge/checks/relative_complex.py
python3 notes/3d-supercharge/checks/four_loop_rows.py
```

The original absolute differential and four-loop integral can be rebuilt with the following commands. The first two also write a verification record in the original calculation directory.

```sh
python3 explore/taxonomy/higher-order-completion/verify_cohomology.py
python3 explore/taxonomy/higher-order-completion/verify_tadpole.py
python3 explore/physics/3dN2-supercharge/test_q4_t4.py 40
latexmk -cd -pdf -halt-on-error notes/3d-supercharge/paper.tex
```
