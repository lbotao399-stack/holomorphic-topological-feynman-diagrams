# Five-loop prism currents in three holomorphic dimensions

Graphs 14–45 of the original bulk3 census exhaust the 32 triangular-prism descendants. Each [case file](cases) gives the first current on all 16 original oriented edges, with all three independent source coefficients. Together with the [previous calculation](../five-loop-completion/README.md), this gives 69 complete current tensors among 410 graphs. All five families with available scalar reductions now have complete tensors. The four irreducible eight-vertex families account for the other 341. There are 92 known bare polynomials, including 23 additional symmetry zeros.

Let $s_0,s_1,s_2,s_3$ be the four bivalent vertices in the stored source order. Their holomorphic sources satisfy $\lambda_{s_3}=-\lambda_{s_0}-\lambda_{s_1}-\lambda_{s_2}$, and every other vertex source is zero. For the positive current moment on edge $e$, let $a$ be its free vector slot and read $c_0,c_1,c_2$ from row $e$ of `first_current_coefficients`. Then

$$
\int D_\Gamma(t;\lambda)y_e^a(t;\lambda)\,\Omega
=\det\!\begin{pmatrix}\lambda_{s_0}\\\lambda_{s_1}\\\lambda_{s_2}\end{pmatrix}^{5}
\left(c_0\lambda_{s_0}^a+c_1\lambda_{s_1}^a+c_2\lambda_{s_2}^a\right).
$$

This follows by transforming the three unit sources and their negative sum. The density supplies five determinants and the current transforms as one vector. Polynomiality extends the identity to singular source frames. The original displacement exponential gives the opposite sign for the first derivative at zero displacement.

## Integration

The original linear-minor numerator and the full chain-current adjugate are those of the [five-loop calculation](../five-loop-completion/README.md). After integrating the chain fractions, the suppressed cubic graph contains one doubled link. Let $a,b$ be its two scalar powers, $l,r$ the powers on its adjoining legs and $q$ the denominator level. The parallel fibre produces a link of power $m=a+b-q$, and the three consecutive links reduce to one link of power $l+r+m$. The coefficient is

$$
\frac{\Gamma(q-a)\Gamma(q-b)}{\Gamma(2q-a-b)}
\frac{\Gamma(l)\Gamma(m)\Gamma(r)}{\Gamma(l+m+r)}.
$$

Indeed the parallel integral in the conductance fraction is $B(q-a,q-b)$, with $B$ the Euler beta function. The remaining resistance fractions have Dirichlet parameters $l,m,r$. The code requires $0<a,b<q$, $m,l,r>0$, the correct projective degree and positive margins on every proper cyclic prism cut. For powers below $q$, completing a connected subgraph on its vertex set can only decrease its convergence margin. A proper spanning edge subset has margin equal to the sum of the positive omitted $q-\alpha_e$.

The 32 bare controls at $q=8$ reproduce all previous values. At $q=9$, 312 independent current integrals use 2,549,532 nonzero rational orbit weights in total. The resulting 1,536 original coefficients satisfy all 2,478 source and symmetry rows. The coefficients have three channels $1,\zeta(3),\zeta(5)$, where $\zeta$ is the Riemann zeta function.

In the unit source frame both graphs 19 and 31 have a vanishing bare kernel. For graph 19, the coefficient of $\lambda_{s_1}^a$ on original edge 7 is

$$
\frac{122270047}{6257523621888000}
+\frac{203908603}{3259126886400000}\zeta(3)
-\frac{47}{514382400}\zeta(5).
$$

It lies between $10033165544/10^{22}$ and $10033165545/10^{22}$. For graph 31 the same slot lies between $12157237873/10^{22}$ and $12157237874/10^{22}$. The checker bounds the positive forward differences in the Euler transform of the alternating zeta series by one. After 64 terms the remainder of that alternating zeta value is between zero and $2^{-64}$.

## Replay

The [level-nine table](../assembly/tables/prism_q9.json) was recovered from the original calculation. Its [build log](../assembly/tables_prism_q9.log) records 223,549 solved unknowns. The independent table check enumerates the 75 spanning trees, expands every level-eight orbit against level nine and checks all three rational channels. These dimension shifts check consistency with the lower table. The absolute high-level normalization uses the inherited solve.

Run from the repository root with Python, python-flint, NetworkX, NumPy and SymPy.

```sh
python3 explore/circuit-general/five-loop-prism-currents/check_table.py
python3 explore/circuit-general/five-loop-prism-currents/prism_currents.py
python3 explore/circuit-general/five-loop-prism-currents/controls.py
```

The middle command rebuilds the original numerators, integrates every independent slot and compares every output record. The last command checks conservation at each of the 12 original vertices, directly reintegrates three original-edge numerators by the inherited scalar worker and certifies both nonzero intervals.
