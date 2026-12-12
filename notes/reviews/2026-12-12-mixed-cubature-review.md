# Independent exact review of the 378-node chain integral

## Decision and scope

The proposed rule integrates the complete declared polynomial space exactly:
total degree at most nine, degree at most four on the triangle, and degree at
most four in each of the four intervals. It may replace the previous
474-node rule for this five-loop chain profile. No source coefficient or
physical determinant entry is discarded. This numerical-method improvement
does not itself receive additional research-score credit.

The selected implementation is explicitly restricted to five loops in three
holomorphic dimensions. During review, the initial selection guard was found
to admit a possible six-loop input whose chain degree is five. The guard is
now restricted to the proved domain, and the producer supplies an explicit
six-loop fallback control. This change leaves the degree-nine proof and all
original five-loop integrals unchanged.

## Independent rational calculation

The [reviewer program](verify_20261212_mixed_cubature.py) imports only the
proposed list of original node indices and their rational weights. It does
not use the producer's orbit-moment equations, linear-system solution,
finite-field sampler, or cubature-control implementation.

The ten triangle nodes are listed explicitly in that program. Their
barycentric-coordinate orbits are

\[
(1/7,1/7,5/7),\quad(1/7,3/7,3/7),\quad
(1/5,1/5,3/5),\quad(1/3,1/3,1/3),
\]

with multiplicities \(3,3,3,1\). For the centered interval coordinate
\(u=2t-1\), the original nodes are \(-\sqrt{3/5},0,\sqrt{3/5}\).
Every sign-reflected node has the same supplied weight. The check verifies
all \(4\cdot378=1512\) such reflections in the actual list.

For the triangle coordinates \(x,y\) and nonnegative integers
\(a,b,e_1,e_2,e_3,e_4\), the complete monomial integral is

\[
\int_{x,y\geq0,\,x+y\leq1}x^a y^b\,dx\,dy
\prod_{j=1}^{4}\int_0^1(2t_j-1)^{e_j}\,dt_j
=
\begin{cases}
\displaystyle\frac{a!b!}{(a+b+2)!}
\prod_{j=1}^{4}\frac1{e_j+1},&\text{all }e_j\text{ even},\\[6pt]
0,&\text{some }e_j\text{ odd}.
\end{cases}
\]

The code checks every choice with

\[
a+b\leq4,\qquad 0\leq e_j\leq4,\qquad
a+b+e_1+e_2+e_3+e_4\leq9.
\]

There are exactly **3,325** monomials. All **442** even monomial values
agree over the rationals, and all **2,883** remaining values vanish by the
explicitly verified node reflections. Since the transformation from powers
of \(t_j\) to powers of \(2t_j-1\) is triangular with nonzero rational
diagonal, this checks the original full polynomial space. It imposes no
symmetry condition on the physical integrand. All five possible positions
of the triangle within the chain tensor product give the identical rule
after the corresponding coordinate permutation.

The complete rational-moment receipt is
[2026-12-12-mixed-cubature-review.json](2026-12-12-mixed-cubature-review.json).
Its source hash binds the guarded sampler implementation. The producer's
separate checks compare the complete original scalar sampler and reconstruct
all 387,632 coefficient positions of historical graph 435 without using its
prime checkpoints. Those controls are distinct from the rational proof here.

## Consequence for reconstruction

For each fixed original conductance and each full balanced source, the
integrand belongs to the proved polynomial space. The new and old rules
therefore return the same exact chain integral. Over an accepted splitting
prime, reduction of the rational identity preserves equality because the
sampler requires the denominators to be invertible. The original coefficient
height, strict Chinese-remainder uniqueness bound, scalar-period reduction,
and final rational channels are retained.

No claim is made that 378 is optimal among arbitrary cubature points. The
producer's finite enumeration proves minimality only for the twenty fully
symmetric orbit types of the specified original tensor rule.

## Replay

```sh
python notes/reviews/verify_20261212_mixed_cubature.py
```

The command is read-only and compares every field with the recorded receipt.
