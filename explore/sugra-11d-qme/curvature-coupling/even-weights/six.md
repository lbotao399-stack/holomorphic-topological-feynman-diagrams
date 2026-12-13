# Six-vector cocycles with two or more inverse determinants

**Result.** At ordinary degree six and potential weight zero the
uncoupled differential has zero cohomology for every determinant
character $\det^{-k}$ with integer $k\ge2$. In the strict quotient
the outgoing differential is already injective. The argument below
uses integer minors valid simultaneously at all powers. The two
exponents $k=2,3$ are included.

[Integer calculation](six.py) · [Matrices and minors](six.json)

## Polynomial symbols on six waves

Use the flat full-wedge holomorphic local complex, invariant under
translations and $SL_5$, modulo total derivatives. First set the
density perturbation to zero and take divergence-free vector inputs.
Write $p_i$ for their momenta and $u_i$ for the polarizations.
The conditions are $\sum_i p_i=0$ and $p_i(u_i)=0$. Ordinary degree
six gives six odd vector slots. The derivative count is $6+5k$.

A determinant of five of these momenta is, up to sign, the determinant
$\Delta$ of the first five. It changes by the permutation sign under
any relabeling of the six waves, by conservation. Each scalar invariant
is a linear combination of
$$
 \Delta^k \prod_{i=0}^5 p_{f(i)}(u_i),
 \qquad f(i)\ne i.
$$
Indeed opposite volume tensors cancel in pairs and the excess is
$5k$ covectors. All remaining contractions are pairings. Equivalently,
in a generic rank-five frame a change of coordinates takes the first
five momenta to the five coordinate covectors. The character supplies
$\Delta^k$ and the only remaining data are the polarization components
in that frame. Polynomial identities on this stratum suffice by the
[zero-weight kernel argument](../../../../notes/reviews/2026-12-13-even-current.md#the-kernel-of-strict-restriction-at-weight-zero).

The entries of each row $p_j(u_i)$ have a zero diagonal and zero sum.
These are the only constraints on that row, and different rows vary
independently. Symmetry is required of the row products at odd $k$
and antisymmetry at even $k$. For a permutation with cycle lengths
$r_1,\ldots,r_b$, its trace on the space of multilinear row products is
$$
 \prod_{j=1}^b\left(\sum_{h:r_h\mid r_j}r_h-2\right).
$$
On a cycle only the trace of the return map on one row enters, by
contracting the matrix indices cyclically. The return map is the
$r_j$th power of the column permutation, with the fixed diagonal
and constant row removed. The unsigned trace sum is $6480$ and
the sign-weighted sum is $2160$. Division by $6!$ gives dimensions
nine for odd $k$ and three for even $k$.

## An integer certificate uniform in the character

For each function $f$ listed in the [receipt](six.json), use the sum
over distinct simultaneous relabelings with the required sign on the
row products. The replay checks the stabilizer signs. There are nine
columns for odd $k$ and three for even $k$. At seven waves, for each
$i<j$ insert
$$
 \big(p_i+p_j,\ p_j(u_i)u_j-p_i(u_j)u_i\big)
$$
in the first position, with the other inputs in their existing order.
Multiply by $(-1)^{i+j}$ and sum. This is the full vector differential
on the integrated symbol.

Take the first five momenta to be the coordinate covectors. Choose the
sixth from
$$
 (-1,-1,0,0,0),\qquad(-1,-1,-1,1,0)
$$
and set the seventh by conservation. Every five-momentum determinant
after fusion has absolute value $0,1$ on the first frame and $0,1,2$
on the second. This can be seen by deleting the fused slot and using
the other five momenta. The script checks all 21 pairs per frame.
For each polarization it applies an antisymmetric integer matrix
to the corresponding momentum, enforcing transversality exactly.
The generator uses seeds 100 through 108.

For even $k\ge2$, the first three rows on the first frame give
$$
 \det
 \begin{pmatrix}
 102&-261&99\\
 -17&-27&71\\
 -104&17&84
 \end{pmatrix}
 =893463.
$$
For odd $k$ use six rows on the first frame followed by three on
the second. Put $t=2^k$. Only the last three rows can depend on $t$
and each is affine, so the determinant has degree at most three.
The four integer tests are
$$
\begin{array}{c|r}
 t & \det\\ \hline
 0&2288044085764608\\
 1&286005510720576\\
 2&0\\
 3&-286005510720576
\end{array}
$$
and therefore the determinant is exactly
$$
 -286005510720576\,(2^k-2)^3.
$$
It is nonzero at every odd $k\ge3$. The root at $k=1$ agrees with
the separate [source-weight calculation](../../collaboration/current_complex/README.md#finite-one-loop-counterterms-on-the-divergence-free-detector).
The integer values follow by fraction-free elimination.

The outgoing ranks exhaust the dimensions. Consequently the strict
closed symbol vanishes identically. For the unrestricted potential
fields, the zero-weight kernel argument cited above applies in every
arity here since six vectors are required. The uncoupled differential
therefore gives exactness even in the presence of density letters.
For a full tree cocycle the weight-zero coefficient is separately
closed for this differential. Subtracting the full tree variation
of its primitive also changes higher weights. Those changes must be
retained when comparing cohomological brackets.

~~~sh
python -B six.py | cmp - six.json
~~~

## Independent calculation for four fields

The same replay checks the two weight-two symbols of
[the degree-four calculation](README.md#the-opposite-terms-of-small-degree)
by fraction-free determinants. On three vectors followed by two potentials
retain a merged vector bracket in the earlier of its two slots,
using sign $(-1)^j$ for $i<j$ in zero-based indexing. This includes
the sign from returning the first slot to position $i$. A Lie derivative
on a potential deletes vector $i$ with sign $(-1)^{i+1}$.
Of the 1,600 transverse basis tests, 1,402 vanish on both candidates.
At polarization labels $(1,0,0,1,4)$ the only contribution is the
Lie derivative from slots $(0,3)$ giving $(0,4)$. At $(1,0,4,2,4)$
only slots $(2,4)$ contribute, giving $(-1,-1)$. This second integer
minor has determinant four. The receipt includes every multiplicity.
