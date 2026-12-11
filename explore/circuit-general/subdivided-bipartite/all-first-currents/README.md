# Every original first current on the six-loop subdivided K3,4

The graph, original edge order, balanced sources and normalization are
those of the [complete bare integral](../README.md). Its ordered edges
are \(07,73,04,05,06,13,14,15,16,23,24,25,26\). The calculation retains
the source at every original vertex, every original edge insertion,
and both exact period channels \(\pi^3,\pi^5\).

The [two-segment calculation](../first-current/README.md) independently
integrates the original currents on 07 and 73. The present calculation
integrates the complete current on 14 and uses the original vertex
equations and graph automorphisms to recover the remaining currents.
The independently integrated segment polynomials are then full
coefficient-wise comparisons of the result.

## 1. The complete independent source coefficients

After collapsing the two original series segments, ground terminal 0
of the core and retain the six independent original core sources at
vertices 1 through 6. The virtual-column density is the original
degree-five polynomial. Multiplication by the full original current
on 14 raises the source degree to six.

The current on 14 is unchanged by the graph automorphism exchanging
satellites 5 and 6. That permutation exchanges three original edge
pairs and reverses the original virtual-column density. Thus the
integrated coefficient polynomial is alternating in
\(\lambda_5,\lambda_6\). No other source symmetry is imposed on this
current. Its complete monomial representatives satisfy only

\[
d_1+d_2+d_3+d_4+d_5+d_6=6,
\qquad d_5<d_6.
\]

There are exactly 166 such six-tuples. Every one is integrated with
its exact rational coefficients in both period channels. Interchanging
the last two exponents with the opposite sign supplies every remaining
source coefficient; equal exponents vanish by the exact automorphism.
No original source is set to zero to determine these coefficients.

## 2. Restoring the inserted current in the original Gaussian

Retain the 108 original signed pairs of complementary trees and the
virtual holomorphic column on 03. At satellite 4, add one holomorphic
Gaussian slot for the original directed edge \(1\longrightarrow4\)
and one conductance factor on that edge. The original leg on 14 is
still present. This retains the squared conductance and both current
slots when the original complementary-tree term already contains
that holomorphic leg.

The original conditional Gaussian is unchanged. If its three terminal
conductances are \(g_i\) and their sum is \(G\), each mean contributes
one numerator conductance and one factor \(G^{-1}\); each local pair
contributes its original covariance and one factor \(G^{-1}\). The
beta parameter for a leg is

\[
\beta_i=\frac12+
\text{number of original and inserted slots on that leg}
+\text{power of its numerator conductance}.
\]

The denominator parameter remains \(q=3/2+\ell\), where \(\ell\)
counts the same means and local pairs as in the bare proof. Every
added slot on a leg either has a mean using another terminal or
pairs with an original source slot. A pair of holomorphic slots is
zero. Therefore the strict inequalities \(\beta_i<q\) and
\(\sum_i\beta_i>q\) hold term by term. The original three-point
integration applies without analytic continuation of a divergent
satellite integral.

The two remaining terminal integrations use exactly the original
side derivatives and triangle measure. Each of the 166 coefficients
is evaluated both in the original terminal dimension and after the
determinant-over-itself identity raises that dimension and adds two
side derivatives. The complete rational results in both period
channels must agree.

The contraction of the 108 tree-pair terms is accelerated by a finite
matrix identity. The fifteen allowed pairs of first-two-star patterns
and thirty allowed pairs of last-two-star patterns give a \(15\times30\)
matrix of their original integer signs. Its rank is six. The code
checks its exact factorization before performing six products of
polynomial sums. Every original coefficient of that matrix is
retained. This identity changes multiplication order only.

## 3. Recovering every original core current

Swapping terminals 1 and 2 permutes four edge pairs and has positive
sign in the original scalar measure. Swapping two of satellites
4, 5, 6 permutes three edge pairs and has negative sign. The complete
14 insertion therefore supplies the 15, 16, 24, 25 and 26 insertions
by these source permutations with their exact signs.

The remaining original currents satisfy the pointwise Kirchhoff
equations, before any integration:

\[
\begin{aligned}
y_{13}&=\lambda_1-y_{14}-y_{15}-y_{16},\\
y_{23}&=\lambda_2-y_{24}-y_{25}-y_{26},\\
y_{04}&=-\lambda_4-y_{14}-y_{24},\\
y_{05}&=-\lambda_5-y_{15}-y_{25},\\
y_{06}&=-\lambda_6-y_{16}-y_{26},\\
y_{03}&=-\lambda_3-y_{13}-y_{23}.
\end{aligned}
\]

Multiply each equality by the entire original virtual-column density
and integrate. The constant-current terms multiply the independently
known complete degree-five bare core polynomial. This determines all
twelve current insertions without an unassigned coefficient. The
result on 03 is compared against every coefficient of the separate
17-representative direct integral in the two-segment calculation.

The resistance fraction of the split edge shifts the original core
source to \(\lambda_3+x\lambda_7\). Each term is integrated exactly
using \(\int_0^1x^k\,dx=1/(k+1)\), with the common original factor
\(\lambda_7\). The two segment currents retain their original affine
terms

\[
y_{07}=y_{03}-(1-x)\lambda_7,
\qquad y_{73}=y_{03}+x\lambda_7.
\]

Consequently all thirteen original insertions are reconstructed in
their original order, at arbitrary balanced sources. The complete
degree-seven polynomials are retained separately for each edge.

## 4. Independent original-current checks and scope

At two independent rational core resistance vectors, the original
grounded inverse supplies the full virtual-column Wick cofactor
multiplied by the original edge14 current. All 166 source coefficients
at each vector are compared with the new conditional satellite
calculation: 332 full coefficient equalities. The two-segment archive
additionally verifies all 182 original source-response entries on the
thirteen-edge graph and its original current Jacobian sign.

The final tensor is checked against all six independent core vertex
equations and all seven independent original vertex equations, as
identities in every original source and in both period channels. Both
segment polynomials must equal the independently integrated archives
coefficient by coefficient. The inserted current is bounded by the
original spanning-tree current formula, so the established absolute
convergence of the original projective integral is preserved.

```sh
python explore/circuit-general/subdivided-bipartite/all-first-currents/calculate.py
```

`values.json` retains all thirteen original polynomials. `checks.json`
contains every one of the 166 integrated representatives, both
moment counts, the two original grounded controls and the complete
conservation comparisons. The graph is the one-topological,
one-holomorphic-dimensional six-loop scalar theory. This calculation
does not evaluate the other six-loop primitive cores, higher current
words, or the remaining physical sixth-order coefficient in
five-dimensional Chern–Simons theory.

## 5. Complete exact result

All 166 directly integrated source representatives passed both terminal
dimension routes. The per-coefficient moment counts sum to **500,510**
ordinary side moments and **690,757** raised side moments. The original
grounded checks contain **332** coefficient comparisons. The independent
03 insertion agrees in all seventeen representative rows and both
period channels, and both original segment polynomials agree in full.

The archive [values.json](values.json) contains every original current
polynomial. Edges 07, 73, 13 and 23 each have 246 nonzero source
monomials per channel; each of the other nine edges has 628. Thus
the complete tensor retains

\[
2\bigl(4\cdot246+9\cdot628\bigr)=13272
\]

nonzero rational source/channel coefficients. Every polynomial is
homogeneous of degree seven in the seven independent original sources.
The exact conservation checks cover 5,544 core coefficient positions
and 24,024 original coefficient positions, including all zeros.
[checks.json](checks.json) retains all 166 integrated rows and their
separate moment counts.

At the balanced original source
\((1,2,-1,2,1,-1,1,-5)\), six original current insertions are nonzero.
The original bare kernel at this source is zero. The full ordered
current tensor at that source is:

| Original edge | Coefficient of \(\pi^3\) | Coefficient of \(\pi^5\) |
|---|---:|---:|
| \(07\) | \(0\) | \(0\) |
| \(73\) | \(0\) | \(0\) |
| \(04\) | \(41792612209/6129723600\) | \(-902010115/1307674368\) |
| \(05\) | \(0\) | \(0\) |
| \(06\) | \(-41792612209/6129723600\) | \(902010115/1307674368\) |
| \(13\) | \(0\) | \(0\) |
| \(14\) | \(-161078729243/6129723600\) | \(355119091/133436160\) |
| \(15\) | \(0\) | \(0\) |
| \(16\) | \(161078729243/6129723600\) | \(-355119091/133436160\) |
| \(23\) | \(0\) | \(0\) |
| \(24\) | \(8520436931/437837400\) | \(-3222696221/1634592960\) |
| \(25\) | \(0\) | \(0\) |
| \(26\) | \(-8520436931/437837400\) | \(3222696221/1634592960\) |

This evaluation is a consequence of the complete arbitrary-source
polynomials. No coefficient was obtained from this source assignment.
