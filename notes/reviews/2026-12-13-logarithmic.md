# Independent check of the logarithmic six-loop series

The [replay](2026-12-13-logarithmic.py) verifies the full
[central sample](../../explore/five-d-cs-costello/order-six/logarithmic/sample.json)
and the [numerical enclosure](../../explore/five-d-cs-costello/order-six/logarithmic/grid.json).
It takes the residual stream after the repeated cuts and the eight
mixed assignments from the existing colour calculation. The
[receipt](2026-12-13-logarithmic.json) agrees on all 37,126
placements, the 95,087 nonzero colour weights, the signed raw hash
and all 1,583 squarefree rows. Exactly 34,797 raw values are nonzero.
The 4,024 graphs have 1,720 distinct spanning-tree counts, from
3,895 to 7,488.

## Integer sample

At unit lengths use the grounded incidence matrix $B$ and an
integer basis $C$ of its nullspace, written in rows. Compute both
Gram determinants and orient $C$ so that

$$
 U=\det(BB^{\mathsf T})=\det(CC^{\mathsf T})
   =\det\begin{pmatrix}B\\ C\end{pmatrix}>0 .
$$

The current numerators are given by
$B^{\mathsf T}\operatorname{adj}(BB^{\mathsf T})$ applied to the
source columns. Delete resistance 0, which differs from the
production choice 18 by an even number of column moves. Form the
twelve integer holomorphic rows by multiplying each of the six cycle
rows by the corresponding current numerator on each edge. Rank below
twelve gives zero. Otherwise take the signed pivot minor and construct
six integer kernel vectors by clearing each column of the reduced
system separately. The [exterior recurrence](2026-12-13-towers.py)
evaluates the restricted Pfaffian using the integer adjugate of
$CC^{\mathsf T}$. The signed pivot minor times this Pfaffian is
divisible by the product of the six column scales in every case.
Dividing the quotient by $-8U^{17}$ restores twelve current factors,
three covariances and the common determinant power. No finite-field
reconstruction is used in the replay.

## Analytic estimates

I checked the [complex strip proof](../../explore/five-d-cs-costello/order-six/logarithmic/README.md)
with the projective log coordinate held fixed. The Hermitian part of
the metric normalized by its absolute lengths is at least $7/8$
times the identity. Hence the determinant stays nonzero with a
holomorphic logarithm on a slightly larger tube. Switching to the
largest omitted length uses horizontality. Positive real rescaling
leaves every phase unchanged. The penalty exponent is

$$
 12\cdot6 + 3 + (5/2)\cdot6 = 90.
$$

With the omitted length fixed, at most $\binom{12}6=924$ second
cotrees are disjoint from the first. The geometric-mean bound on the
two cotree monomials therefore costs at most 924 times the positive
tree polynomial. For each connected prefix component with $v$
vertices and $e$ edges the spacing coefficient before division by
two is $3v-3-2e$. It is positive by the
[census tightness check](../../explore/five-d-cs-costello/order-six/census/README.md).
The product of the least positive residues over 18 spacings is
$6^6$. This recovers the chamber factor $19!\,2^{18}/6^6$.
The spread bounds the absolute value of every free logarithm because
the fixed one is zero. Thus the coordinate contour shifts have
vanishing vertical boundaries and the Fourier aliases sum absolutely.

For the [Gaussian-section bound](../../explore/five-d-cs-costello/order-six/logarithmic/count.md),
the conditional alternating covariance contributes $-1/4$ for each
pair. Together with the Gaussian density this gives the factor
$(4\pi)^{-3}$ relative to the six-loop form. Solving for the six
Gaussian chord coordinates is valid everywhere in positive lengths.
The Jacobian of the square change of variables vanishes on its
singular locus. The regular root count after eliminating six linear
equations is bounded by $2^{12}$. The deformation to coordinate
squares retains any finite set of regular roots and bounds the
perturbed quotient dimension by the number of squarefree monomials.
Flipping the 18 free signs then gives mean multiplicity at most
$2^{12-18}=1/64$.

The strict flux inequality used in the torus argument follows by
cutting at a potential value strictly between the two endpoint values
and away from every vertex value. Every crossing has strictly positive
flow and there are at least two crossings. Distinct attainable chord
vectors cannot then differ by an integer circulation times the source
mass, since that would place a directed cycle in a potential flow.
Subtracting the second source component from the first gives masses
1 and 2, so the chord volume bound is $1^6\,2^6=64$. This verifies

$$
 \int |f_a|\le(4\pi)^3\frac{64}{64}=64\pi^3 .
$$

## Independent arithmetic bounds

For mesh $h=2\log(1+1/n)$, the first alias satisfies
$e^{-\pi/h}<4^{-n}$. The first omitted spread is $2n^2-1$.
Writing $q=n/(n+1)$ gives $q^{2n^2-1}\le 2\cdot4^{-n}$ directly
from the binomial theorem. To sum the subsequent shells, expand their
count in odd powers of the spread $j$,

$$
 (j+1)^{19}-2j^{19}+(j-1)^{19}
  =2\sum_{k=1,3,\ldots,17}\binom{19}k j^k.
$$

The ordinary power moments $G_k=\sum_{m\ge0}m^kq^m$ satisfy
$G_0=n+1$ and $G_k=n\sum_{r<k}\binom{k}{r}G_r$ for $k>0$
by shifting the summation index. These reproduce the four sufficient
indices $95,104,131,166$ for analytic errors at most
$1,2^{-16},2^{-64},2^{-128}$ in every normalized rank channel.

For the first level the replay encloses $\sqrt d$ directly and
uses $x/\sqrt d=x\sqrt d/d$ with directed dyadic rounding. It
evaluates

$$
 \pi=4\big(\arctan(1/2)+\arctan(1/3)\big),\qquad
 2\log2=4\big(\operatorname{arctanh}(1/5)+\operatorname{arctanh}(1/7)\big)
$$

with 110 terms per series and alternating or geometric remainders.
The first corrections have definite signs $+,+,-,-$ in ascending
rank power. **Each full interval still contains zero.** This check
establishes the first grid and the analytic estimates. No high
dimensional grid beyond level one was evaluated.

Run from the repository root with the residual stream produced by
the [repeated-cut calculation](../../explore/five-d-cs-costello/order-six/links/repeated.md).

~~~sh
python -B notes/reviews/2026-12-13-logarithmic.py /tmp/htf-repeated-pass.jsonl | cmp - notes/reviews/2026-12-13-logarithmic.json
~~~
