# Four or five integrated lengths for every Cartan term

In [the shifted equations](star.md#reading-the-result) contract
**only** the 149 triangles with a marked vertex away from the root.
The other 545 triangles fit on the same fourteen six-loop cores as
the 598 graphs without a triangle. A pair of ordered positions on a
single edge is needed in 156 cases. The remaining five-loop weights
then involve the square root of just one length each.

| Loops | Cores | Placements | Rank after position integration | Dimension after length integration |
|---:|---:|---:|---:|---:|
| 6 | 6 | 358 | 13 | 10 |
| 6 | 8 | 785 | 20 | 9 |
| 5 | 2 | 62 | 5 | 7 |
| 5 | 2 | 87 | 5 | 6 |

Thus 43 scalar integrals of dimension at most ten suffice. The ranks
count functions on each common domain **before** length integration.
They give no lower bounds after integration. This is an alternative
to [contracting every triangle](fractions5.md). The two reductions
represent the same coefficients and must not be added together.

Keep the finite part of [star.json](star.json), the factor
$1/(6\pi^3)$ on the integrals and all three rows in order $2,4,6$.
The stream below contains first 1,143 lists $[j,g,m,D,W]$ in the
[six-loop convention](core.md#the-scalar-densities) and then 62
objects in the [five-loop convention](star.md#reading-the-result),
each restricted to the remaining marked terms. Use positive measures,
fixing a length away from the chosen four or five at one. Scalar
densities below are relative to the contraction of the ordered
volume form by the radial vector.

## Six loops with ordered marks

Of the 545 restored terms, 389 have three distinct marked edges.
Each has a triangle of unmarked edges in its ten-vertex core. The
[123-point rule](core.md#exact-degree-and-integration) applies
unchanged to these and the 598 earlier placements.

For the other 156 two successive marks lie on a common edge.
If its total is $T$, give its segments lengths
$$
           (T(1-x),T(x-y),Ty),\qquad 0<y<x<1.
$$
Keep a fraction $z$ on the other marked edge. In the box of
[the core formula](core.md#the-scalar-densities) replace the
Jacobian by $\prod_e T_e^{m_e}$. Indeed the double split has
absolute Jacobian $T^2$ in its total and two fractions. All cycle
columns on the three segments agree. With incoming momenta
$p_1,p_2$ at the two marks and initial current $I$, the length
average on that path is $I-xp_1-yp_2$. Thus the three fraction
columns and the velocity obey precisely the
[degree argument](core.md#exact-degree-and-integration) for
separate marks. The exponents of the fraction polynomial belong to
$$
 \mathcal J=\{(i,j,k)\in\{0,\ldots,6\}^3:i+j+k\le9\}.
$$
Take the 190 interior points $(10+i,1+j,1+k)/18$ for indices in
$\mathcal J$. Use weights giving the moments
$$
 \int_0^1 dx\int_0^x dy\int_0^1 dz\,x^i y^j z^k
       =\frac1{(j+1)(i+j+2)(k+1)} .
$$
They exist uniquely. In the affine coordinates of the integer
indices the products of three falling factorials of orders in
$\mathcal J$ form a triangular evaluation matrix with nonzero diagonal.
The [replay](fold.py) solves for the rational weights, assigning
the first two fractions to the common edge in path order irrespective
of where the single mark occurs.

The [pole bound](poles.md) applies unchanged since the metric uses
only the unsplit totals. Use the 259-point rule there at a vertex
and then the [four-length rule](four_lengths.md). On cores
50, 51, 56, 58, 59, 61, 62, 64 use instead the
[five-length rule](five_lengths.md). Its determinant and terminal
conditions pertain to the core alone. For either rule one may
pass to the larger moment table by multiplying the polynomial
by the sixth power of the corresponding determinant.

## Five loops with a distinguished square root

Use the [five-loop position formula](fractions5.md#the-149-marked-triangles).
Let $d$ denote the edge carrying the two nonzero flags and $p$ the
external momentum there. In [the flag notation](star.md#terms-with-three-flags),
$A=B$ and $Q-P=-p$. Thus in each row the constant column is
$$
              -A[3w_a+w_c,p]/(4\,\text{signed denominator}).
$$
Multiply by $\pi\sqrt{T_d}$ and apply the scalar moments of the
marked triangle to the polynomial row. In converting from equation
(1) of [the position formula](fractions5.md#chart-and-polynomial-part)
to radial coefficients divide by $T_{12}$.

For each term the resulting scalar has the form
$$
       \frac{\pi\sqrt{T_d}\,P(T)}{U^{15/2}},
       \qquad U=\det G,\qquad P\in\mathbb Q[T_1,\ldots,T_{12}].
$$
Clear the two holomorphic determinants as in
[the local pole proof](poles.md#a-local-bound-valid-at-every-even-loop-number).
At a factor of $U$ a singular holomorphic row uses one of the
five one-forms in $q=dG\,c$ there. Each singular curvature entry
of the four-row Pfaffian minor uses two. Thus at most five more
inverse factors occur beyond $U^{-2}$. The constant column adds
none. No cancellation specific to an even-dimensional full
Pfaffian is needed. Taking the radial coefficient introduces no
pole since any length can serve as the section. All remaining
position moments are rational. Homogeneity gives degree 25 for $P$.

Use the representatives of [fractions5.json](fractions5.json)
and the following zero-based edge indices in order of integration.
The three incident lengths come first.

| Core | Terms | Rank | Edges | Triangle in order $e,i,j$ |
|---:|---:|---:|---|---|
| 0 | 29 | 2 | 6, 7, 8, 9, 10 | 2, 3, 4 |
| 1 | 17 | 3 | 0, 1, 2, 3 | |
| 2 | 45 | 2 | 0, 1, 2, 3 | |
| 3 | 58 | 3 | 4, 3, 5, 11, 1 | 1, 6, 4 |

Start from the isomorphism of the position formula. For each term
compose it with the first core automorphism in lexicographic order
of edge images, breaking ties by vertex images, that sends $d$
outside the listed edges. The sole exception consists of the ten
terms on core zero with $d$ inside its triangle. For these choose
the first automorphism sending $d$ to edge 9. A permutation of
length variables has absolute Jacobian one. Equivalently use the
new isomorphism directly in the signed position formula. The
[receipt](fold.json) counts all destination edges.

Thus the three incident lengths never include $d$. All four
graphs stay connected on removing two vertices. At fixed positive
remaining lengths the tripod determinant and moment proofs apply
since the same power $15/2$ occurs. In particular the polynomial
degrees in the three variables are at most six separately and
eleven in total by absolute convergence as in the
[shortened rule](poles.md#the-shortened-rule). Here convergence
follows term by term from [triangle contraction](star.md)
and position integration. For cores one and two take the fourth
length as in the [two-root substitution](four_lengths.md#the-two-affine-square-roots).
For cores zero and three the chosen triangle has three distinct
outside neighbours. Its residual network of six edges stays
connected on deleting any vertex. The determinant calculation in
[the five-length formula](five_lengths.md#the-five-lengths)
therefore applies. When $d$ is outside the chosen five, carry
$\sqrt{T_d}$ throughout as a constant.

## The ten terms on the opposite edge

Here the extra factor is $\sqrt{x}$, where $x$ is the length
between $i,j$ in the [five-length coordinates](five_lengths.md#the-real-path).
Retain that notation including the positive branches. Put
$K=B+C$ and $g=B/\sqrt K$. The following substitution makes the
remaining factor rational during the inner integration:
$$
 u=g\frac{1+r^2}{2r},\qquad
 \sqrt G=B\frac{1-r^2}{2r},\qquad
 \sqrt x=\frac{t\sqrt G}{\sqrt H},\qquad
 -\frac{du}{dr}=\frac{\sqrt G}{\sqrt K\,r}.
$$
Use $0<r<r_0=(w-\sqrt{w^2-g^2})/g<1$, reversing orientation.
In the Jacobian $4tuG/H^2$ for $dt\,du$ include the displayed
positive derivative factor, then set $r=r_0s$ for $0<s<1$.

By the [pole lists](five_lengths.md#exact-inner-integration)
the finite $u$ values needed are
$$
        0,\quad\pm g,\quad\pm v,\quad
        \pm\mathrm i Bt,\quad\pm\mathrm i(1+Ct^2)/t .
$$
Include also $r=0$ over infinity. Each finite value $u_*$ gives
$r=(u_*\pm\sqrt{u_*^2-g^2})/g$. For the angles with argument $b/u$
use the difference of logarithms of
$1\pm 2\mathrm i br/g+r^2$, divided by $2\mathrm i$.
The common denominator $1+r^2$ cancels. Factor each quadratic
with constant term one and continue all logs from zero. There is
no additional integration constant.

All poles divided by $r_0$ and all rational coefficients are
meromorphic on the curve with function field generated by
$$
  t,\quad v,\quad w,\quad\sqrt H,\quad\sqrt{1+C^2t^2/K}
$$
over the complex constants at fixed positive residual lengths.
Indeed
$$
\begin{aligned}
 v^2-g^2&=BC H/K,& w^2-g^2&=(A_0+BC/K)H,\\
 -B^2t^2-g^2&=-g^2H,&
 (1+Ct^2)^2+g^2t^2&=H(1+C^2t^2/K).
\end{aligned}
$$
The four quadratics, normalized to constant term one, have distinct
positive coefficients of $t^2$ since
$$
         C^2/K<C<(KA_0+BC)/(A_0+B)<K .
$$
Their simple zeros are disjoint, giving a degree-sixteen cover with
eight branch values and eight simple ramification points over each.
Infinity is unramified. The Euler characteristic is $32-64=-32$,
so this common curve has genus 17. No minimality claim is needed.

The nonzero poles avoid the integration interval. Indeed real
$u$ there is at least $w>v>g$ and the angle poles are imaginary.
The logarithms and their rational multipliers have disjoint finite
singularities by the same pole lists before substitution. The only
interior crossing of distinct imaginary values can occur at
$t=1/\sqrt{B-C}$ for $B>C$.
Use the [definite inner rule](five_lengths.md#exact-inner-integration)
and [differentiated two-letter rule](five_lengths.md#the-outer-integration-as-curve-values)
with the new poles in $s$ and the positive path in $t$.
This gives words of at most three meromorphic differentials.
At the endpoints the four roots have convergent Laurent expansions
in $t$ or $1/t$ on the chosen branches. Consequently the same
finite endpoint subtractions apply. Their singular terms cancel
by absolute convergence of each combined density.

For the sixth rank power on the marked cube, both
[integer numerators](cube_sign.md) are strictly negative on
positive lengths. The [integrated bounds](cube_sector.md) cover
all eleven projective lengths and both placements.

On the [marked triangle core](triangle_sign.md), three placements
are strictly negative and two are strictly positive. The sum
changes sign on a one-parameter family fixed by all automorphisms.

The [full marked subtotal](holder.md) is strictly negative at
the sixth rank power after integration over all lengths. The
[Gaussian lower bounds](gaussian.md) and conditional cotree
upper bounds retain all 8,827,327 terms on the seven surviving
placements. See the [independent controls](../../../../notes/reviews/2026-12-13-cartan-interval.md).
The separate six-loop terms and finite part are still needed.

## Replay and rank scope

For six loops add the new evaluations to the three tests of
[core.json](core.json), using the same prime $1000000007$ and
the common square root removed. The 389, 57, 99 terms use,
respectively, distinct edges, the double edge first and the single
edge first. For five loops square the three length settings of
[the earlier replay](fractions5.md#full-signed-replay) componentwise
and remove the common $\pi/\sqrt U$ from the radial coefficient.
The new entries are rational, so their reductions modulo the same
prime give rank lower bounds. The missing third row is zero
identically on every rank-two core by the input velocities.
The first five-loop test additionally compares all 149 terms to the
original signed formula at permuted lengths with 320-bit Arb
enclosures. The replay checks the two four-length pencils by
cotrees, both triangle determinants at all 32 binary settings,
and nine symbolic identities for the new curve.

~~~sh
python3 -B star.py --rows /tmp/star.jsonl | cmp - star.json
python3 -B core.py /tmp/star.jsonl | cmp - core.json
python3 -B fold.py /tmp/star.jsonl --rows /tmp/fold.jsonl | cmp - fold.json
~~~
