# Ordinary multiple zeta values in seven more planar cases

Take any convergent positive integer scalar term at integer level in
one of the seven [six-loop cores](../../../notes/reviews/2026-12-13-source-support-weight.json)
below. Its period is a rational combination of ordinary multiple zeta
values up to the stated weight, including weight zero. This holds for
all rational balanced sources and every finite product of original
currents on purely holomorphic diagrams reducing to these cores.
Indeed [the tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
gives separately convergent terms, and the series and parallel beta
factors are rational.

| Case | Graph used | Edges | Loops on that side | Weight at most |
|---:|---|---:|---:|---:|
| 17 | primal | 12 | 6 | 9 |
| 34 | primal | 13 | 6 | 9 |
| 38 | primal | 13 | 6 | 9 |
| 54 | dual | 14 | 8 | 10 |
| 61 | primal | 14 | 6 | 10 |
| 66 | primal | 15 | 6 | 11 |
| 71 | dual | 15 | 9 | 11 |

The [second calculation](../../../notes/reviews/2026-12-13-orders.md) checks the seven orders.
All seven fail the earlier [moving terminal test](changing.md) in
both orientations. Their addition takes its coverage from 46 to 53 of
the 76 simple three-connected six-loop cores. Among the 34 planar
cores, 75 is the only one outside this union. The conclusion is a
uniform period bound. It does not evaluate a particular tensor or
identify the optimal weight.

## One ordered reduction per graph

Use $E$ for the number of edges and $L$ for the number of loops on
the chosen side. The tree-complement polynomial $U$ is the sum over
spanning trees of the products of times on omitted edges. For level
$q$ the measure is
$$
        U^{-q}\prod_e t_e^{b_e-1}\,dt_e,
        \qquad \sum_e b_e=Lq,
$$
with one positive time set to one and its differential suppressed.
Every $0<b_e<q$ by the two isolated endpoint tests. Inverting every
time replaces $b_e$ by $q-b_e$ and $U$ by
$(\prod_e t_e)U(1/t)$. The [calculation](orders.py) checks coefficient
by coefficient that the latter is exactly the dual polynomial in
cases 54 and 71.

The final edge of each order in the [receipt](orders.json) is the
scale. The other edges are taken in order from the left. We apply
[Panzer, *Feynman integrals and hyperlogarithms*](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf),
Definition 3.6.12, Remark 3.6.13 and Proposition 3.6.15. Start with
$U$ and the implicit coordinate divisors. The former is irreducible
by connectedness of the cycle matroid. Indeed any factorization of
a multilinear homogeneous polynomial must partition its variables
between homogeneous factors. Each tree would then use the same
number of edges in each part. A circuit crossing two parts gives
a tree exchange contradicting that condition. In a biconnected graph
any two edges belong to a common circuit.

For each next variable, every current factor is constant or linear
in it. Take irreducible factors of endpoint coefficients and of
resultants of compatible pairs. Join two new factors if they occur
in the three pair products of one mutually compatible triple, with
both endpoint symbols universally compatible. Monomials are
implicit throughout. There is **one** ordered reduction at every
depth for each row. No intersection over different orders is needed.
The computation checks every factor product and records the digest
of the integer polynomials and compatibility pairs before each step.
Absolute convergence and analyticity in the positive orthant give
the hypotheses of Theorem 3.6.27 of the same reference.

## The endpoint alphabet separates by scale

Some intermediate factors have both positive and negative
coefficients. Merely collecting all signs can give a spurious
alternating alphabet. In a variable $x$ take each nonzero finite root
$-b/a$ of a current factor $ax+b$. Form the lexicographically least
monomials of $b$ and $a$ in the remaining variables in integration
order. Write $v$ for the difference of exponent vectors and $r$ for
the negative ratio of coefficients. The final fixed variable is
included, with exponent determined by homogeneity. The receipt
checks the two properties
$$
                |r|=1,\qquad v=v'\ \Longrightarrow\ r=r'.
$$
This is a sufficient test for ordinary multiple zeta values.

To see it, use the endpoint procedure in §3.6, equations
(3.6.4)–(3.6.6) of the cited thesis. In taking a nested limit apply
Proposition 3.3.40 and its shuffle construction (3.3.43)–(3.3.46)
one parameter at a time. Each shuffle factor has a letter of
minimal valuation at the required end. Rescale by that valuation.
Only the nonzero letters of that one valuation survive, the others
becoming zeros. Keep the resulting products separate and repeat
on each factor. Thus in a final regularized word all surviving
nonzero letters have one and the same **full** vector $v$.

There is a contour qualification in this argument. Index the
integration variables from $j=0$ and rotate their rays by
$\theta_j=\pi/(128\cdot 8^j)$, leaving the scale at angle zero.
The value is unchanged. In the intervening sectors each tree
monomial has real part bounded below by a common positive multiple
of its absolute value. Integrability permits one rotation at a time,
with the small and large arcs vanishing by the same face estimates.
After pulling the rays back to the real axis the limiting root has
phase relative to its sign
$$
              -\theta_j+\sum_{k>j}v_k\theta_k .
$$
The last sum has modulus less than $\theta_j/2$ by the checked
rational bound. Hence every successive leading coefficient is
off the positive ray for the remaining parameters in a sufficiently
nested positive sector. In particular there is no pinch. This
justifies applying the shuffle limits there. Equivalently, keep
the original letters and take the same tangential limits on the
rotated contours, so the ray phases enter only through tangential
logarithms and the arguments of the letters.

At each final scale there is just one nonzero letter, a unit
complex number with argument a rational multiple of $\pi$.
Rescale it to one. The path from zero to infinity in the sphere
punctured at $0,1,\infty$ can be split via a tangent at one.
Inverting the second part gives iterated integrals from zero to
one in the same alphabet. The small detours and changes of
tangent contribute only powers of $i\pi$ with rational multipliers.
Consequently the constants are polynomials in $i\pi$ with ordinary
multiple zeta coefficients. Take the real part and use
$\pi^2=6\zeta(2)$. Each tangential logarithm counts one unit of
weight, so this does not raise any bound.

## A residue improvement on either side of the middle degree

The following argument works for any such ordered reduction starting
with a trivalent star. Suppose its three shifted arm numerators and
its star coefficient are positive. Let $a_j$ be the three arm
powers and $a=\sum_j a_j$. Write $A$ for the coefficient of two
arm times in $U$ and $B_j$ for the arm numerators, so that
$$
          U=A\sum_{i<j}(t_i+B_i/A)(t_j+B_j/A).
$$
Here $A,B_j$ are multilinear in the exterior times of degrees
$L-2,L-1$ respectively. The [star computation](../bulk3-angular/star-triangle/weight-eight.md#the-logarithm-coefficients-split)
applies unchanged. Its inequality $a<2q$ follows by sending the
three times to infinity together. All corner factors are among the
coordinate divisors and factors after the third reduction, checked
in the replay. The first three integrations together therefore give
rational terms and single logarithms. This proves the weight bound
$1+(E-4)=E-3$.

When $E\ne2L$ the bound improves to **$E-4$**. To prove it,
set $1\le h_j\le a_j$ and $M=2q-\sum_j h_j$. Up to rational
constants every logarithm coefficient before fixing the scale has
the form
$$
   \left(\prod_{e\text{ exterior}} t_e^{b_e-1}\right)
   A^{q-a}\,\frac{\prod_j B_j^{a_j-h_j}}{B_i^{M}}.             \tag{1}
$$
It has degree $-(E-3)$. By the
[top-weight argument](../bulk3-angular/star-triangle/weight-eight.md#why-eight-consecutive-simple-residues-are-necessary),
weight $E-3$ would require some complete sequence of $E-4$ nonzero
simple residues of (1) after scale fixing. In fact a rational
derivative can be integrated by parts at no increase of weight,
and only a simple logarithmic differential can increase the weight
by one. After every such increase the rational multipliers lie in
the span of the preceding residues. This uses regularized endpoints
of the convergent sum, allowing the individual rational terms to
be treated by linearity.

For $E>2L$ the two possible denominator polynomials have sum of
degrees $2L-3\le E-4$. For $E<2L$, **invert all exterior variables**
in the differential form (1). Replace each of $A,B_j$ by
$(\prod_{e\text{ exterior}}t_e)A(1/t)$ or its counterpart for
$B_j$. Multilinearity makes these polynomials. Their degrees are
$E-L-1,E-L-2$. The exponent at each exterior coordinate, including
the inverse Jacobian, becomes
$$
 -(b_e-1)-2-(q-a)-\sum_j(a_j-h_j)+M=q-b_e-1\ge0.
$$
This also gives the homogeneous coefficient for the inverted
projective form, since the omitted scale is one. The sum of the
two possible denominator degrees is now $2(E-L)-3\le E-4$.
Thus in the chosen coordinates no additional coordinate
denominator is needed.

Put $m=E-4$. In either case write the homogeneous coefficient as
$P/(D^u F^w)$ with $u,w\ge0$, clearing positive powers into $P$.
For every sufficiently large prime $p$ avoiding all constant
denominators and after fixing the scale, rewrite it modulo $p$ as
$$
                  \frac{P D^{p-u} F^{p-w}}{(DF)^p}.
$$
The numerator has degree at most
$p(\deg D+\deg F)-(m+1)<m(p-1)$. Each monomial therefore has
at least one exponent less than $p-1$. Integrate that monomial
in this coordinate, leaving the denominator unchanged since its
derivatives vanish. Hence the rational top form is exact in
characteristic $p$. Exactness is preserved on pulling back the
coordinate inversion. Successive ordinary residues commute up to
sign with the exterior differential, so every complete residue
vanishes. For a fixed sequence of rational sections these residues
commute with reduction outside finitely many primes, by Laurent
expansion to finite order. They vanish over the rationals as well.
This proves the improvement without changing the order of the
hyperlogarithm calculation.

## Replay

From this directory with Python and python-flint installed run

~~~sh
python3 -B orders.py | cmp - orders.json
~~~
