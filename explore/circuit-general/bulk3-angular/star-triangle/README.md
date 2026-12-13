# Weight nine on the Wagner graph

The [residue argument](weight-eight.md) uses this order to reduce the
bound further to weight eight for all three residual families.

Every strictly convergent scalar integral on V8_4 with positive integer powers
and integer level, in the normalization of the [angular transfer](../README.md),
is a rational linear combination of **alternating Euler sums of weight at
most nine**, including the rational constants. Consequently the bound holds
for all original current words on this family. Together with the other two
rows of the [previous reduction](../residual.md), this puts all 139 residual
first-current cases and all 127 residual bare cases under the same bound.
The improvement is for the 90 Wagner cases, 87 of them bare gaps. This is
an upper bound with a finite integration procedure. It does not tabulate
the 90 tensors.

[Exact replay](wagner.py) · [Divisor and endpoint receipt](wagner.json)

## An order beginning with a star

Use zero-based [edge indices](../../fiveloop/skel5.json), edge times
$x_i$ and the order
$$
 0,1,2,\ 3,5,9,6,4,\ 7,11,8,\quad x_{10}=1.
$$
The first three edges meet at vertex zero. For the first eight eliminations
the code uses the ordered compatibility rule of
[Panzer, Definition 3.6.12 and Proposition 3.6.15](https://people.maths.ox.ac.uk/panzer/paper/phd.pdf)
on the full tree-complement polynomial, with coordinate divisors implicit.
Changing powers leaves this initial divisor unchanged. The numbers of
non-coordinate factors before the eight eliminations are
$1,2,5,8,22,36,36,31$. All are linear or constant in the next variable.
After the eighth elimination 21 factors and 83 compatible pairs remain.
There is a quadratic obstruction in every candidate next variable.

We use the **stronger intermediate inclusion** (3.6.28) in the proof of
that proposition. A Landau divisor is a possible codimension-one singular
locus of a partial integral. After the eight eliminations and any further
set of eliminations, the Landau divisor of the initial family is contained
in the union of the corresponding Landau divisors for the cliques of this
last compatibility graph, with coordinate boundaries included. One can
refine a stratification by the additional members of a larger clique,
so the 20 maximal cliques suffice. Theorem 3.6.27 applies because the
original integrals are absolutely convergent and analytic for positive
resistances.

There are four automorphisms preserving the first eight slots **as a set**.
Their images of the prefix give four valid ordered reductions of the same
set. The edge powers need no symmetry. Only the initial divisor and the
set of integrated variables matter. We keep the four compatibility graphs
separate throughout. Each gives bounds on the same intrinsic divisors at
depths eight, nine and ten, so we intersect the four sets of irreducible
divisor factors **at each specified depth**. In particular we never
intersect compatibility links and continue reducing with those links.

## Two further eliminations for a clique

Here is the geometric check needed because the ordered linearity test
has stopped. Temporarily write $X=x_7$, $Y=x_{11}$, $b=x_8$, $c=x_{10}$.
Work over $bc\ne0$ and keep zero and infinity in both eliminated
projective lines. All polynomials are homogeneous, so the ratio $b/c$
and the free nonzero scale give equivalent local coordinates.

The 20 cliques in each ordering have at most one quadratic in $X$, with
the others of degree at most one. The numbers with exactly one quadratic
are respectively $1,1,5,5$. For **each clique separately**, form the
following sets.

1. Include all nonzero coefficients in $X$, including the polynomials
   independent of $X$. Include the resultant of the quadratic with its
   derivative if present, and all pairwise resultants of polynomials
   depending on $X$. Factor, retaining distinct non-coordinate factors.
2. On this set take the leading and constant coefficients in $Y$, the
   resultants of positive-degree factors with their derivatives for
   degrees above one, and all pairwise resultants of factors depending on
   $Y$. Again retain distinct non-coordinate factors.

The first set bounds the divisor after eliminating $X$. Away from it,
all moving roots are simple disjoint sections locally and avoid both
endpoints. The second bounds the divisor after eliminating both variables.
For detail, fix a base point outside the second set and take a small
neighbourhood. All moving $Y$ roots of the first set are disjoint analytic
sections there. Their multiplicities in the original coefficient,
discriminant and resultant products are fixed by factorization. The
constant sections $Y=0,\infty$ have the same property by using the
constant and leading coefficients, respectively. Away from these sections
the first argument applies.

Near any of the sections use a transverse coordinate $v$ vanishing there,
and let $t$ denote the base coordinates. Every nonzero coefficient in
$X$ has the form $v^j$ times an analytic unit. At infinity first use the
reciprocal $Y$ chart and clear each polynomial to its own degree. An
overall power of $v$ gives a vertical component, already included in the
section. After removing such powers, view each polynomial as a homogeneous
binary form in the $X$ line. It has fixed degree there, even if an affine
root escapes to infinity. A constant local choice of affine chart puts
all its finitely many roots at $v=0$ at finite distance. The homogeneous
discriminants and pairwise resultants remain powers of $v$ times units,
since this chart change multiplies them by nonzero constants.

Thus the roots are analytic after $v=u^2$. This follows directly from
the quadratic formula, since the only possible square root is that of
$v^j$ times a unit. The two coordinate points in the $X$ line may also
be marked, with their incidence controlled by the leading and constant
coefficients. The orders of contact of any two different branches are
constant along the section. Indeed the products of root differences
are powers of $u$ times units, so each nonzero difference separately
has this form. Coincident branches at the section stay coincident
there. Factors defining a coordinate section identically are counted
only once.

For clarity, the resulting stratification satisfies the Whitney condition
used in Definition 3.6.25. Stratify by the complements of the marked
sections, their root sheets and the coincident points along the sections.
Away from a marked section there are just disjoint smooth sheets.
At a collision translate the common value $X_0(t)$ to zero. On a branch
through that section the two normal coordinates are
$$
 (v,X-X_0(t))=(u^2,H(u,t)),\qquad H(0,t)=0 .
$$
The first nonzero vector coefficient has order one or two. Order one
occurs exactly for a square-root branch with simple discriminant zero
after removing any common vertical power. Its coefficient is a unit
throughout the neighbourhood. In every other case the first coordinate
at order two has coefficient one. The limiting normal secant therefore
lies on the limiting tangent line, by differentiation in $u$. The
$t$ derivatives tend to the full tangent space of the common section.
These two facts also handle arbitrary secants to points of that section
with varying $t$. They give Whitney (b) on each incident sheet. Vertical
components are smooth coordinate sections, and the ambient open stratum
has full tangent space. All strata map submersively to the base.
This proves the claimed divisor bound for the two eliminations, including
intersections with the integration boundaries.

## Linear factors used for the actual integration

The four bounds after eight eliminations have 14 common factors, all
linear or constant in $X$. At depth nine the four unions over cliques
have sizes $14,14,13,13$. Their intersection is

$$
 c+Y,\quad b+c,\quad b+c+2Y,\quad b+c+Y,\quad
 b+Y,\quad b-c,\quad bc+bY+cY .
$$

They are linear or constant in $Y$. Each of the four depth-ten unions
has 11 factors. The intersection comprises
$$
 b\pm c,\quad 2b\pm c,\quad b\pm 2c,\quad 4b-c,\quad b-4c .
$$
There is a second independent bound at depth ten. The nine-variable
partial integral already has only the seven possible divisors above
besides coordinates. Ordinary one-variable hyperlogarithm reduction
by Lemma 3.6.6 on those seven factors gives only
$$
 b\pm c,\quad b^2+c^2,\quad b^2+bc+c^2 .
$$
In this step all pairs are used. Intersection leaves just $b\pm c$.
This last intersection concerns the **singularities of the partial
integral itself**. The linear reduction criterion and (3.6.18) allow
spurious singularities to be dropped at a fixed depth. Equivalently,
in a one-variable hyperlogarithm expansion a nonsingular letter for all
branches can be removed by uniqueness of the iterated-integral basis.
This step does not require an identity between successive intersections
of compatibility graphs.

## Alphabet and weight

The [receipt](wagner.json) groups the roots at each stage by the
valuation vector in the remaining variables, using nested limits to zero
in integration order with $c=1$. For a linear factor, these are the
differences of the lexicographically least monomial vectors of the
constant and linear terms. The limiting root on each scale is minus
the corresponding coefficient ratio. The usual tangential endpoint
calculus of Section 3.6 of the cited thesis applies with these separated
scales. Generic small independent phases can be given to the rays as in
the [earlier three-arm argument](../residual.md). The positive tree
monomials stay in one common open sector uniformly, so absolute
convergence justifies this deformation. No scale here has repeated
positive limiting roots.

All scales have nonzero letters in $\{-1,1\}$ except a single scale in
$Y$ with $\{-1,-1/2\}$. For the latter the affine change $s=2t+1$
on the scaled ray sends the three finite punctures $-1,-1/2,0$ to
$-1,0,1$ and the endpoints to $1,\infty$. Inversion brings the path
to the unit interval with the same alphabet. Changing tangent lengths
by two introduces only powers of $\log 2$, an alternating sum of weight
one. Any branch factors $i\pi$ from the other scales enter the real
period with even total power, and $\pi^2=6\zeta(2)$. Hence only
alternating sums are needed.

Finally the [three-arm formula](../residual.md#three-resistances-in-one-step)
computes the first three integrations together at weight at most one.
The replay checks its arm identity and the occurrence of every needed
factor in the depth-three reduction. The remaining eight integrations
raise weight by at most one each, proving $1+8=9$ for all strictly
convergent integer powers. The angular transfer supplies such powers
for every finite original word.

Run in this directory with NetworkX and python-flint installed.

~~~sh
python -B wagner.py | cmp - wagner.json
~~~
