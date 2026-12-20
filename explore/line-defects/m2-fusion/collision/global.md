# Global states for an arbitrary number of collisions

Let $N=mj+n$, $j\ge2$, $m\ge1$, $n\ge0$. Work **before**
division by the factor $\phi$ of [the local calculation](fusion.md).
A candidate is a polynomial spin tensor in $m+n$ block
coordinates on one ordered component with the internal block
symmetries and the exchange laws of its normalizer. This is
equivalent to a polynomial tuple on the labelled components
of $X_{m,j}(N)$, equivariant under simultaneous permutations
with sign $\sigma$ on transpositions. Compare values in
the original $N$ labelled spin slots.

Such a candidate is the restriction of an equivariant polynomial
in the original $N$ variables **if and only if** both conditions hold.

1. For every pair of marked clusters and every cluster with
   a singleton, its coefficients in the pair channels obey
   the [polynomial image table](pairs.md), with spectator
   variables as coefficients.
2. Whenever $j$ singleton positions coincide, one may mark
   those sites and unmark any one of the original clusters
   without changing the value. Transport the tensor back to
   the original slots, including the exchange character.

For $n<j$ only the first condition is needed. For $n\ge j$
the second can impose independent constraints. The statement
holds for either sign. In particular it controls regular
terms at a pole which cannot be recovered from a leading
residue alone.

## Why the extra equality matters

Take $\sigma=1$, one marked cluster of centre $u$ and $j$
singletons of positions $v_i$. Use a fixed highest vector in
every slot. Consider the scalar coefficient
$$
 u\prod_{\substack{1\le i\le j\\\mathrm{singletons}}}
 (u-v_i)^2 .
$$
It is symmetric on the singletons, and has a double zero
in every mixed pair, so satisfies all ordinary pair tests.
At $v_1=\cdots=v_j=v$ the two choices of mark give
$u(u-v)^{2j}$ and $v(v-u)^{2j}$. Their difference is
$(u-v)^{2j+1}$. For $j\ge3$ this failure occurs in
codimension $j-1$ within a component.

## An extension lemma for the scalar arrangement

Write $X=X_{m,j}(N)$, $A=\mathbb C[X]$ and let $d=m+n$
be the dimension. Use the following invariant open subset $U$
of $X$.

* Keep **every** point at which the multiplicity of each
  coordinate value is at most $j$.
* Also keep every point with at least $d-1$ distinct coordinate
  values.

The first exclusion is a union of $(j+1)$-fold diagonals and
the second a union of closed coincidence loci. On every
component the complement of $U$ has codimension at least two.
The essential assertion is
$$
                         \Gamma(U,\mathcal O_X)=A.               \tag{1}
$$
The Cohen–Macaulay theorem of
[Etingof–Gorsky–Losev, Proposition 3.9](https://arxiv.org/abs/1304.3412v3)
proves this for $n<j$ by depth. For larger $n$ that argument
would fail in general, by their Proposition 3.11. The following
proof uses the support classification instead.

Split off the common mean and work on the centred hyperplane,
the reflection representation of $S_N$. All the opens, ideals
and components are products with the free mean coordinate.
Sections on the product are obtained by adjoining that
coordinate, as follows for instance from a finite affine
cover and the equalizer of its restriction maps. Retain the
same names for the centred objects.

Let $B=\Gamma(U,\mathcal O_X)$. Restriction to the components
embeds $B$ into the product of their polynomial rings. Indeed
each is affine space and regular functions extend across
codimension two, and the union is reduced. This product is
finite over $A$, so $B$ is finite over the ambient polynomial
ring. It is graded in nonnegative degrees by dilation. More
explicitly every tuple is polynomial, and each homogeneous
piece is a linear combination of finitely many dilates.

Use the rational Cherednik operators at parameter $1/j$ in
[(2) of the local calculation](fusion.md), divided by
$\epsilon_2$ and restricted to centred directions. They act
on $A$ by ideal stability. They also act on $B$. For any
point of $U$ there is an invariant principal neighborhood
contained in $U$. Choose a polynomial vanishing on the closed
complement and nonzero on the entire finite orbit, by prime
avoidance, and multiply its permutation translates. If $h$
is this invariant denominator and $D$ a Dunkl operator in
direction $\xi$, then
$$
 D(a/h^k)=D(a)/h^k-k a\,\partial_\xi h/h^{k+1}.
$$
This follows directly from invariance of $h$. Hence the
action localizes consistently, preserving every relation
and lowering degree by one. The quotient $B/A$ is a module
in category $\mathcal O$, since it is finitely generated over
polynomial coordinates and the commuting Dunkl operators act
locally nilpotently. Its localization at each such $h$ is zero.

By [Etingof–Gorsky–Losev, Proposition 3.6](https://arxiv.org/pdf/1304.3412v3#page=10)
a simple quotient of a nonzero such module has support
$X_{r,j}(N)$ for some $0\le r\le\lfloor N/j\rfloor$. Since
the support is contained in $X$, one must have $r\ge m$.
But the generic point with $r$ distinct groups of size $j$
and all remaining sites distinct belongs to $U$. It cannot
lie in the support. This proves (1), also when the centred
arrangement has dimension zero.

## Descent on the open set

First work at a point whose multiplicities are all at most $j$.
The branches through it are choices of $m$ of the actual
size-$j$ groups. In each such group separate its mean from
$j-1$ independent offsets. A branch is given by setting all
offsets in its chosen groups to zero. This is a union of
coordinate planes in a common coordinate system. Polynomial
functions on them glue if they agree on pair intersections.
Indeed take each monomial once with its coefficient on any
plane where it survives. On another such plane the coefficient
is the same by restriction to their intersection. This gives
a polynomial extension. The argument applies on the branches
through the point since all other closed components may be
removed locally.

For two choices of marks the intersection sets the offsets
in the union of the choices to zero. Any change between them
there factors into one-group exchanges. Thus condition 2
gives exactly the required gluing. Equality on the generic
extra diagonal suffices by polynomiality.

It remains to check a point with a multiplicity larger than
$j$ and $d-1$ distinct positions. On an incident component
just one pair of its centres has merged. The exceptional
group is either $j+1$ or $2j$, and all other marked clusters
are forced. The arrangement of branches through this point
is the corresponding two-block arrangement times the spectator
space. Condition 1 is exactly extension on that arrangement
by [the pair calculation](pairs.md). The internal permutations
act trivially on the spectator variables. Thus the tuple
extends on $U$. Apply (1) componentwise in spin and average
any polynomial lift over the finite group with the prescribed
exchange character. Necessity follows by restricting an
ambient equivariant polynomial to the same loci.

This proves the criterion without an assumption that the
whole arrangement has depth two along the extra diagonals.
