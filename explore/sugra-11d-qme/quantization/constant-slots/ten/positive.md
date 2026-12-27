# Removing the constant values of the three labelled fields

Use $d_0$ for normal transport and $W$ for a labelled normal
divergence-free field. Write $\iota_b$ for insertion of a
constant $W=b$ in the polynomial in the commuting fields, with
all multiplicities. Take $\kappa_b W=[b,X]$, $\kappa_b X=0$.
On normal transport cochains the following are identities
before integrating and hence also after imposing balance,
$$
 [\iota_b,d_0]=\kappa_b,\qquad
 [\iota_b,\kappa_b]=0,\qquad
 [\iota_b^2,d_0]=2\kappa_b\iota_b .
$$
Indeed $d_0W=-[X,W]$ and $b$ has no derivatives. These
are commutators with an even operator.

For $e$ extra linear fields and $k$ Hamiltonians with $e+k\le2$,
take an invariant primitive $B$ from [normal transport](transport.md).
It has three $W$ and $7-e-k$ normal arguments in all. Its transport
differential has no constant $W$. We will choose $B$ with
$$
                         \iota_b B=\kappa_b B=0                    \tag{1}
$$
for every $b$. Only the first condition needs to be arranged.
The second then follows from the commutator.

For $e=2$ the primitive is zero. At $e=1$ insertion leaves
five moving labels. The [horizontal shape](../normal/shear.md#positive-vector-slots)
forces zero. At $e=0$ this gives $\iota_b^2 B=0$.
In these tests if fewer than four normal waves remain, their
balanced normal momenta cannot span. The positive normal
determinant exponent still forces zero. Indeed the normal vector
arguments are dual factors and there is at most one mixed
label in the single insertion test. In every other case
the normal rows span generically, leaving at most one plane
coordinate per row modulo shear. Thus at $e=0$ the six-label
coefficient $H(b)=\iota_b B$ satisfies
$$
                 \kappa_b H(b)=0 .
$$
This is a diagonal equation, with the **same** $b$ twice.
In particular no vanishing of $\kappa_c H(b)$ for independent
$b,c$ has been assumed. We construct $R$ on the same six
moving labels, with three $W$ and one fewer vector, such that
$$
              \kappa_b R=H(b),\qquad \iota_b R=0 .                \tag{2}
$$
Then $B-d_0R$ obeys (1) and has unchanged differential.

## The six-label equation

Write $n=6-k$ for the number of normal waves. Their three-dimensional
momenta $z_i$ are balanced. Use the same divergence-free vector
polarizations $u_i$ for all placements of $W$ among those waves.
Following the [marker convention](../normal/#polynomial-lift-of-the-restricted-primitive),
start with exterior vector slots and encode the commuting replacements
by exterior markers. Let $T$ be the space on the $n$ markers, and
$K$ the normal three-space. Thus $\kappa_b$ contracts the marker
array with $(z_i(b))_i$. The coefficient $H$ has two markers
and is linear in $b$. With the normal wave labels ordered, impose
the slot symmetries by projection after solving the equations.

For $k=0,1$ the horizontal shape factors out as $\Delta^{3+k}$,
where $\Delta$ is the balanced five-momentum determinant on six
labels. Indeed an invariant lift before the divergence relations
exists by the [shear resolution](transport.md#descent-through-the-shear-degree)
with one extra passive normal vector $b$. The two remaining plane
coordinates in each row can only give their area to this power.
The quotient is polynomial in the normal data, since it is regular
on the spanning locus by completing the two horizontal rows,
and the missing normal ranks have codimension $n-3\ge2$
before imposing divergence. The common factor can be cancelled
in the diagonal equation on divergence-free waves by density.

For $k=2$ there are four balanced normal waves. On the spanning
open one may use the shear to set the plane momenta on any three
independent ones to zero. The fourth is then fixed by the two
Hamiltonian momenta. The restricted polynomial consequently
depends horizontally only on those two momenta and is their
area to the fifth power times a polynomial in the normal data.
This is an identity on the full incidence ring. In this case
we have divided by no normal determinant.

## Exactness on the incidence ring

Work over the ring of the $z_i,u_i$ subject to balance and
$z_i(u_i)=0$ at every position. It is a Cohen–Macaulay domain
by the [complete intersection calculation](../normal/shear.md#a-linear-calculation).
Here is the needed depth estimate. With $l$ zero momenta and at
least two remaining, the codimension for normal rank at most $r$
is at least
$$
            2l+(3-r)\max(0,n-l-1-r).
$$
The first term removes three coordinates and restores one
polarization coordinate per zero wave. The second is the
determinantal codimension on the remaining independent columns.
At all zero the codimension is $3(n-1)-n$. The nonzero-column
locus is smooth and irreducible by the vector bundle description.
In particular nonspanning costs at least $3,2,1$ for $n=6,5,4$,
respectively. For $n=4$ rank at most one costs at least four.

After removing the common horizontal factor consider the sequence
$$
 \Lambda^3T\xrightarrow{\kappa_b}\Lambda^2T\otimes K^*
          \xrightarrow{\kappa_b} T\otimes\operatorname{Sym}^2K^* . \tag{3}
$$
The maps include multiplication by the linear functions of $b$.
It is exact at the middle over this ring. On the spanning open
split off three marker directions with invertible normal matrix.
In a basis adapted to the splitting the differential is contraction
by the three coordinates of $b$. Its homotopy is the corresponding
sum of marker creation times differentiation in $b$. The
anticommutator is degree in $b$ plus the number of these three
markers, positive on the middle term. The kernel on the first
term is the third exterior power of the kernel of the normal
matrix.

For $n=6$ this last line on the spanning open is freely generated
by contraction of the six-marker volume by the three normal rows.
Its first sheaf cohomology vanishes there, since the deleted locus
has depth at least three. Thus any middle cycle lifts on that open,
and its coefficients extend over the deletion by depth at least two.
For $n=5$ the lift on the spanning open is unique, and the same
extension uses depth at least two. For $n=4$ it is again unique
there. At a rank-two point the first arrow of (3) is split
injective locally, since the kernel on that fibre is the third
exterior power of a two-dimensional space. A local left inverse
gives an extension of the unique preimage. Its equation holds
by density. The remaining rank at most one has depth at least
two, completing the extension. This proves polynomial exactness
without a choice of inverse minor in the final answer.

Take the homogeneous multilinear parts in the polarizations,
project to the required block and permutation symmetries, and
restore the horizontal factor. This gives $R$ satisfying the
first part of (2). At $k=0,1$ the factor $\Delta^{3+k}$ imposes
positivity on every moving label and gives at least two derivatives
on any Hamiltonian momentum. At $k=2$ the Hamiltonian area power
gives the latter condition. On setting any one $z_i=0$ the
coefficient $H$ is zero. In fact its plane dependence is entirely
on the Hamiltonians, so one can also set that label's plane
momentum to zero. For an $X$ this uses positivity, for a $W$
it uses the polarized identity $\iota_b^2B=0$. Generically the
three remaining normal momenta have rank two, where the first
arrow of (3) is injective. Hence $R$ also vanishes there.
The restricted incidence with three balanced momenta and the
free polarization of the zero label is reduced and irreducible
by the same dimension count. This gives the vanishing on the
whole restriction. These simultaneous zero restrictions impose
positivity in the balanced module by the
[positive comparison](../normal/extension.md#positive-divergence-resolution-for-the-shear).
The normal momentum degree on the six-label primitive is
$30+n$, above $2n+3$. This proves (2), hence (1).
