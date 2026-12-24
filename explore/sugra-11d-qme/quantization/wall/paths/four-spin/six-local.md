# Positive relative momenta on the six-spinor three-space

Use the [projective complex](six-projective.md), in the
[open filtration](six-global.md) with new closures suppressed.
Keep old currents as spectators. Write $E$ for the five first
derivative directions, $n$ for the number of open first jets
and $\ell>0$ for the remaining relative spinor order. We compute
the gauge cohomology sheaf at fixed spatial degree $n+\ell$.

It is supported on the split lines. Modulo the point contribution
below, it is a direct sum on the lines. For each line use

* the exterior words of lengths three and five on its isolated pair,
* one factor $\operatorname{Sym}^{\ell+2} E$,
* the torsion-free binary lattice with the twist $\mathcal O(-18)$
  on the four other spinors.

The symmetric factor uses two skew letters and the $\ell$ momentum
directions. In the physical sign the isolated pair has an odd
number of words. The point contribution needs three mixed letters,
an odd number of exterior triples or quintuples on **each** of
the three pairs and two horizontal strips of total size $\ell+3$.
In particular it requires $n\ge12$ even.

## Three exterior actions

Use a [graph chart](six-fresh.md#the-local-equations) at a
decomposition into three pairs. Write $t_{ij}$ for its three skew
entries, $P_i$ for the three pair sums modulo their common sum.
Remove the three within-pair momenta and the corresponding pure
singletons. This uses the filtration by path count plus momentum
order. The leading differential is creation with the three
transverse coefficients projecting invertibly to the pure squares.
Its reverse Koszul contractions remove precisely these variables
and square columns. On the included subcomplex every remaining
insertion acts by the sum on a pair, which has no double
contraction in this chart. Indeed on conjugating by the empty
bridge exponential the two annihilation squares cancel, the
diagonal action is unchanged and the commutator with an incident
bridge creates just its mixed singleton. The second commutator
vanishes. On a pure word the two end actions give a commutator,
zero after exterior first-jet projection. On a mixed word they
are opposite, each extending the word by one letter. Thus the
included space is a subcomplex and its inclusion is a
quasi-isomorphism by the transverse calculation. At a point off
the lines all five transverse columns contract.

For a mixed edge $ij$ orient the words from $i$ to $j$. Write
$H_{ij}$ for the action extending each word on this edge, and
$X_{ij}$ for creation by the commutator on its empty bridge.
The remaining differential is
$$
 \sum_{\substack{1\le i<j\le3\\\mathrm{mixed\ edges}}}
       (H_{ij}+t_{ij}X_{ij})\cdot
                     (\partial_{P_i}-\partial_{P_j}).
$$
The dot is contraction of the fresh derivative with momentum
differentiation. Each length from one to five gives one species
per mixed edge, with the original reversal sign. The extension
is exterior multiplication in spatial directions, with the
graded product rule on different words. This is the
[endpoint action](lattice.md#colour-coefficients) on an ordered
mixed word. The two choices of orientation give the same
operator. The three edge directions can be oriented cyclically
to have sum zero.

Work at fixed path count minus exponent of the matching parameter
on each edge. Equivalently use the triangular splitting of the
[edge module](six-zero.md#local-torsion). Over
$A=\Lambda^\bullet E$ its nonfree possibility at a fixed
parameter grade is just the augmentation ideal $I=\Lambda^+ E$
at cutoff one on the bottom block. There is one such copy on
that edge, represented by the action on the empty place at
parameter one, without its degree-zero generator. At cutoff
zero or below this block is the whole $A$. All other summands
are free on generators of spatial degree at least two.
For the latter bound, the bottom block includes the vacuum
and every one-letter word. The quotient at each higher path
count is free by the two consecutive filled-factor quotients.
Lift a basis of its coinvariants at that count, then at each
larger count. These lifts are triangular, with the change from
count $p$ to $p'$ multiplied by $t_{ij}^{p'-p}$. At any fixed
spatial degree there are finitely many corrections. This gives
the splitting over the local ring as well as at fixed grades.

## Two or three augmentation ideals

The exterior algebra of the two independent sets of momentum
directions acts by the three edge projections. Any two of
these projections give an isomorphism onto two copies of $E$.
With two free edges the tensor product is free for the diagonal
action. Indeed the diagonal exterior generators can be taken
as the generators on the two free edges plus operators on the
third factor. In the expansion of their ordered products the
top free exterior degree is the original basis. This triangular
basis change proves freeness. The ordinary Koszul contraction
therefore kills every positive momentum group.

For two $I$ factors and one free factor, take the two exact
sequences
$$
                       0\longrightarrow I\longrightarrow A
                              \longrightarrow\mathbb C\longrightarrow0 .
$$
Resolve each $I$ by the last two terms, in degrees zero and
one. A positive order $\ell$ is complex degree $-\ell$ before
adjoining these resolutions. The terms with fewer than two
replacements by $\mathbb C$ have zero negative cohomology.
With two replacements only one edge remains. Its free factor
contracts one momentum and leaves the momentum of the isolated
pair. Thus the double connecting map gives exactly
$\operatorname{Sym}^{\ell+2} E$ times the coinvariants of
the remaining free factor. The mixed degree on each of the
two incident edges is one. On representatives this map takes
two derivatives of the momentum polynomial, inserting one
singleton on each incident edge. The derivatives are symmetric
and the two singleton factors odd. This identifies the
symmetric multiplicity without a choice of primitive.

For three $I$ factors use the cube of the three two-term
resolutions. Keep total degree $t$ in exterior letters of the
three factors and momenta, after removing passive words.
A class at positive order requires $t\ge4$. The zero- and
one-replacement terms have no negative cohomology. With
two replacements there are three copies of
$\operatorname{Sym}^t E$ in degree $-t$ before accounting for
the cube degree. With three there is
$\operatorname{Sym}^t(E\otimes\mathbb C^2)$ in the same degree.
The differential inserts each of the three distinct momentum
lines with its incidence sign. This is injective for $t\ge2$.
Indeed take the axes to be the two coordinate lines and their
sum. The mixed component of bidegree $(t-1,1)$ detects the
third copy by polarization. The two others are then independent.
There is no higher incoming differential to this cokernel.
It would start on a term with at least two free factors at
negative momentum-complex degree, where exactness was proved.

Thus the point piece is in exterior degree three, with $t=\ell+3$,
and has spatial factor
$$
      \operatorname{Sym}^t(E\otimes\mathbb C^2)
                    \Big/\bigoplus_{\substack{i=1,2,3\\
                                   \mathrm{pair\ sums}}}
                                     \operatorname{Sym}^t E .
$$
The denominator uses the three maps just described.
Decomposing the numerator by the two polynomial degrees gives
the stated two-strip bound. Multiplication by any one parameter
puts the corresponding bottom block into a free copy with
only a degree-zero generator. The two-ideal answer there would
require a degree-one generator on that free edge. It is absent.
Thus the point piece is killed by each of the three parameters.

## The line and its binary factor

For the line with isolated pair one use the two incident edges
$12,13$. Multiplying the two-ideal class by either incident
parameter kills it by the two-free-factor argument. On the
remaining edge $23$ its coefficient is the coinvariant of
a free summand. In the bottom block this is the vacuum when
the cutoff is nonpositive. At cutoff one the binary coinvariant
$I/I^2$ is exactly the binary point torsion. In its place the
three-ideal calculation gives the point term above. It follows
that modulo the point term the local projection to the two
incident singletons and the binary coinvariants **modulo
torsion** is an isomorphism on the line summand. There is
no extra zero or pole at the triple point. In particular on
each higher free summand of the opposite edge the two connecting
maps retain the identical binary generator over its full
parameter ring. The vacuum summand retains its regular section
starting at parameter order zero. The analogous assertions
hold on the other two lines.

To compare frames on the line, project to the two incident
singletons symmetric in their derivative labels as in the
[zero-order comparison](six-zero.md#the-split-lines). For
the momentum factor retain the isolated pair sum, which is
independent of the binary frame. A binary lowering contracting
a mixed end joins its singleton to a longer path or removes a
mixed path. Neither contributes to the two-singleton projection.
The remaining lowering is the binary one. At a general line
point the transverse contraction on the other four axes
removes their three relative momenta. The lifted coefficient
has the two indicated mixed singletons and a representative
in the zero-order binary quotient. Thus on overlaps its
change in the projection is precisely the binary change of
frame. The projections extend through the triple points by
the local calculation. They agree there since the target on
each line is torsion free. A projection from any different
line vanishes there by the same torsion freeness.

The two mixed ends on the binary side have the alternating
species factor $\det Z_{\rm bin}=\mathcal O(2)$ since the spatial
labels are symmetric. Here $Z_{\rm bin}$ is the binary creation
plane. The full canonical and vacuum twist restricts to
$\mathcal O(-20)$, so the net binary twist is $\mathcal O(-18)$.
The other end on each mixed singleton is on the isolated
pair. A quarter turn acts on its creator by $\mathrm i$ or
$-\mathrm i$, on the twist by $-1$, and fixes the pair
momentum. The two incident ends give another $-1$.
A pure word gives $-1$ from its two creators. Hence the
required permutation sign forces an odd number of pure words
on the isolated pair. At a triple point the same argument
holds independently on all three pairs. A quintuple can
occur at most once per pair since it is odd and its spatial
exterior power is one-dimensional.

The determinant-one signed permutations are transitive on
the split lines. Indeed send the isolated pair to any pair,
choose its null line by a sign change and use the other four
axes to fix the determinant. On fixing that pair and its
line the remaining signed rotations have the binary physical
sign, with the just computed determinant twist. Thus in the
physical component one tests one line and imposes this sign.
The point kernel has no higher sheaf cohomology. In degree
one the line calculation therefore uses exactly the
[binary first cohomology](lattice-sign.md#open-degree-at-most-six)
with its exterior factors and the strip of size $\ell+2$.
In degree zero use the
[binary section bound](free-sections.md#global-rank-calculation)
together with the separate triple-point term.

No additional extension can increase these bounds. On each
fixed open spatial degree the local sheaves are in positions
$(c,-\ell)$ for sheaf degree $c$. Every differential on the
sheaf-cohomology page or later has bidegree $(r,1-r)$ with
$r\ge2$. Its target at positive momentum would have sheaf
degree at least two, where these sheaves have zero cohomology.
There is no target at zero momentum from these positions.
On passing back to total gauge cohomology the effective
open count is $n+c-3$ and the order there is $\ell+3-c$.
