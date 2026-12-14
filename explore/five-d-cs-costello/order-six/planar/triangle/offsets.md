# One offset and a pointwise insertion law

Here is a second derivation of the [marked recursion](marked.md).
It follows from a stronger identity of oriented linear counts, before
averaging either the positions or the thresholds. It applies to all
supports of the [Hermite expansion](hermite.md). The [matching
bound](matching.md) uses the case of disjoint pairs.

## Invariance and splitting

Fix an even number $h$ of labelled points in the triangle in generic
position as in [the fiber construction](chambers.md#the-oriented-fibers).
Fix any simple support graph $G$ on these labels without isolated
vertices. We need only that each component has even size. This holds
for every term in the expansion because the sum of the odd degrees
within each component is even. For each oriented incidence $ij$ fix
a threshold $0<p_{ij}<1$. On every equilibrium cone use $t_{ij}=0$
for absent edges and define the continuous, piecewise linear map
$$
 F_i(t)=\min_{j:ij\in G} t_{ij}/p_{ij}-m_i ,
 \qquad m_i=\sum_k t_{ik}.
$$
The variable $k$ includes all neighbors, also exterior ones.
For a fixed vector $D\ge0$, write $Z_T(D)$ for the signed count
of **strictly positive** roots $F(t)=D$ on disk $T$. Include the
disk sign and order the determinant as in [the linear formula](hermite.md#evaluating-a-term-by-linear-systems).
Set $Z(D)=\sum_T Z_T(D)$ over all labelled disks. The data
$G,Y,p$ are implicit. Statements below are for almost every threshold
list and positions. Any specified countable list of offset choices
can be used simultaneously.

**Proposition.** The sum $Z(D)$ has a common value $Z$ for
positive offsets. Fix a nonzero $D^0\ge0$. Then
$$
 Z = \sum_{A,T_A} Z_{T_A}(D^0|_A)\prod_{f\in T_A} Z(I_f).
                                                               \tag{1}
$$
Here $A$ is any union of components containing all positive-offset
labels, $T_A$ is an oriented labelled disk on $A$, and $I_f$ consists
of the other points strictly inside its face $f$. Use the disk only
when each $I_f$ is a union of components. The last factors denote
the positive-offset counts with induced data on those points, each
in its own triangular domain. Use one for empty factors. Only
embedded outer disks with roots need to be considered. In
particular, for connected $G$ any single offset suffices without
additional terms.

### Degree

On a stratum of a closed cone call the labels incident to positive
lengths active. If $F(t)=D\ge0$, an active label forces every
incident edge of $G$ positive. The active set is thus a union of
components containing all positive-offset labels. For $a$ active
labels the number $m$ of positive edges is at most $3a$. Indeed add
the three exterior sides and apply simple planarity. There are
$2a$ independent mean rows by genericity. A nonzero normalized
root of $F(t)=0$ would determine at least one threshold at each
active label by $p_{ij}=t_{ij}/m_i$. The dimension is at most
$m-2a-1\le a-1$ for these $a$ independent targets. There are only
finitely many choices of faces, active sets and tight neighbors, so
this occurs on a null set. This proves by compactness on the unit
length section that roots cannot escape to infinity for bounded
offsets.

On a compact path of positive offsets inactive faces are excluded,
as is a face losing a required edge. All other facets cancel in
pairs. Indeed the two diagonal choices on a [flip](chambers.md#the-oriented-fibers)
have the same continuous map at the common diagonal-zero face and
opposite induced orientations. Taking the oriented sum of the cones,
truncated near zero and infinity outside all preimages, proves
invariance of the degree. One may subdivide further at the ties of
the minima. At fixed offsets on a full-dimensional positive stratum,
the tight equations specify one threshold at each label by the
ratios $t_{ij}/(m_i+D_i)$. Critical values and ties have measure
zero by the regular-value theorem and independence of the extra
threshold, respectively. Thus at the specified endpoints the degree
is precisely the regular count above.

### Passage to zero offsets

Take $D=D^0+\epsilon\mathbf1$ with $\epsilon>0$ tending to zero
along a sequence. For any disk and choice of tight neighbors the
linear system is fixed on the left, hence a regular solution is
affine in $\epsilon$. Its strict inequalities are stable for all
small enough positive $\epsilon$. Singular choices can be omitted
at the sampled offsets by the preceding genericity argument.

At a limit, let $A$ be the active set. On the $m$ positive edges
the $a=|A|$ active ratios must meet independent targets. This
requires $m-2a\ge a$, now without the radial normalization.
Thus $m=3a$. The limiting active edges form a full triangulation,
and the active solution is regular and has unique tight choices
by the same argument. In particular the full disk consists of
that triangulation and insertions into its faces. Each inserted
group is a union of components because all its support edges must
already be present in the full disk. Extracting the coefficient
of $\epsilon$ on the other edges gives positive lengths in each
inserted triangle. The corresponding equations are precisely the
mean and threshold equations of that insertion with all offsets
one. The corners remain fixed.

Conversely, multiply the lengths of each such insertion by
$\epsilon$ and solve the active linear system with the resulting
extra terms in its mean rows and in $m_i$. The change in its
solution is of order $\epsilon$. Every open active inequality
persists. This inverts the decomposition, including the choices of
tight neighbors. For the sign, order the edge blocks of inserted
disks first and the outer disk last. Order the interior labels in
the same blocks. Changes of either global order cancel between
the disk and Jacobian signs. The disk signs multiply by the
[incidence argument](join.md#the-faces-with-shrinking-cycles) for ordered
insertions. Group the three sets of rows by blocks. Each block has
even size, so there is no sign. The matrix is block lower triangular
because no interior row of an insertion uses an outside edge.
Affine changes of the two planar coordinates contribute positive
factors on all mean blocks. This proves (1), including at limits
with several simultaneous insertions.

## Weighted identity on the fibers

For a disk $T$ on an even number $a$ of points and a chosen
label $l$ write $C_{T,l}^*$ for the signed integral over its
projective fiber of $\sigma(T)\alpha^*_{a,e_l}$ with the
[static conventions](static.md). Equivalently this is the
signed density in the prescribed positions before integration.
This quantity has the Hermite expansion with just this disk and
offset $D=e_l$. To check the endpoint interpretation, add a
standard Gaussian only to row $l$ of $W$. On the open cone $W$
already has full Gaussian rank. The angular count uses the two
rays $\pm e_l$ with equal probabilities, retaining interior roots.
At even $a$ the sign in the static form corrects the sphere
orientation on the negative ray, giving exactly $2^a$ times the
mean count on the cone. Equivalently integrate out the radial
length in the delta formula. The absolute regular-root bound for a
single direction is unchanged. The local Taylor argument also
applies. The covariance is positive definite and after
standardization has form $I-P'$ with $P'$ symmetric nonnegative,
so $P'$ has norm less than one. The same is true for a neighborhood
with separate row arguments. The independent normalization noises
used for positive offsets can be omitted because the joint Gaussian
value still has full rank. For example first convolve each sign
with a small independent Gaussian. Both mixed derivatives of the
sign expectation and the conditional Gaussian wedge converge on
compact positive charts by the nonsingular covariance formulas.
The entropy and Rolle bounds of the [absolute convergence
proof](hermite.md#two-convergence-estimates) still apply, including
at zero offsets.

For each $G,q$ take $p_{ij}=s_{ij}^2$ as in the linear formula.
The counts for distinct pieces in (1) use disjoint sets of
independent variables. The Hermite coefficient factors across
them, including $(-1)^{h/2}$ since the sizes are even. Average
(1) first over these variables and sum in $q$, using
$D^0=e_l$. This gives
$$
 C_h(Y)=\sum_{A\ni l}\sum_{T_A} C^*_{T_A,l}(Y_A)
                 \prod_{f\in T_A} C_{|I_f|}(Y_{I_f}^{f}).      \tag{2}
$$
Here $A$ is any even subset containing $l$. The superscript $f$
means affine rescaling from the oriented triangular face to the
unit triangle. Use $C_0=1$ and zero for odd cardinalities. The
count identity is used coefficient by coefficient. Rearrangement
of their signed averages is justified by absolute convergence
of the wedge integrals at fixed positions. In particular we do
not require a uniform bound on the number of unsigned solutions
summed over the multiplicities.

## Recovering the recursion

Average (2) over independent uniform positions. For fixed $a=|A|$
there are $\binom{h-1}{a-1}$ choices of $A$. Conditional on the
outer positions, prescribing $r_f$ further points in the triangle
of area fraction $\Delta_f$ for each $f$ costs the multinomial
probability
$$
 (h-a)!\prod_f\Delta_f^{r_f}/r_f!.
$$
Inside those triangles the independent averages are
$2^{r_f}r_f! A_{r_f}$ by [the chamber law](chambers.md#all-sign-combinations).
Finally averaging the marked densities over the outer points
and summing the outer labels with $l$ fixed gives
$2^a(a-1)!D_a$ on the resulting weight. The factor counts
the outer volume and the permutations leaving the mark fixed.
These integrals are finite by the static bound. Thus
$$
 2^h h! A_h =
 \sum_{0<a\le h,\ a\ \mathrm{even}} 2^h(h-1)!
             D_a\left([z^{h-a}]\prod_{f}A(z\Delta_f)\right).
$$
Dividing gives the marked recurrence. The proof of (1) and (2)
is local in the positions and thresholds. The integrated version
uses the identification of the chamber means with the physical
series only in this last step.

## Exact tests

The [replay](offsets.py) constructs independent rational thresholds
and positions and tests the oriented linear equations on every
compatible labelled disk. For each case the [receipt](offsets.json)
gives the active-size histograms, first for each single surviving
offset (with all offsets increased by the same positive
infinitesimal), then for the offsets all one and the offsets
$2,3,\ldots,h+1$. Positivity in the single-offset tests is exact by
lexicographic comparison of the constant and linear coefficients.
At each split the checker rebuilds the exterior triangulation and
all insertions with new vertex and edge orders and verifies the
product of their local determinant signs. The two six-point
matching tests include both four- and two-point active sets and
a cancellation between different active sizes. The stars also
test the minima at vertices with more than one support edge.

~~~sh
python3 -B offsets.py | cmp - offsets.json
~~~
