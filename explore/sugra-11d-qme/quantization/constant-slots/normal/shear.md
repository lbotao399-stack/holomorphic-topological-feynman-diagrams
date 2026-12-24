# Horizontal shear and the normal differential

Use the notation of the [point tests](point.md#horizontal-degrees-used-in-the-eleven-constant-calculation).
For a fixed decomposable two-form, write $p_i=(y_i,z_i)$ for plane
and normal momentum. A plane Hamiltonian has only $y_i$. The other
slots are normal waves, with a normal vector $u_i$ satisfying
$z_i(u_i)=0$. These represent either $X$ or a labelled $W$. Impose
balance separately in the two blocks. After the earlier restrictions
vanish, the shear is
$$
        y_i\longmapsto y_i+z_i C ,
$$
with $C$ any matrix from the plane to the three-space. On a
Hamiltonian this frame change adds a vertical vector, already
removed. On an extra linear label it acts triangularly, with
the scalar and mixed components on the graded pieces.

We use the following two facts.

1. In the normal transport tests the shear-invariant cohomology of
the indicated complex is zero, in the degree of the stated test.
In the primitive we may initially use undifferentiated $W$.
2. In the [global comparison](detection.md) the extra shear cohomology
in the indicated degrees is zero. Here the $W$ slots are positive.

## A linear calculation

Use $E$ and $H$ for the normal and horizontal derivative representations.
For unconstrained polynomials, eliminate one normal-wave slot by
momentum balance. Use the resulting independent momentum labels $l$
for the simultaneous substitutions. The shear cochain differential is
$$
 \delta=\sum_{\substack{i,\alpha\\\text{normal and plane directions}}}
             t_{i\alpha}\wedge E_{i\alpha},\qquad
 E_{i\alpha}=\sum_{\substack{l\\\text{independent waves}}}
                      z_{li}\partial_{y_{l\alpha}},
       \qquad t_{i\alpha}\in E^*\otimes H .
$$
Here matrix-unit notation denotes the action on each polynomial
factor. Independent Hamiltonian momenta are spectators. In particular
their Taylor degree may be truncated from below. Take the ordinary
Fischer product, under which differentiation and multiplication by
the corresponding coordinate are adjoint, and the orthonormal
exterior product. The adjoint of $E_{i\alpha}$ is $E_{\alpha i}$.
Write $\iota_{i\alpha}$ for deletion of the exterior letter. Then
$$
 \delta\delta^*+\delta^*\delta=
 \sum_{\substack{i,\alpha\\\text{directions}}}E_{\alpha i}E_{i\alpha}
 +\sum_{\substack{i,\alpha,j,\beta\\\text{directions}}}
 t_{i\alpha}\wedge\iota_{j\beta}
       \big(\delta_{\alpha\beta}E_{ij}-\delta_{ij}E_{\beta\alpha}\big).
$$
If the least part on the normal momentum polynomials is at least $c$,
the first summand in parentheses contributes at least $jc$ at
exterior degree $j$. In fact split off the $c$th determinant power.
The remaining polynomial representation embeds unitarily in a tensor
power of $E$. The operator on each exterior factor and one tensor
factor is the positive evaluation followed by coevaluation on
$E^*\otimes E$. The horizontal summand in parentheses contributes
at least $-jl$ for horizontal degree $l$ in the moving labels, since
each two-factor operator is minus interchange. The leading sum is
nonnegative. Thus there is no positive-degree cohomology when $c>l$.
All terms in this argument preserve the block types after adjoining
the exterior factors. The estimate also works if the full polynomial
space is first split by the types of its spectator tensors.

For the normal tests the required normal exponent is eleven.
All the normal $X,W$ polarizations and any argument $b$ supply dual
labels, as do the shear cochains. Only a mixed extra label can supply
one ordinary normal index. Thus $c\ge10$. The horizontal degree
before taking the shear cochains is $4+2k+g\le9$, giving the
strict inequality. In the extra sheaf tests the bounds are
$$
\begin{array}{c|cc}
 & c\text{ at least}& l+j\text{ at most}\\\hline
 \text{all }W\text{ at vector degree three}&8&8\\
 \text{one vector at degree four}&8&8\\
 \text{one further normal action into that term}&8&6
\end{array}
$$
where $j>0$ suffices. The weights are detailed in the global comparison.

Divergence imposes the homogeneous equations $z_i(u_i)=0$. They
commute with the shear, and their Koszul resolution removes a
polarization and one momentum together, preserving the bounds. For
at least two remaining normal waves the equations form a regular
sequence. Away from zero momenta the equations are independent, a
specified group of $b$ zero momenta with at least two nonzero loses
$3b$ base coordinates and gains $b$ amplitudes, and all zero loses
$3(n-1)$ base coordinates and gains $n$ amplitudes on $n$ waves.
Thus the complete intersection has the expected dimension. It is
generically reduced and has no embedded component. The multilinear
part gives the required coordinate module. With fewer waves there
are no terms at this high normal degree. Taking the resolution first
or shear cohomology first proves both vanishing in positive shear
degree and the existence of shear-invariant lifts before imposing
divergence.

## Positive vector slots

A positive slot requires zero on setting its entire momentum to
zero. For a plane Hamiltonian the required order is at least two
since its vector already contains a plane momentum. Use the
alternating restriction complex on the specified normal-wave slots
with a condition. Off the joint zero of the normal momenta one
eliminates a slot with nonzero normal momentum, leaving independent
slots, so the complex resolves the simultaneous kernel there. The
product of the positive-slot modules also gives this kernel there.

Here are the degree details at the joint zero. One can first work
with the product of the unbalanced modules and its restriction
complex and impose balance by a Koszul resolution. Eliminate a
horizontal momentum freely before imposing the normal balance if
there are no positive truncations. For terms with zero slots, on the
remaining $n'$ normal waves with no positive truncations the
divergence resolution just given has length $n'$ and normal shifts
at most $n'$. Hence local cohomology at the joint zero can occur only
in normal degree at most $n'-3(n'-1)$. At one or zero waves normal
degree is zero. For the product of positive-slot modules, one can
instead use the following free resolutions to see the same exclusion
at high degree. Before balance a normal-wave module is the quotient
by its momentum relation, with a linear resolution generated in
degree zero. Passage to the positive module gives a linear resolution
generated in degree one, by the constant-quotient sequence. Its
length is at most four over the five momentum variables. For $n'$
slots the normal shifts are at most $5n'$ over the balanced base. The Hamiltonian labels only impose horizontal conditions. Local
cohomology therefore has normal degree at most $2n'+3$, even at
$n'=7$. Positive homology of these balanced resolutions is supported
at the joint zero, by eliminating a slot as before. The bound applies
also to the homology and to the balanced product, by the same local
cohomology comparison as in the [point calculation](point.md#integrated-coefficients).
In detail, the Čech calculation on the free terms is zero in the
weights used. On the homology page the strictly negative degrees
of the resolution are already supported at the origin and lie only
in Čech degree zero, so there are no further differentials. Comparing
the augmented restriction complex with its restriction to the open
now proves its exactness in these weights. The normal polynomial
degrees used here are at least $3\cdot8$, with the possible missing
one index in the last sheaf estimate already included in the bound
on $c$.

For clarity one also needs the restriction calculation **after taking
shear invariants**. For $N$ wave labels in total, including $k$
Hamiltonians, on a dense open the two plane rows modulo the shear
each have $N-4$ independent coordinates. Indeed the normal momenta
are balanced and span three dimensions. If the normal rank is always
smaller there is no high normal determinant term. A shear-invariant
polynomial needing a positive second horizontal row is therefore
zero when $N\le5$. The horizontal shape has this property in every
use here, including the mixed extra component. In the transport
calculation below we need positive shear degree only on complexes
with $N\le5$, so all the restriction terms in degree zero already
vanish. In the global comparison there can be seven labels.
After two zero restrictions only five remain. After one restriction
a surviving invariant lifts by taking a shear-invariant polynomial
before divergence as above. Keep the missing polarization as a passive label.

On any six remaining labels in the global comparison the plane
shape is a rectangle $(l,l)$, with $l\ge3$, whenever a nonzero
single restriction occurs. There is no extra linear label in this
case. On the balanced six-wave set the polynomial is divisible
by the $l$th power of the balanced determinant. Indeed for fixed
generic normal momenta the two plane rows modulo shear each have
two coordinates, hence the only semi-invariant is the indicated
power of the area. Its coefficient is polynomial before imposing
divergence, since the normal rank failure has codimension at least
two on six normal waves and the coefficients agree on all charts
of normal minors. With one Hamiltonian the single restriction
can also have six total labels. Then five normal waves remain,
with the same codimension bound two. The unique plane area includes
the Hamiltonian momentum. Thus in either case change the determinant
factors as follows. To restore label $i$, in the first determinant
combine $p_i$ with a normal label $a$, and in the second combine
$p_i$ with a different normal label $b$. Evaluate any further
factors and the normal coefficient combining $p_i$ with $a$.
This still lifts the prescribed invariant. On setting any other
momentum to zero at least one of the two determinants has a zero
slot. This proves simultaneous surjectivity. Hence the restriction
calculation gives the claimed positive-degree shear vanishing on
positive slots as well.

## Passing to invariant primitives

Use the double complex of normal transport and the shear differentials.
The two actions commute before the total-complex sign because both horizontal
and normal momenta add on a merged wave. In the indicated degree of
each transport test first take ordinary transport. At shear degree
$j$ this is the test with $n-j$ waves and $j$ passive exterior
labels in [the enumeration](point.md#horizontal-degrees-used-in-the-eleven-constant-calculation).
The bound $j\le4$ used there follows because at least one $W$ remains
and the maximum allowed vector degree is four except at $k=e=0$.
In that case horizontal degree four itself excludes higher $j$.
Every group on the diagonal vanishes by the point calculation.
Therefore an invariant closed input has a total primitive.

Remove the largest positive shear degree $j$ of that primitive.
Its coefficient is shear closed, with $N\le 7-1-j\le5$ available
labels. By the calculation above subtract a total boundary to remove
it. Descending in $j$ leaves a shear-invariant primitive at degree
zero. Projection to the required block types and permutation
symmetries commutes with the construction. At five or fewer total
labels, including Hamiltonians, this primitive is necessarily zero
by the horizontal shape. This proves both the primitive assertion
and the literal vanishings used in the main calculation.
