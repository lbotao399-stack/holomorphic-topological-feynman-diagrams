# A global polynomial primitive for the fivefold bulk equation

The [fibre argument](README.md) assigns numbers to fusions on one
generic configuration. Here we obtain **one symmetric polynomial
on the final momenta**, independent of the presentation of a
configuration by fusions. The argument uses the soft conditions of
the primary problem. No worldsheet existence statement is used.

## Statement

Work over characteristic zero. Put $m=2g$ with $g\ge3$. Use the
[primary potential complex](../README.md#genus-three-bulk-consistency-and-the-trace-counterterm)
on conserved five-component covectors $p_i$. A potential is an
equivariant polynomial array $A_i$ on $m+4$ slots, invariant under
simultaneous relabelling of momenta and rows. The covariance under
an invertible change $R$ of the covectors is
$A_i(Rp)=(\det R)^m R A_i(p)$. All entries vanish at least twice
in each soft momentum, on the conserved locus. Take the class modulo
common rows and longitudinal terms $a+c_i p_i$.
A trace $C$ has $m+3$ conserved slots, determinant weight $m$,
is symmetric and has the same double vanishing in each argument.
Write $C_{ij}$ for its value after summing slots $i,j$.
Its variation is represented by
$$
                (\delta C)_i=\sum_{j\ne i} p_j C_{ij}.                 \tag{1}
$$

**Theorem.** Every potential class with zero transverse cubic
variation is the variation (1) of a unique such trace. The primitive
can be found by linear equations over the ground field, including
when the coefficients are specified by integrals. In the dimensions
of [the character calculation](../README.md#the-full-quadratic-soft-three-loop-bulk-target)
this gives the ranks

| $g$ | Potential quotient | Kernel | Rank of cubic variation |
|---:|---:|---:|---:|
| 3 | 518 | 18 | 500 |
| 4 | 213877 | 2398 | 211479 |
| 5 | 118767557 | 1005099 | 117762458 |

Uniqueness is also proved by [transverse trace injectivity](../README.md#injectivity-of-the-transverse-trace-variation-at-every-positive-genus).
We give the construction of the primitive. It suffices to work
over the complex numbers, since all the final polynomial
conditions and the linear map are defined over the rationals.
Passage across field extensions preserves ranks. We use generic
coordinates for the proof of identities of polynomial classes.
If an array is a gauge generically, its rational gauge coefficients
are regular wherever all slots are nonzero and two are nonparallel,
by solving the injective gauge matrix there. The complement has
codimension at least two, so these coefficients are polynomial.
This applies for any number of slots used below, at least three.

## Soft extraction and the leaf equation

On $m+5$ waves take motions, namely vectors $v_i$ with
$\sum v_i=0$ and $p_i(v_i)=0$. As in the
[exterior calculation](README.md), consistency implies
$$
          \sum_{i<j} L_{ij}\wedge A^{ij}=0,\qquad
          L_{ij}(v)=p_i(v_j)+p_j(v_i).                                \tag{2}
$$
Here $A^{ij}(v)$ evaluates the array on the fused configuration,
using $v_i+v_j$ at the fused slot. The longitudinal ambiguity
there is a multiple of $L_{ij}$. Indeed the two contractions
after fusing remove two out of seven vector factors, with the
remaining five tested by the volume of vector addition.
Wedge multiplication by this volume tests the two-form on the
kernel of addition. Addition from the direct sum of the
transverse spaces is surjective for two nonparallel momenta.
The exterior tests use all ranks through four at each slot.
Nothing in this implication requires prior reciprocity.
The variations (1) satisfy (2) by cancellation of disjoint
pairs and the three terms on triples.

Insert $h$ additional soft momenta $t_s q_s$ in an array,
leaving $N=m+4-h$ hard momenta with sum zero before the
insertion. Balance by shifting one hard argument. Extract the
coefficient of $\prod_s t_s^2$, retaining only the **hard rows**.
Double softness makes this independent of the balancing choice,
since in independent soft and hard variables the polynomial is
divisible by that product. Polarize the $q_s q_s^{\mathsf T}$,
then set all the symmetric matrices equal to $H$. Call the
result $A_h(H;p)$. We take the usual diagonal of a multilinear
form, with no factorial. Its class is again taken modulo the
hard gauge. Gauge changes between doubly soft representatives
respect these hard classes. Indeed on the hard rows the gauge
matrix has an invertible maximal minor at generic hard momenta
even before inserting the soft waves. The hard gauge coefficients
of the difference therefore have the full soft divisibility.

For $h=m+1$ there are three hard momenta. The extraction is
identically zero. Under joint scaling by $t$ the five-row
determinants vanish to order at least three because the
unshifted hard span has dimension at most two. Each array
entry is a linear combination of products of $m$ such
determinants and one covector by invariant theory. Equivalently
scale the three complementary coordinate directions by $t$
in the covariance law, leaving bounded inputs after this
scaling is factored out. Thus the order is at least $3m$,
greater than $2(m+1)$.

The top case $h=m$, with four hard slots, is also zero in
the hard quotient. Fix the three independent hard momenta to
the first three coordinate vectors, so the fourth is minus
their sum. Under scaling of the last two directions a hard
row of $A_m$ has required degree $2m$ on the first three
components and $2m+1$ on the others. Its degree in $H$ is
$m$. Hence only the lower two-by-two block of $H$ enters
and the output lies in the first three coordinates. Every
permutation of the four hard momenta is realized on that
three-space with determinant $\pm1$, leaving this block
unchanged. The determinant power $m$ is even. Thus the row
at any one slot is fixed by the stabilizer of that slot,
whose fixed space is precisely the line of its momentum.
All these rows are longitudinal.

Suppose $0\le h\le m-1$ and the class of $A_{h+1}$ vanishes.
We show that at $H=I$ the one-form
$$
            \alpha=\sum_{i=1}^N A_{h,i}(I;p)\cdot dp_i               \tag{3}
$$
is closed on the fibres of the squared lengths
$\ell_i=p_i^{\mathsf T}p_i$ on the space $\sum p_i=0$.
The dot is complex bilinear. These fibres at regular points
have precisely the motions as tangent directions in this frame.

Apply (2) with $h+1$ soft slots and $N$ hard ones.
Set all soft motions to zero. Any two hard motions at a
generic hard point extend analytically to hard motions of
the balanced family, since the constraints retain full row
rank. In the coefficient of $\prod t_s^2$ the hard-hard pairs
contribute zero. Their potential has leading hard class
$A_{h+1}$ evaluated at the fused hard momenta, and any
longitudinal term at the fusion is killed in the wedge.
Soft-soft pairs contribute identically zero.

For a hard-soft pair $i,s$ one has $L_{is}(v)=t_s q_s(v_i)$.
Extract the quadratic coefficient in the other soft waves
first. The potential on the remaining hard slots is then
the $h$-fold extraction evaluated at the point with $t_s q_s$
transferred from the balancing slot to $i$. At order zero
in $t_s$ it is independent of $i$. Consequently all terms
differentiating motions cancel by $\sum_i q_s(v_i)=0$,
and likewise for the second motion $w$. Only the derivative
of the **array** along the transfer remains. Polarizing and
taking all matrices equal to $I$, the sum over $i$ of
$q_s(v_i)$ times the transfer derivative is the derivative
along $v$, since $\sum v_i=0$. Each soft choice gives the
same result. Thus the coefficient is
$(h+1)d\alpha(v,w)$, proving the assertion.

## Relative polynomial integration

For $N\ge4$, any polynomial one-form (3) closed on the
generic length fibres has a polynomial primitive there.
Here is a proof with a degree bound. The differentials
$d\ell_i$ are independent except where a slot vanishes or
all slots are collinear. A dependence requires the multiples
of all $p_i$ to be the same covector. These exceptional loci
have codimensions five and $4(N-2)$, respectively.

On the conserved affine space let $\Omega^j$ be polynomial
differential forms and let $B$ be the free module of $N$
columns with basis sent to $d\ell_i$. A polynomial two-form
zero on fibre tangents is globally a sum of $d\ell_i\wedge\beta_i$.
Indeed the sequence
$$
       0\longrightarrow \operatorname{Sym}^2 B
         \longrightarrow B\otimes\Omega^1
         \longrightarrow\Omega^2
$$
uses symmetrized insertion and then wedging. It is exact at
the first two terms on the independent locus by splitting
off the $d\ell_i$. A rational symmetric preimage of a kernel
element is unique and regular there, hence polynomial by
codimension. This gives exactness at the first two terms
globally. The cokernel has a free resolution of length at
most two, so its associated primes have height at most two
by the depth inequality in a regular local ring. It cannot
have a nonzero element supported on the exceptional locus.
This proves the two-form assertion.

Write $d\alpha=\sum_i d\ell_i\wedge\beta_i$. The identity
$d^2\alpha=0$ restricted to two tangent arguments and one
arbitrary argument gives $d\beta_i=0$ on tangent pairs by
independence. If the coefficients of $\alpha$ have degree
$d-1$, choose the $\beta_i$ of degree $d-3$ by homogeneity.
Thus by induction $\beta_i=d f_i$ modulo the length
differentials. In this argument there can still be a
two-length remainder: in general one has
$$
            d\big(\alpha+\sum_i f_i d\ell_i\big)
                      =\sum_{i<j}c_{ij}\,d\ell_i\wedge d\ell_j .
$$
The coefficients $c_{ij}$ are polynomial, by the same
independence and codimension argument. Applying $d$ and
evaluating on one tangent and two arbitrary arguments shows
each $c_{ij}$ is constant along the generic fibres.

Such a polynomial is a polynomial in $\ell$ alone. Indeed in
a complex Witt frame write
$\ell_i=2a_i c_i+2b_i d_i+z_i^2$. With generic conserved
$a,b,z$ fixed, the length map on conserved $c,d$ has full
rank, since the rows $(a_i,b_i)$ are nonzero and nonparallel.
Keeping free dual coordinates gives a rational coordinate
system including all the lengths. In characteristic zero,
vanishing of the remaining derivatives gives a rational
function of the lengths. Fixing generic constants in the
free variables realizes a polynomial section, proving
polynomiality. This works already for three slots.

The two-form remainder on length space is closed since
pullback is generically a submersion. Subtract a polynomial
primitive in the lengths, then integrate the resulting
ordinary closed form on the conserved vector space. Both
steps use contraction by the Euler vector divided by the
positive total degree, counting differentials as well.
This proves existence of a homogeneous polynomial
$\Psi(p)$ of degree
$$
                 d=5m+2-2h,\qquad d\Psi=\alpha\bmod d\ell_i.
$$
Average it under the finite permutations and real orthogonal
group, or solve the corresponding linear equations in the
invariant subspace. As $m$ is even, (3) is invariant. The
result is invariant under the complex orthogonal group as well.

## Removing the inverse-metric poles

For $H=RR^{\mathsf T}$ invertible let
$$
         F(H;p)=(\det R)^m\Psi(R^{-1}p),\qquad
         r=(d-m)/2=2m+1-h .
$$
Here $R^{-1}$ acts on every momentum. Orthogonal invariance
makes this independent of the square root. It is rational
in $H$ with polynomial dependence on $p$. For example use
symmetric elimination with rational pivots and their square
roots. Orthogonal sign changes remove all odd occurrences
of these square roots. A constant basis change allows such
elimination around any nonsingular symmetric matrix, so
only the determinant can occur in the denominator. The
determinant divisor is irreducible by the dense rank-four
congruence orbit, with simple vanishing there. The degree
in $H$ is $h-1$. By covariance,
$$
        H\partial_i F=A_{h,i}(H;p)\quad\bmod a+c_i p_i,               \tag{4}
$$
where gradients in the conserved momenta are taken up to
a common vector. The freedom to subtract a polynomial of
the lengths from $\Psi$ leaves (4) unchanged.

We first fit $\Psi$ on **all planar** conserved configurations
by one polynomial in their squared lengths. At this step
$h\le m-1$ and $N\ge5$.

### A chord test

Let $x=(x_i)$ be a conserved scalar tuple, $x_i'=\epsilon_i x_i$
another conserved tuple with arbitrary signs $\epsilon_i=\pm1$,
and $z=(z_i)$ any conserved scalar tuple. Consider
$$
 f(s,u)=\Psi\big((\sqrt{1-s}\,x_i,\sqrt s\,x_i',\sqrt u\,z_i,0,0)_i\big).
$$
Independent coordinate reflections make this polynomial, with
$[u^a]f$ of degree at most $d/2-a$ in $s$. Here and below
$[u^a]$ extracts a coefficient. Use
$$
 \begin{aligned}
 H&=\operatorname{diag}(s,1,1,1,1),\\
 p_i&=(\sqrt{1-s}\,x_i,x_i',\sqrt{u/s}\,z_i,0,0),\\
 v_i&=\left(-\frac{x_i}{2s\sqrt{1-s}},\,\frac{x_i'}{2s},\,0,0,0\right).
 \end{aligned}
$$
Then $p_i(v_i)=0$ and $\sum v_i=0$. Differentiating $\Psi$
on the chord gives
$$
 \partial_s f=s^r\sum_i (H\partial_i F)(v_i)
             =s^r\sum_i A_{h,i}(H;p)(v_i).                            \tag{5}
$$
Indeed in these variables $F=s^{-r}f$ and the first two
components of $s^r H\partial_i F$ are the two derivatives
of $\Psi$ multiplied by $s,\sqrt s$ respectively. The
motion pairing in (5) uses the pointwise **momentum**
derivatives, without a derivative of the metric. Equality
holds even at nongeneric momenta by polynomial extension of
the gauge coefficients.

For $a\le m/2$ the coefficient $[u^a]\partial_s f$ vanishes
to order at least $r-a-1$ at $0$ by (5). At $1$ it has
the same order by swapping the first two coordinates. Its
degree is at most $d/2-a-1$. Since
$$
        2(r-a-1)-(d/2-a-1)=m/2+N-4-a>0 ,
$$
it is zero. For $a>m/2$ it vanishes by (5) alone. Scale
the third coordinate in the array covariance law. A component
paired with $v_i$ has weight $m$ in that coordinate, counting
both the momenta and the symmetric matrix entries, with
nonnegative weights in each polynomial factor. Thus the
third momentum components cannot have degree $2a>m$.
In particular evaluating at $s=0,1$ and using orthogonal
invariance gives
$$
               \Psi((x_i,z_i)_i)=\Psi((\epsilon_i x_i,z_i)_i).        \tag{6}
$$
Zeros in the remaining three coordinates are understood.

### Two reflections on a triple

On planar tuples, (6) includes reflection of any two vectors
across their sum, fixing all others. Indeed take the first
axis perpendicular to that sum, and reverse just those two
first coordinates. Such a reflection is a rational involution
on the open set where the sum has nonzero square. It fixes
all lengths and the total vector. In a triple $i,j,k$ the
composition of the two reflections on $i,j$ and $j,k$ has
infinite order as a birational transformation. At a collinear
tuple $(x_l,0)$ with nonzero pair sums both fix the point.
On transverse displacements $y$ in this triple with sum zero
the first gives
$$
 y_i\longmapsto \frac{2x_i(y_i+y_j)}{x_i+x_j}-y_i,\qquad
 y_j\longmapsto \frac{2x_j(y_i+y_j)}{x_i+x_j}-y_j,
$$
and the second has the corresponding formula on $j,k$.
The trace of the product on the two-dimensional space is
$4x_i x_k/((x_i+x_j)(x_j+x_k))-2$, nonconstant. A fixed
finite order would allow only finitely many trace values.
The other momenta can balance this triple arbitrarily.

The field generated by the outside momenta and the three
lengths has transcendence degree one less than the full
function field on conserved planar tuples. At fixed outside
momenta, a tangent preserving the three lengths has each
velocity a multiple of its vector rotated through a right
angle. The two total-momentum equations leave one dimension
generically. If the invariant $\Psi$ were transcendental
over this field then adjoining it would leave a finite
extension to the full function field. Its automorphism group
would be finite, a contradiction. Hence its differential
vanishes on this one-dimensional tangent. Such tangents
on triples span the tangent to all length constraints.
Choose two independent planar vectors, and use those two
and each other vector in turn to span the relations among
the rotated vectors.

It follows that the planar $d\Psi$ is a linear combination
of the $d\ell_i$ over the function field. Its coefficients
are polynomial because the locus of dependence in the
plane has codimension at least two. Indeed a zero slot
costs two equations and collinearity has codimension $N-2$.
Each coefficient's differential again annihilates all
length-preserving tangents by $d^2\Psi=0$. Induction on
degree, with Euler contraction to recover $\Psi$, now
gives a polynomial $P(\ell)$ on the plane. Symmetrize $P$
and subtract that same length polynomial in five dimensions.
This preserves (4).

### The last possible pole

Write $p_i=(x_i,y_i)$ in one plus four coordinates. Then
$$
 F(\operatorname{diag}(s,I_4);p)
                  =s^{-r}\Psi\big((x_i,\sqrt s\,y_i)_i\big).
$$
If any negative power remains, its leading coefficient $B(p)$
is homogeneous of some positive even degree $2a$ in $y$,
since the adjusted $\Psi$ vanishes on the plane. By (4),
$\operatorname{diag}(0,I_4)\partial_i B$ is a common
covector plus a multiple of $p_i$. For generic nonzero
$x_i$, the first component forces these multiples to be
$-b/x_i$ with a common scalar $b$. Therefore at fixed $x$
and on $\sum y_i=0$,
$$
           d_y B=-\tfrac b2\,d_y Q,\qquad Q=\sum_i y_i^2/x_i ,
$$
using the complex squared lengths in four coordinates.
By Euler contraction $2aB=-bQ$, so $B/Q^a$ is constant
in $y$. But $Q$ need not vanish when only one of the four
coordinates is used, for instance take two opposite nonzero
values with $x_1+x_2\ne0$. Then $B$ vanishes by the planar
identity. This contradicts a pole. By congruence the same
argument applies at every rank-four matrix. The rational
extension of $F$ is polynomial in $H,p$.

## Restoring cubic zeros on the hard slots

We need a consequence of the length argument, also used in
[trace injectivity](../README.md#injectivity-of-the-transverse-trace-variation-at-every-positive-genus).
On $M\ge4$ conserved slots, let $B(H;p)$ be scalar, polynomial,
of determinant weight $m$, and of degree $j$ in $H$, with
$0\le j\le m-1$. If $H\partial_i B$ is a gauge, then $B=0$.
Indeed at $H=I$ the length calculation gives
$B(I;p)=P(\ell)$, $\deg P=5m/2-j$. By covariance its value
at the diagonal degeneration above is
$$
             s^{-(2m-j)}P(x_i^2+s y_i^2).
$$
The squared lengths $y_i^2$ can be prescribed independently
in four dimensions by the same two Witt pairs. Thus every
derivative of $P$ of order less than $2m-j$ vanishes at
$(x_i^2)_i$ whenever $\sum x_i=0$. Consequently
$P((x_i^2)_i)$ as a polynomial on unrestricted $x$ is
divisible by $(\sum x_i)^{2m-j}$. All $2^{M-1}$ distinct
sign hyperplanes give the same divisibility. The degree
$5m-2j<2^{M-1}(2m-j)$ forces zero.

For $h=0$, the polynomial $F$ constructed above has degree
$-1$ in $H$, so is zero and (4) proves $A_0$ is a gauge.
Suppose $1\le h\le m-1$. We claim that $F$ vanishes to
**third order** in each remaining hard slot. In (4) the
gauge coefficients can be taken polynomial in all momenta
and $H$ by the minor argument in the statement. Each entry
of $A_h$ is doubly soft at every hard slot, by extracting
with another slot balancing. At an additional slot $s$
put $p_s=tq$ and subtract $tq$ at a different hard slot
$k$. At $t=0$ equation (4) on the other $N-1$ rows shows
the restricted $F$ has gauge gradient after multiplying by
$H$. The previous vanishing argument with $j=h-1$ gives
$F|_{p_s=0}=0$.

For clarity, write the right side of (4) as
$A_{h,i}+a+c_i p_i$. Subtracting two hard rows outside $s$
at $t=0$ differentiates the zero restriction. Thus every
$c_i$ for $i\ne s$ is zero there by generic nonparallelism.
Row $s$ minus row $k$ now proves vanishing of the linear
part of $F$ in the extra momentum. Repeating the outside-row
argument in degree one gives $c_i=O(t^2)$ for $i\ne s$.
Taking the first-order term of row $s$ minus row $k$ yields
$$
                   F=\tfrac12 t^2 c_s(0)\, q^{\mathsf T}H^{-1}q
                        + O(t^3)                                     \tag{7}
$$
for invertible $H$, with the remaining independent momenta
fixed. Here $c_s(0)$ denotes the restriction at $p_s=0$.
It is polynomial of degree $h$ in $H$ and determinant weight
$m$ by uniqueness of the gauge coefficients. At order two
on the outside rows the array term is the polarization
of $A_{h+1}$ on $H,\ldots,H,qq^{\mathsf T}$, a gauge by
assumption. The explicit $c_i p_i$ terms at that order
are longitudinal by their previous vanishing. Thus (7)
makes $H\partial_i c_s(0)$ a gauge on the remaining slots.
The same argument with $j=h$ gives $c_s(0)=0$, proving
the claim, including at singular $H$ by polynomiality.

## Lifting, subtracting and descending

Here is a useful lifting detail for the fewest hard slots.
For $N$ independent five-vectors, polynomial degree at
least $3N$, any polynomial on the conserved space vanishing
to third order in every slot lifts to one of degree at least
three **in each independent slot**. Work coefficientwise
in $H$. Before conservation take the tensor product of the
linear resolutions of the third powers of the slot ideals.
For one slot such a resolution has generators of degree
$3+j$ in homological degree $j$. For example order the
degree-three monomials by decreasing lexicographic order.
The colon of the preceding ideal by a new monomial is
generated by the variables of index less than its last
appearing variable. Replacing one last variable by an
earlier one proves inclusion in one direction, and the
first differing exponent proves the other. Adjoining each
generator uses the Koszul resolution of that quotient
shifted by three, giving the stated linear resolution.
Tensoring over independent variable groups preserves
exactness.

Restrict to conservation and sheafify on the projective
space of the conserved vector space. The resulting complex
ending at the product ideal is exact. Indeed near any
nonzero point eliminate one live slot. Its ideal is a
unit there with split resolution. The remaining groups
are independent, with product equal to intersection.
The given polynomial is therefore a section of the final
ideal twisted by its degree $d$. Global sections of the
initial generators surject onto these sections because
$$
        H^j(\mathbb P^{5(N-1)-1},\mathcal O(d-3N-j))=0
                              \quad (j\ge1,\ d\ge3N).
$$
This is the usual line bundle cohomology, applied to the
successive kernels of the twisted resolution. This proves
the lift even at $N=5$. Here $d-3N=2m+h-10\ge0$.
Choose a permutation-symmetric and determinant-equivariant
lift by averaging over permutations and the unitary group
with the coefficient character removed. Equivalently solve
the finite linear equivariance equations.

Use this lift of $F(H;p)$ with $N$ hard arguments. Polarize
its $h-1$ occurrences of $H$ on the dyads of $h-1$ further
momenta. Sum over all subsets of $h-1$ slots designated
as these quadratic arguments among the $m+3$ trace slots.
**Divide by $h$.** Call the resulting polynomial on
independent arguments $\widetilde C$, and its conserved
restriction $C$. It is symmetric, of weight $m$, and
doubly soft. Its joint symbol in exactly $h-1$ soft slots
is $F/h$ on the diagonal, since no hard slot of the lift
can supply a quadratic term.

For the variation (1) we require a doubly soft representative.
Write $Z_s=\widetilde C((p_i)_{i\ne s})$ on the $m+4$
boundary slots. Set
$$
           T_i=\sum_{j\ne i}p_j C_{ij}
                    -\sum_s p_s Z_s -(m-2)p_i Z_i .                   \tag{8}
$$
At a soft $p_s=tq$ all hard rows of (1) have first-order
term $tq Z_s|_{t=0}$. In row $s$, use
$C_{sj}=Z_s+t\,\partial_j(q)\widetilde C+O(t^2)$ on the
omitted tuple. The sum of the other momenta is $-tq$ and
$\sum_{j\ne s} p_j \partial_j(q)\widetilde C=mq Z_s$
by infinitesimal covariance. Thus that row has first-order
term $(m-1)tq Z_s|_{t=0}$. All constants vanish. This proves
the required softness in every slot after (8).

In the $h$-fold hard extraction of (8) every hard-hard fusion
and every omission of a hard slot vanishes. Each such term
still has $h$ soft arguments in $\widetilde C$, with only
$h-1$ quadratic places. For a soft partner $s$ of a hard row
$i$ the difference $p_s(C_{is}-Z_s)$ uses precisely the
first derivative in that soft slot. After extracting the
other $h-1$ soft slots this is
$q_s\partial_i(q_s) F/h$ at the multilinear level, with
the other dyads inserted into $F$. The derivative uses the
independent lift, whose choice changes the conserved
gradients only by a common vector. Taking all symmetric
matrices equal and summing the $h$ choices gives exactly
$H\partial_i F$ modulo the hard gauge. All extractions
with more soft arguments vanish in the hard quotient by
the same slot count. This verifies the normalization and
shows that subtracting $T$ kills the $h$-th class without
changing any higher zero class.

Start after the top case $h=m$ and descend from $m-1$ to
one, preserving (2) and double softness. At $h=0$ the
remaining potential is a gauge. Adding the traces from
all the steps proves the theorem. For uniqueness, if a
trace with zero variation had a largest nonzero extraction
of $h-1$ quadratic slots, the same hard-row calculation
would make its $H$-gradient a gauge. The length argument
forces it to vanish. Such a largest extraction exists for
a nonzero trace, since at $m-1$ soft trace slots the four
hard momenta span at most three dimensions, forcing order
$2m>2(m-1)$ by covariance as above. This uniqueness
argument can use a doubly soft lift by the same resolution
with second powers. Hard-hard fusions vanish on the conserved
tuples by maximality, since extracting any further soft slot
in a zero symbol still gives zero. In differences of hard rows
the common omissions in (8) cancel, as do the balancing
derivatives when differentiating the two fused trace values.
Thus the leading class is again $h$ times the gradient with
$H$ applied, as required.


The [five-hard-slot calculation](top.md) gives an explicit
basis of the maximal simultaneous quadratic symbol, full
variation minors through genus nine and independent rational
polarizations on seven soft directions.
