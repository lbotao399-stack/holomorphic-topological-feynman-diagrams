# Finite Pfaffians for the signed leading coefficient

All multiplicities in the [active projective formula](split_boundary.md#boundary-statement)
can be summed at once. The result at order six uses only
matrices of size zero, two and four. It leaves ordinary integrals
on finitely many disks. The formula concerns the leading tail
of the signed static mean, whose nonvanishing is open.

## Formula

Use an active disk with an odd number $b$ of interior vertices.
Label the root $0$ in the matrices here and use the remaining
$n=b-1$ labels in order. Fix all positions and normalize the sum of
the incident lengths at the root to one. Denote the length from
the root to $i$ by $p_i$, using zero on missing edges. In matrix
expressions $p$ includes only the $n$ other interior vertices.
Keep the area $a$ of the [projective formula](split_boundary.md),
computed using **all** root neighbors including exterior corners,
with its convention of twice the polygon area.

Write $w_{ij}$ for the other lengths, $m_i$ for the total incident
length at $i$, and $M$ for the nonroot Laplacian with diagonal
$m_i$ and off-diagonal $-w_{ij}$. All differentials below are
on the projective fibre at fixed positions. Put
$$
 \begin{aligned}
 G&=M^{-1}, & H&=Gp, & \gamma&=1-p^{\mathsf T}H,\\
 K&=\tfrac14\,dM\,G\wedge dM, &
 U&=\tfrac12(dp-dM\,H), &
 V&=\tfrac14(2a\,dp-p\,da).
 \end{aligned}
$$
The Schur complement $\gamma$ is positive since the full
grounded Laplacian with first row $(1,-p^{\mathsf T})$ is positive
definite. $K$ is skew with entries of degree two. Introduce
commuting formal scalars $s,u$ and define the polynomial
$$
 F(s,u)=\operatorname{Pf}\!\left(
 K_{ij}+s(U_i+uV_i)\wedge(U_j+uV_j)
 \right)_{1\le i,j\le n}.
$$

In (3) of the cited formula include the multiplicity factors
$\prod_i(d_i-2)!!/\prod_e n_e!$ over nonroot interior vertices
and undirected interior edges, respectively. **Replace their
entire sum over admissible multiplicities** by
$$
 \boxed{\displaystyle
 \frac1{\sqrt{\det M}}\sum_{r=0}^{n/2}
 \frac{(r+1)!}{(2r-1)!!}\left(\frac2\gamma\right)^{r+2}
 [s^r]\left(6a F(s,0)+[u]F(s,u)\right).}                     \tag{1}
$$
Here $(-1)!!=1$. Keep the signs, active face insertions and
global factors from [the averaging rule](split_boundary.md#averaging-the-insertions).
In particular the empty matrix gives $24a$. At $n=4$ the three
scalar weights before the determinant are $4/\gamma^2$,
$16/\gamma^3$ and $32/\gamma^4$.

## Proof by marked Gaussian moments

Let $N$ be the total multiplicity on root edges. The only
parity restrictions needed are odd degree at every nonroot
interior vertex. They imply that $N$ is even. Use
$$
 C_N=\int_0^\infty s^{N/2+1}e^{-s/2}\,ds.
$$
At each nonroot vertex, mark an occurrence of one incident edge.
Give a marked incidence the one-form
$$
 L_{ij}=\tfrac12d\log(w_{ij}/m_i),\qquad
 L_{i0}=\tfrac12d\log(p_i/m_i)+
                 \tfrac u4(2a\,d\log p_i-da).
$$
Only present interior edges are used. Wedge the chosen forms
in vertex order, summing over the individual occurrences.
Taking six times $a$ times the constant term plus the coefficient
of $u$ produces exactly the two parts of (3) after extracting
the row monomials. In particular the root mark in the second part
has $n_i$ choices, where $n_i$ is that edge's multiplicity.

Use real variables $y_i$ with measure
$\prod_i e^{-m_i y_i^2/2}dy_i/\sqrt{2\pi}$. At each end of an
interior edge an unmarked incidence contributes $y_i$, and
a marked incidence replaces it by $L_{ij}$. The root always
contributes $\sqrt s$ and has no mark. The scalar moment at a
nonroot vertex is
$$
 \int_{\mathbb R} y_i^{d_i-1}e^{-m_i y_i^2/2}
                     \frac{dy_i}{\sqrt{2\pi}}
     = (d_i-2)!!\,m_i^{-d_i/2}
$$
for odd $d_i$, and zero for positive even $d_i$. A vertex of
degree zero has no mark and gives no term. The edge weights are
$w_{ij}$ or $p_i$ per occurrence. These supply the full numerator
because the two half-powers on one edge multiply to one full
power, including at the root.

The exponential generating function of unmarked occurrences is
$$
 \exp\left(\sum_{i<j} w_{ij} y_i y_j+
                   \sqrt{s}\,p^{\mathsf T} y\right).
$$
The remaining marks have two types. A shared occurrence used
at both ends supplies $w_{ij} L_{ij}\wedge L_{ji}$. Single marks
at vertex $i$ supply
$$
             \sqrt s\,p_i L_{i0}+\sum_{j\ne i}w_{ij} y_j L_{ij}.
$$
There is no correction to the factorials. For instance, two
distinct occurrences from a group of $k$ give $k(k-1)$ choices,
cancelling exactly the last two factors of $k!$.

At fixed positive lengths all series here can be integrated
termwise. For absolute values replace $y$ by its entrywise
absolute value and retain the Gaussian. The exponent is a
negative definite quadratic in $(\sqrt{s},|y|)$ by the full
grounded matrix. The finitely many marks introduce only
polynomial factors. The later integration on the fibres and over
positions uses [absolute convergence of the active series](split_boundary.md#absolute-convergence-of-the-active-series).

Completing the square gives mean $\sqrt s H$, covariance $G$
and prefactor $e^{-s\gamma/2}/\sqrt{\det M}$, with $s\,ds$
still to integrate. The mean of the single mark is
$\sqrt s (U_i+uV_i)$, since $MH=p$. The two-mark contribution
including the Gaussian covariance is
$$
 w_{ij} L_{ij}\wedge L_{ji}
 +\sum_{k,l} w_{ik}w_{jl} G_{kl} L_{ik}\wedge L_{jl}=K_{ij}.
$$
Use zero for an absent edge or a diagonal entry in this sum.
Indeed the matrix of internal one-forms $w_{ij}L_{ij}$ with zero
diagonal equals $(\operatorname{diag}(d\log m_i)M-dM)/2$.
The three extra terms containing a logarithmic derivative of
$m_i$ or $m_j$ in its covariance cancel the shared occurrence.

The Gaussian moment rule now sums every partial pairing of
vertices once. A pair uses $K_{ij}$, and all unpaired vertices
use their single means. The sign is precisely that for restoring
the row order in the exterior product. Packaging this sum in the
Pfaffian requires dividing the coefficient of $s^r$ by
$(2r-1)!!$. In fact the $2r$ single means have that many pairings.
For each such pairing the Pfaffian sign and the sign from
restoring the wedge order cancel one another on these vertices.
Finally integrate $s^{r+1}e^{-s\gamma/2}$ to obtain (1).

## Independent coefficient test

The [program](tail_pfaffian.py) inserts a scalar variable on
every interior edge occurrence, leaving the diagonal totals,
the area and the projective chart fixed. In (1) multiply the
off-diagonal entries of $M$ and the entries of $p$ by that
variable, also in their differentials. The proof above applies
coefficient by coefficient. Multiply both evaluations by
$\sqrt{\prod_i m_i}$ to use rational Taylor coefficients.
One calculation loops over the multiplicities and evaluates
the derivative rows directly. The other uses minors for $G$
and alternates the Pfaffian over the free tangent variables.
The two parts of the answer are checked separately through
degree fourteen at $b=3$ and degree nine at $b=5$.

The [receipt](tail_pfaffian.json) also evaluates the whole
resummed density at one exact point for every choice of root on
all the [enumerated disks](tri.py) of these sizes. It swaps the
root to label three before assigning the lengths of the
[split test](split_tail.py), normalizes the root total and drops
the last free length direction before passing to the quotient.
The discarded direction has nonzero radial component in the
sense that the common scaling vector has a nonzero entry there.
There are 21 nonzero tests among 39 at size three and 471 among
1,995 at size five. A zero at one point does not prove vanishing
as a form. No orientations between different disks are inferred
from these tests.

~~~sh
python3 -B tail_pfaffian.py | cmp - tail_pfaffian.json
~~~

## Rooted support theorem

For the full resummed form (1) every separating triangle must
strictly enclose the root or have the root at a corner. At most
one may have the root at a corner, and its strict interior must
then have odd size. The conditions are necessary at every odd
size. They also [suffice at every odd size](rooted_chains.md)
for nonvanishing somewhere before integration. The proof here
includes a direct sufficiency check through size five.

**Proof of necessity.** Fix a separating triangle with corners
$S$, inner set $I$ of size $m$, and root outside $I$. Use the
[compensated scaling](support.md#an-internal-scale-direction)
of its inner edges, subtracting the three effective conductances
from its sides to first order. This preserves all positions.
We work first with noncollinear corner positions. The harmonic
interpolation $L$ from the three corners is constant along the
position fibre since its rows are the barycentric coordinates
of the inner positions. Ground the root and use the scalar
coordinates $z_I-Lz_S$ and the other nonroot coordinates.
In this fixed basis $M$ and $dM$ are block diagonal with an
inner block of size $m$. Under a constant basis change by $B$
the matrix $K$ changes by congruence and the one-form columns
$U,V$ by $B^{\mathsf T}$, interpreting $p$ as a covector.
Consequently all top terms acquire the same nonzero factor.

The harmonic function with root value one and exterior values
zero has nonroot values $H$. Its inner residual in these
coordinates is zero if the root is absent from $S$ and is
the root column of $L$ otherwise. Thus $dH$ has no inner
part and $U=M\,dH/2$ has only outer rows. The compensated
scaling differentiates just the inner block of $M$, by that
block itself, before normalizing the root total. It kills
$dH$ since the outer Dirichlet problem with the root held at
one is unchanged. Restoring the root total adds a common
scaling, which also kills $dH$. Both scalings annihilate $K$
by contraction, using the block decomposition.

If the root is absent from $S$ no incident length changes, so
$V$ also vanishes on this tangent. This forces the top form
to vanish. For two triangles with the root at a corner, the
two scale tangents are independent modulo common scaling by
the [nested or disjoint support argument](support.md#consequences-for-the-pfaffian)
applied to the full grounded metric **including** the root.
Every term has at most one $V$, so it vanishes on the two
directions together.

Finally, with a single corner triangle, an even $m$ would require
all $m$ inner rows to come from inner pairs of $K$. On the inner
disk there are $3m$ lengths and $2m$ independent equilibrium
constraints at fixed positions. Indeed a dependence would give
velocities vanishing at the three corners with zero first
variation of every squared edge length. Propagate from a fixed
side through adjacent nondegenerate triangular faces to see that
all velocities vanish. Thus the inner block depends on at most
$m$ parameters, and its curvature annihilates their common scale.
A product of inner pairs of degree $m$ is zero. This proves the
parity condition. All the arguments on generic configurations
extend to regular charts by continuity.

## Counting the survivors

Call a positive-size disk elementary if it has no separating
triangle. With labelled outer corners and unlabelled interior,
let $I_j$ count elementary disks of size $j$ and $R_j$ count
their pairs of an interior vertex and an incident triangular
face. At odd sizes the number of allowed rooted disks is the
coefficient of the corresponding power of $y$ in
$$
 \frac{\sum_{j\ge1} j I_j y^j+
       (\sum_{j\ge1} R_j y^j)(\sum_{k\ge1,\ k\ {\rm odd}} I_k y^k)}
      {1-\sum_{j\ge1}(2j+1) I_j y^j}.
$$
In fact the strict ancestors form a chain. Cutting at its
outermost triangle leaves an elementary disk with one chosen
face among $2j+1$ in which to continue. At the end the root
lies in an elementary disk, possibly with one odd elementary
child in an incident face. A deeper child there would either
miss the root or supply a second corner triangle. The
decomposition is unique by nesting. Starting the oriented
ordering of each cut triangle by any fixed convention gives
the same counts since fixing the ordered exterior determines
all labels by propagation across faces.

| Interior size | All rooted | Elementary | Only strict ancestors, at least one | With a corner triangle | Nonzero somewhere |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 0 | 0 | 1 |
| 3 | 39 | 3 | 9 | 9 | 21 |
| 5 | 1,995 | 60 | 213 | 198 | 471 |

For sufficiency the size-one form is $24a$. The program compares
the rule **for each root** against the exact values above and
independently reconstructs the three survivor columns from the
elementary counts. Each allowed pair gives a nonzero value of
the combined form. The corner cases use the replacement term
alone. For excluded pairs the proof gives identical vanishing,
including after multiplication by arbitrary regular scalar
weights. The [size-seven calculation](rooted_support.md) extends sufficiency
by another two vertices. For five active vertices the
[uniform denominator theorem](active_poles.md) also evaluates
three integrations on every elementary disk and proves sharpness
on the five resulting signed densities.
The [independent calculation](../../../../../notes/reviews/2026-12-13-active-bundles.md)
reconstructs them by edge interpolation and Gaussian quadrature.
The [relative scale formulas](separating_tail.md) cover all 411
survivors with separators. The [harmonic height rank](rooted_rigidity.md)
and its exact distribution hold for arbitrary size.
