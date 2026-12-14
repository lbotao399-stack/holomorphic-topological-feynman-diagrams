# A smooth Gaussian primitive and a fixed-triangle bound

Use the disks, cycle orientation and positions of the
[three-point recursion](README.md). For $h>0$ let $C$ have the
interior face cycles as rows, $M=C\,\mathrm{diag}(t)C^{\mathsf T}$
and $W=C\,\mathrm{diag}(\sqrt{t})f$ with independent standard real
Gaussians $f_e$. For any nonzero constant column $b\in\mathbb R^h$
choose a row $B$ and $h-1$ rows $L$ such that $Bb=1$, $Lb=0$ and
$\det\binom B L>0$. Write $d(LW)^{h-1}$ for the ordered wedge of
the differentials at fixed $f$. Define
$$
 \alpha^*_{h,b}
 =2^{h-1}\mathbb E\!\left[
   \delta(LW)\operatorname{sign}(BW)^{h+1}d(LW)^{h-1}
 \right].                                                    \tag{1}
$$
The delta denotes evaluation of the Gaussian density in $LW$
at zero times the conditional expectation there. For $h=1$ this
oriented formula uses $b>0$.

For even $h$ this is a primitive,
$$
 d\alpha^*_{h,b}=\pi^{-h/2}\rho_h .
$$
For odd $h$ it is closed. In both cases the form is smooth in the
square-root sector charts, including their corners. It is independent
of the choice of $B,L$, invariant under positive scaling of $b$ and
horizontal and invariant under common scaling of $t$. A change of
the equation frame applied to both $W,b$ contributes just its
orientation sign.

## Smoothness and signs

The kernel of $L$ is the line through $b$. Changing $B$ by a row
of $L$ has no effect. Changing the basis of $L$ multiplies the wedge
by its determinant, and the delta by the inverse absolute determinant.
These statements hold pointwise for varying bases as well, since
differentiating the change of basis adds only terms proportional to
$LW$. The frame transformation rule follows by composing $B,L$
with the inverse frame change, correcting the orientation if needed.
One can treat the line as a smooth oriented line in a varying frame
by differentiating **the whole** $LW$. Rescaling all lengths gives
the same rule, with the derivative in the scaling direction zero
on $LW=0$.

On the open chart one can differentiate (1) as a distribution in
parameters and Gaussians together. The map $f\mapsto (BW,LW)$
is surjective, so use these as Gaussian coordinates together with
complementary coordinates. On compact parameter patches derivatives
in these coordinates are bounded by polynomials times a fixed
integrable Gaussian. The terms differentiating the delta vanish
against the repeated differential. At even $h$ the derivative of
the sign supplies $2\delta(BW)d(BW)$, with this differential first.
This gives $2^h\mathbb E\delta(W)dW^h$, equal to the formula above
by the [conditional covariance](../../logarithmic/count.md#a-signed-determinant-as-a-zero-count).
At odd $h$ the sign power is one almost everywhere in the sense
that its value is the constant $1$.

For a sector ordered by increasing lengths, use the greedy basis
of $h$ columns selected from largest to smallest, and write $Q$ for
the corresponding constant matrix in increasing order. Apply the
frame change
$$
 W\longmapsto \mathrm{diag}(1/\sqrt{t_P})Q^{-1}W ,
$$
where $P$ is the selected list. Each entry in the resulting Gaussian
coefficient matrix is smooth in the successive square-root ratios.
Indeed a nonzero entry of an unselected column can replace the
corresponding selected one, so that selected length is at least
as large. The selected submatrix is the identity. For the line,
take the first nonzero entry of $Q^{-1}b$, say at selected index
$j$. After multiplying the transformed column by $\sqrt{t_{P_j}}$,
every nonzero component is likewise a smooth monomial and component
$j$ is a nonzero constant. Choose $B,L$ smoothly there. The same
Gaussian coordinate argument proves smoothness through all faces,
without assuming that the smallest-scale block always sees $b$.

## One shrinking block

For a shrinking edge set start the cycle basis with its inner
cycles. Multiply these rows by the inverse square root of the
shrinking scale. At the face the two equation blocks use independent
Gaussians and the limiting column lies in the first block if the
inner component of $b$ is nonzero. Otherwise it lies in the second.
These assertions also hold tangentially since the scale factor has
been removed. In a plane disk the new inner rows are sums over the
bounded faces enclosed by them, by cancellation of common sides.
Thus for the unit column at a marked bounded face the first case
is precisely that the mark lies inside one of the inner faces.

If the limiting column lies in the first block of size $r$, the
restriction factors in block order as
$$
 \alpha^*_{r,b_{\rm in}}\wedge
 2^{h-r}\mathbb E\delta(W_{\rm out})dW_{\rm out}^{h-r}.
$$
In fact use $B,L_{\rm in}$ there and all equations on the second
block. If the column lies in the second block the restriction is
$$
 (-1)^r\,
 2^r\mathbb E\delta(W_{\rm in})dW_{\rm in}^r
 \wedge\alpha^*_{h-r,b_{\rm out}}.
$$
The sign moves $B$ past the inner rows. A full Gaussian wedge of
odd rank vanishes. A rank-zero full factor is one. Consequently
for even $h$ and a single marked face, all surviving factors in
these formulas have even rank. The same argument for disjoint
components gives exactly one primitive when the line is supported
in one block. Ratios of their separate scales are then unused.

## Fixed-position estimate

Let $b$ be a unit column, $h$ even. For any measurable weight $V$
depending on the interior positions at the fixed unit triangle,
$$
 \int |V\,\alpha^*_{h,b}\wedge\Theta_h|
 \ \le\ \int_{\text{positive straight-line embeddings}} |V(Y)|\,d^{2h}Y .
                                                               \tag{2}
$$
It suffices to impose positive oriented areas for every triangle
on the right. The [angle argument](envelope.md#the-moving-position-integral)
applies with the fixed triangle. The estimate is also valid for
odd $h$ with (1).

Here are the multiplicities. At prescribed positions use square
roots of all $3h$ lengths with the last one fixed to one.
There are $h-1$ linear equations $LW=0$ and $2h$ quadrics from
the two mean equations. Use the absolute Jacobian argument of the
[Gaussian zero count](../../logarithmic/count.md#a-signed-determinant-as-a-zero-count)
on this square system. In particular $LC$ has full row rank, so
one can eliminate fixed Gaussian coordinates on every positive
chart. The derivative of the mean equations multiplies each
position block by an invertible matrix. After the linear equations
are eliminated there are at most $2^{2h}$ regular real roots, by
the [quadratic deformation argument](../../logarithmic/count.md#counting-positive-roots).
Averaging over signs of the $3h-1$ free Gaussian coordinates divides
this number by $2^{3h-1}$ since the corresponding positive roots
lie in disjoint orthants. The remaining $2^{1-h}$ cancels (1).
The discarded sign in (1) has absolute value one.

## Exact support through six interiors

With $b$ the unit vector at $l$, a necessary condition for a
nonzero density is that **every separating triangle encloses $l$
strictly**. Take the [compensated scale](support.md#an-internal-scale-direction)
of any separating triangle. It fixes all positions. In the metric
coordinates subtracting inner interpolation, $M$ splits into
the inner and outer blocks. On tangents fixing all positions the
change of these coordinates has zero derivative, since the three
separator corners are fixed and generically noncollinear. If $l$
is outside the strict interior, the first component of the transformed
$b$ vanishes. The covariance blocks therefore split on these tangents
as in the second factorization above. To justify this also away
from a scale boundary, the conditional Gaussian wedge depends only
on $M,dM$. Indeed $\mathbb E[dW\, W^{\mathsf T}]=dM/2$, and the
unconditional covariance of two derivative rows as a wedge is zero,
by the diagonal edge covariance. Gaussian regression thus gives
exactly the split formula when both $M,dM$ are block diagonal.
The full inner Euler form kills its own scaling tangent. This proves
vanishing on the kernel of all position differentials, which suffices
after wedging with $\Theta_h$. If the position rows are dependent
there is already a zero. Regularity extends the conclusion through
the exceptional positions.

The [replay](static.py) proves sufficiency through six interiors.
For each disk satisfying the condition, fix the positive times of
the [support test](support.py) with seed 23. Evaluate on a basis of
the kernel of $dY$ in the last-edge section. Conditional on $W=zb$
the derivative rows have mean $z\,dM M^{-1}b/2$ and their pair
covariance in the wedge is $-dM M^{-1}\wedge dM/4$. Use the row
order excluding $l$ and the orientation sign for moving $l$ to
the front. Expand by partial pairings of those rows, antisymmetrizing
the tangent indices. Each factor two cancels against (1).
Writing $s=(b^{\mathsf T}M^{-1}b)^{-1}$, at even $h$ the remaining
integral of $z^{2k+1}\operatorname{sign}(z)$ with weight
$e^{-z^2/(2s)}dz$ is $2^{k+1}k!s^{k+1}$. At odd $h$ the normalized
moment of $z^{2k}$ is $(2k)!s^k/(2^k k!)$. Overall positive Gaussian
normalizations are omitted in this nonvanishing test. Every tested
residue modulo $1\,000\,003$ is nonzero with unit denominators,
proving nonvanishing over the rationals of the reduced expressions.

| Interior count | Disks admitting a mark | Marked disks |
|---:|---:|---:|
| 2 | 3 | 3 |
| 3 | 10 | 12 |
| 4 | 40 | 55 |
| 5 | 180 | 273 |
| 6 | 875 | 1,428 |

The [receipt](static.json) also groups the marked disks by their
successive sizes from the innermost region outwards.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B static.py | cmp - static.json
~~~
