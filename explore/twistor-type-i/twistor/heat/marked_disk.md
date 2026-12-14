# Heat marks with one disk

Use the open trace and all endpoint conventions of
[the marked gauge calculation](marked_uv.md). Keep the scalar
power series formal and work coefficientwise. A disk on the
cycle, after stripping its overall coupling and sign, acts on
regular open fields by
$$
      j_U=U^a\partial_a+\tfrac12\partial_a U^a,\qquad
                 U=G V,\quad \iota_V\Omega=\eta ,
$$
in a holomorphic affine frame of the square root of the canonical
bundle. This follows by integrating the alternating pair of
the [leading disk](../auxiliary/generating.md#inventory-and-intrinsic-leading-vertices)
by parts. Equivalently on physical open fields the divergence
uses $\Omega$. Conjugating by multiplication by $F$ removes the
logarithmic derivative of $F$ in this expression. The other
vertices are multipliers $A$ with adjoint colour action, with
all the scalar weights of the [gauge sector](gauge_ward.md).
Take all inputs total odd with auxiliary coefficients as in
the marked calculation. Write $d\mu=\omega^3/6$ for real metric
volume.

**Result.** In the unshifted ordered supertrace
$\operatorname{Str}(A_1 P A_2 P\cdots P A_m H_L)$ replace
one insert by **positive** $j_U$ and sum its $m$ placements.
Before the coupling, shift and graph symmetry factors the only
nonzero possible limit on the total field as $L\downarrow0$
has $m=3$. The summed value at that size is
$$
 \boxed{\displaystyle
  \frac1{24\pi^3}\int d\mu\sum_{i<j}
   \left[\operatorname{Tr}_{\rm ad}\left(
    (\nabla\cdot U)(\partial_i A\,\partial_j A-
                      \partial_j A\,\partial_i A)\right)\right]_{ij}
  =-\frac1{96\pi^3}\int
    (\nabla\cdot U)\,\omega\wedge
         \operatorname{Tr}_{\rm ad}(\partial A\wedge\partial A).}         \tag{1}
$$
In the first expression use centred unitary frames. The derivatives
$\partial_i$ there act on coefficients and $[\,]_{ij}$ extracts
the coefficient of $d\bar z_i d\bar z_j$, with auxiliary
coefficients to the left. The metric divergence on the vector
index is $\nabla\cdot U=\partial_a U^a+U^a\partial_a\log\det g$.
It equals the ordinary divergence at the centre. The second
expression uses the ordinary exterior convention of
[the Ward calculation](ward_pair.md). Indeed moving $dz_j$ past
the first differentiated odd $A$ gives a minus, and
$\omega\wedge dz_i\wedge dz_j\wedge d\bar z_i\wedge d\bar z_j
=4\,d\mu$ in the real integral convention for $i<j$.

All the marked limits are bounded uniformly on bounded smooth
input sets and converge for smoothly converging inputs. Every
nontrivial attached tree evaluated on a shrinking interval
contributes zero in the limit. If the unique disk occurs on
such a tree, the resulting smooth insert on the cycle is treated
by the marked gauge bound. For one external two-form the leading
open tree has a single disk and no sphere by the
[component count](gauge_ward.md#the-diagrams-needed).
Thus this exhausts the open mark in that sector. The signs of
the chosen disk vertex and the shifted trace are external to (1).

## Transfer to the heat edge

The one-site disk trace is zero even at fixed positive $L$.
The diagonal supertrace of $H_L$ is constant by transitivity,
and its integral vanishes by the paired open representations.
A holomorphic derivative on $H_L$ in centred coordinates gives
zero there after trace by unitary invariance. At two vertices
the trace of a single adjoint action kills the colour factor.

For $m\ge3$ first integrate the ordinary line times from
$\delta L$ to $L$, $0<\delta<1$. The derivative in $j_U$
acts on the outgoing kernel at its output. Put
$\epsilon=\sqrt L$. In the scaling argument of
[the marked bound](marked_uv.md#scaling-with-smooth-tests)
the holomorphic derivative adds one negative power of
$\epsilon$ and one inverse phase. The simultaneous angular
average of the smooth test must therefore have order $m$
instead of $m-1$. It cancels that negative power, leaving
the same exponent $2m-8$ as for a pure gauge cycle. The
divergence multiplier uses the original order $m-1$.

Here are details making this count uniform in $\delta$.
For an ordinary line the naive differentiated bound has a
nonintegrable singularity. In the path of ordinary lines
transfer this derivative toward the last vertex as in
[the unmarked argument](polygons_uv.md#proper-subclusters-and-the-summable-estimate).
Write an output derivative as the simultaneous derivative
of both ends minus the derivative in the next point. Integrate
the latter by parts and continue until it hits a smooth factor
or the heat mark. The first point is fixed throughout. In the
scaled variables $z_i=\epsilon y_i$, a derivative on the
averaged test costs at most $\epsilon^{-1}$ and a polynomial
in the $y_i$, by its Taylor zero. A simultaneous derivative
on a scaled ordinary line costs at most the same, keeping
$|y_i-y_{i+1}|^{-5}$ times Gaussian decay. Indeed simultaneous
differentiation of $1-x$ preserves the quadratic zero in the
difference, as used in the unmarked proof. In the heat expansion
the resulting factor of squared distance divided by time can
be absorbed into a slightly wider Gaussian. The scaled heat
mark has bounded first derivatives on compact sets with the
same polynomial and Gaussian bounds globally inside the
rescaled chart, plus remainders of arbitrary order, by the
parametrix proof in the marked calculation with an additional
derivative. Outside the small ball one can transfer in the
same direction on short subpaths up to a separated line or the
mark. At least one ordinary edge is separated and its kernel
and first derivatives decay to arbitrary order.

For $m=3$ the first scalar trace still vanishes and one needs
the extra $\epsilon^2$ of the triangle proof there. It is
preserved by the scaled transfer. Indeed expansion of the
ordinary line in its exterior degree uses
$R-1=O(\epsilon^2)$ and $Q_1-Q_0$ of four powers, apart from
the common size and polynomial factors. The simultaneous
derivative in scaled variables satisfies those same bounds.
For the mark, differentiating in scaled variables preserves
the order of its Taylor expansion. This proves the integrable
domination in the previous calculation at every step.
Thus the limits may be calculated by first fixing $\delta$,
taking the scaled Gaussian limits, and then decreasing $\delta$
to zero. More explicitly after transfer the integrands along
any simultaneous $\delta\to0$, $L\to0$ have the same pointwise
scaled limits off partial coincidences, by the line expansions
and convergence of their scaled time integrals. Dominated
convergence then identifies all these limits. At fixed $L>0$
the transfer also gives the actual limit at $\delta=0$.
Equivalently this last limit is a rooted tree paired with the
smooth heat mark. This proves the claimed uniform control
and vanishing for $m\ge5$.

## The transverse factor of the triangle

Use the scaled displacements $y_1=0,y_2,y_3$, put
$\delta_i=y_{i+1}-y_i$ cyclically, and take scaled times
$t_1,t_2,t_3$ with $t_3=1$ the mark. The subscripted
differences are independent of the scalar lower cutoff
$\delta$. For the two ordinary lines remove the common
Gaussian and the factors $-1/t_i$ of the difference contractions.
The order-two relative gain in this trace is exactly
$$
 \epsilon^2\Phi,\qquad
 \Phi=\tfrac12(\bar\delta_1\cdot\delta_2-\bar\delta_2\cdot\delta_1).
                                                                        \tag{2}
$$
It multiplies the ordered exterior product of the three inserts
evaluated on $\bar\delta_1,\bar\delta_2$ in that order.
For a derivative **on line $i$ only**, the two contributions
are the derivative of its Gaussian and that of its own
transverse factor. After extracting the Taylor powers in the
test, the vector multiplying $U$ in place of $\Phi$ is
$$
             \Phi\,\frac{\bar\delta_i}{2t_i}
                         -\frac{\bar\delta_i}{2}.                       \tag{3}
$$
The divergence term still uses (2).

To see this, assume the differences span a complex two-plane,
excluding a null set. Take the one-dimensional subspace of
antiholomorphic covectors annihilating all three conjugate
differences. Its exterior ideal is preserved by the inserts and
the two contractions. For each ordinary line from $w$ to $z$,
modulo a relative four-power error the affine kernel has scalar
factor $R^{1-q}$ in output degree $q$ by the
[edge formula](edges_uv.md). Thus on the ideal, compared with
the quotient, the additional factor is $R^{-1}$ if the extra
covector is put at the far right. For the heat mark the same
factor comes from the leading parallel transport. In fact the
common transverse covector comes from a constant ambient
direction orthogonal to all the participating unit columns in
the plane of the three lines with the origin. Along a geodesic
the rotating frame of the radial formula is parallel. Comparison
in affine coordinates as in (1) of the edge calculation gives
$\bar\alpha/\bar\beta=R^{-1}$ on this covector. Equivalently
it vanishes on the radial direction and evaluates by this ratio
on every transverse column. The order-$L$ heat coefficient
at the centre is scalar, hence cannot affect the first surviving
term. The ideal argument for parallel transport remains valid
for a holomorphic derivative at either end. The subspace is
defined by the conjugate affine differences and is unchanged
under holomorphic differentiation. One can take its generator
as the alternating minors of the two rows of conjugate differences
before differentiating.

The extra exterior degree reverses trace parity. Consequently
the full trace at first surviving order is the quotient trace
times
$$
             1-\prod_i R_i^{-1}
          =\epsilon^2\Phi+O(\epsilon^4)
$$
at fixed scaled points, since
$R_i=(1+\bar z_i z_{i+1})/(N_{z_{i+1}}\sqrt{x_i})$.
The leading quotient is the exterior trace on two directions.
Moving the two contractions to the right costs $(-1)^3$,
their order on the top form gives a second minus, and the
top degree has even parity. This proves the sign in (2).
At slot $i$,
$\partial_{z_i}\log R_i=-\epsilon\bar\delta_i/2+O(\epsilon^3)$.
The derivative of the line Gaussian gives
$\epsilon^{-1}\bar\delta_i/(2t_i)$. This proves (3) also
for a derivative on the heat mark. All expansions here are
at fixed positive scaled times. The preceding uniform estimates
justify passage to the complete intervals.

## The Gaussian moments

Encode pure holomorphic Taylor coefficients of the three inserts
by covectors $k_i$, using exponentials with exponent
$\sum k_i\cdot y_i$. At first only $k_2,k_3$ occur. In the
integrated answer impose $k_1+k_2+k_3=0$ by parts.
Indeed the tensors after Gaussian integration are unitary
invariants, hence parallel in the metric connection. The
centred holomorphic jets equal the pure covariant jets
because the connection matrices and their pure holomorphic
derivatives vanish at the centre in these frames, directly
from the Fubini–Study metric. Pure holomorphic covariant
derivatives commute. This explains both the integrated momentum
rule and the use of the metric divergence in (1), including
for inputs with exterior indices.

Put $S=\sum_i t_i$ and
$D_{ij}=2(t_i\mathbf1_{i=j}-t_i t_j/S)$.
For the first two differences the covariance is this
two-by-two submatrix. As in the [box calculation](marked_uv.md#box-normalization)
the mass before normalization is $(2\pi S)^{-3}$. Against the
holomorphic exponent the mean conjugate differences are
$$
 p_i=D_{i1}(-k_1)+D_{i2}k_3
     =\frac{2t_i}{S}(t_{i+1}k_{i+1}-t_{i-1}k_i)
$$
with cyclic subscripts. For a polynomial of the conjugate
differences the Gaussian rule simply substitutes these $p_i$.
Multiplication by $\Phi$ before integration acts on this
polynomial by
$$
       \tfrac12\sum_j(p_1 D_{2j}-p_2 D_{1j})\cdot\partial_{p_j}.
$$
Indeed each ordinary difference pairs with one conjugate factor
and the internal pairing of $\Phi$ cancels by symmetry. Apply
this to $p_1\wedge p_2$. It gives zero, since on the first
two factors the induced two-by-two matrix has trace zero.
In particular the pure multiplier triangle vanishes already
in the ordered integrated limit, and the divergence multiplier
in $j_U$ contributes nothing.

With (3) one gets $p_1\wedge p_2$ times
$$
 \frac{p_1D_{2i}-p_2D_{1i}}{4t_i}-\frac{p_i}{2}
 =\frac{t_it_{i-1}k_i-t_it_{i+1}k_{i+1}
                        -t_{i-1}t_{i+1}k_{i-1}}{S}.                    \tag{4}
$$
The wedge itself is $(4t_1t_2t_3/S)k_2\wedge k_3$.
Cyclically rotate the three inserts to put the disk first
while preserving the gauge order. The total odd rotation
uses two exchanges, and the momentum wedge is cyclic by the
zero sum. For the three placements the vector (4) sums to
$2(t_1t_2+t_2t_3+t_3t_1) k_U/S$ where $k_U$ is the
disk momentum. Including the two line denominators $1/(t_1t_2)$,
the mass above and $t_3=1$, the remaining factor is
$$
 \frac1{\pi^3}\int_0^1\int_0^1
          \frac{x+y+xy}{(1+x+y)^5}\,dx\,dy
   =\frac1{24\pi^3}.
$$
For instance the integrand is $(1+x+y)^{-4}-(1-xy)(1+x+y)^{-5}$,
integrable by two elementary substitutions. This proves (1).

## The four-site derivative

Only the flat leading term of the box is needed. Use the same
Gaussian rule for four increments with the fourth time one.
A derivative of the Gaussian inserts the mean conjugate increment
divided by $2t_i$, a linear combination of all four momentum
covectors by the covariance formula above. The divergence
multiplier adds $k_i/2$. The determinant from the three line
contractions already gives a wedge of the three gauge momenta
by the [box calculation](marked_uv.md#box-normalization) and
integration by parts. The extra linear combination can be
written using those same three momenta. In each resulting term
at least two gauge inputs therefore occur with exactly one
derivative apiece. Exchanging them changes the sign of the
momentum determinant and the sign of the exterior product of
total odd inputs. The colour factor is the antisymmetric
adjoint trace of three matrices and supplies another minus.
Thus the result vanishes on the total gauge field, and hence
in the sum over polarized assignments. This argument holds
at each positive set of scaled line times and survives the
uniform lower-cutoff limit.

## Checks by the connection matrix

The [matrix test](marked_disk.py) obtains the first transverse
correction independently in the coordinate basis. The
Fubini–Study Christoffel symbol is
$\Gamma^k_{ij}=-(\delta_i^k\bar z_j+\delta_j^k\bar z_i)/N_z$.
Integrating its conjugate in the covector equation from $w$ to
$z$ gives, to second order, the correction
$$
 \frac12(z+w)(\bar w-\bar z)^t+
 \frac12\big((z+w)\cdot(\bar w-\bar z)\big)I .
$$
At this order one may use the straight segment since the
connection vanishes at zero. The script inserts its exterior
action and three output derivatives in eight-dimensional
matrices. It also inserts the line corrections and derivatives
from the powers of $R$. Two polynomial tests with independent
holomorphic and antiholomorphic values check the trace, the
area term and all nine slot derivatives for all six allocations
of two exterior covectors, including repetitions. The final
[record](marked_disk.json) checks the covariance identity (4),
the cyclic sum, and the time integral with exact partial
fractions. Its last coefficient includes the vertex factor
$-\lambda$ and the odd marked divisor $-1/2$, with
$\lambda/\pi^3$ removed.

~~~sh
python3 -B marked_disk.py | cmp - marked_disk.json
~~~
