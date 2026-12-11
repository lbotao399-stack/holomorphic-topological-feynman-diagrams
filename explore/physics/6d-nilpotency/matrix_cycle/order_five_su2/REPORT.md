# Complete fifth-order physical-color functional

The two original fifth-order path integrals are now evaluated exactly.
For the fully specified observable and eight ghost waves below,

$$
Q_0Q_5=\frac{5354719408911241855561}{10452908777472000000000},
\qquad
Q_5Q_0=-\frac{5354719408911241855561}{10452908777472000000000}.
$$

Every one of the 148 ordered compositions is recorded in
[order5_w_integrated.json](order5_w_integrated.json). The other 146
compositions vanish by the previously established original-source and
physical-color identities. The complete sum is zero.

The earlier [order5_support.json](order5_support.json) remains an unchanged
pre-integration support certificate: its two null numerical entries are
superseded by the full numerical archive above. Its four bounded checks
were independently replayed on 2026-12-08. The present calculation retains
that observable, every original source, every original current and all
720 source permutations and 120 input-jet permutations per placement.

This is the specified physical-color functional. It does not determine
the 49 relative graph weights, prove unrestricted fifth-order physical
nilpotency, or resolve the ten-dimensional anomaly-class gate. No score
change is assigned in this calculation directory.

## The fully specified matrix element

Use the original real $\mathfrak{su}(2)$ basis

$$
[T_1,T_2]=T_3,\qquad [T_2,T_3]=T_1,\qquad [T_3,T_1]=T_2,
\qquad \langle T_i,T_j\rangle=\delta_{ij}.
$$

The observable, with ordinary unnormalized holomorphic derivatives, is

$$
b(T_1)\,b(T_3)\,
\partial_1b(T_3)\,
\partial_2b(T_3)\,
\partial_3b(T_3)\,
\partial_1^2c(T_3).
$$

Pair with eight ghost test functions. The first has color $T_3$ and zero
momentum. The remaining seven have colors $T_1,T_3,T_3,T_3,T_3,T_3,T_3$
and the following momenta, in this order:

$$
(-1,-1,-4),\quad
(0,2,-3),\quad
(1,-2,0),\quad
(-1,1,5),\quad
(0,-3,1),\quad
(1,0,-1),\quad
(-1,3,-1).
$$

The complete functional includes every source permutation and every
input-jet assignment. The fifth-order computation has $720$ source
permutations and $120$ input permutations per surviving color placement.
It keeps the original currents in the jet insertions.

## Why 146 of the 148 compositions vanish

At a bivalent vertex $v$ with zero source, orient the two incident edges
along $u\to v\to w$. Eliminating the potential at $v$ gives exactly

$$
\varphi_v=
\frac{t_f\varphi_u+t_e\varphi_w}{t_e+t_f},
\qquad
y_{u\to v}^{a}=y_{v\to w}^{a}
=\frac{\varphi_u^{a}-\varphi_w^{a}}{t_e+t_f}.
$$

The entire original circuit is therefore independent of the splitting of
$t_e+t_f$:

$$
(\partial_{t_e}-\partial_{t_f})y_g^{a}=0
\quad\hbox{for every original edge }g.
$$

This null direction is independent of the radial scaling direction.
Consequently the original top current form vanishes. Multiplication by
any finite word of original currents leaves it zero. This is an exact
source identity, before integration.

The constant ghost in the chosen functional must therefore come from
$Q_0$. If it came from a positive-loop output, that output would have zero
source and the full inserted kernel would vanish. If it were the original
ghost spectator, its second derivative would annihilate the constant.
This covers every field-type and contraction pattern in the 50
positive-loop pairs.

For the 98 pairs containing $Q_0$, its constant-ghost contraction is the
ordinary adjoint action of $T_3$. The only possible nonzero color has one
non-Cartan input and one non-Cartan output. Any side branch containing
only $T_3$ leaves vanishes by $[T_3,T_3]=0$. Thus all interaction vertices
must lie on the path between the two exceptional leaves.

All 49 fifth-order rooted graphs and all input/output placements are
checked explicitly. Only the path **G5.28** survives, with the two
placements below. The graph's original ordered edges are included in the
zero-source certificate; its rooted weight is $1/2$.

| Original input-spoke slot | Original output vertex | Outer classical color | Inner classical color | Component sign |
|---:|---:|---:|---:|---:|
| 1 | 10 | $-1$ | $+1$ | $+1$ |
| 5 | 2 | $+1$ | $-1$ | $-1$ |

Therefore 96 classical/nonpath pairs and all 50 positive-loop pairs
vanish. The remaining two ordered compositions are
$Q_0Q_{\mathrm{G5.28}}$ and $Q_{\mathrm{G5.28}}Q_0$.
Their scalar integrations are given completely below.

The original-circuit check uses no path chart.
[zero_source.json](zero_source.json) records 72 rooted graphs through
order five, 938 exact original-form rank checks, **131,976** vanishing
source-response derivative coefficients and 938 nonzero-source controls.
The symbolic Schur-complement argument above supplies the arbitrary-time
identity.

## Exact colors and signs

[order5_support.json](order5_support.json) records all **4,116** real
$\mathfrak{su}(2)$ color comparisons and all **240** component signs.
The latter reproduce the entire alternating determinant of the five jet
monomials $1,\partial_1,\partial_2,\partial_3,\partial_1^2$.

[lie_colors.json](lie_colors.json) separately verifies all color entries
using the defining $3\times3$ matrices of $\mathfrak{su}(3)$ and the
defining $5\times5$ matrices of $\mathfrak{so}(5)$: **8,232** exact matrix
comparisons. The invariant metrics are respectively $-2\operatorname{tr}_3$
and $-\tfrac12\operatorname{tr}_5$. The external generators lie in the
explicitly archived $\mathfrak{su}(2)$ subalgebra. This is a check of that
specified physical color sector, not of unrestricted colors.

## Local scalar integration and completed calibration

The local path move retains the transferred source, the next original
source and the incoming original current. On
$0<u<v<1$ and $0<w<1$, it uses the exact local density

$$
-(1-w)^2
\det\!\left[\lambda^{\rm red},\lambda_v,y^{\rm red}\right].
$$

The transferred source is

$$
\lambda^{{\rm red,new},a}=u\lambda^{{\rm red},a}+v\lambda_v^a.
$$

The two original boundary currents follow directly from

$$
-w y^{{\rm red},a}
-\lambda^{{\rm red,new},a}
+\lambda^{{\rm red},a}+\lambda_v^a,
\qquad -(1-w)y^{{\rm red},a},
$$

with the original spoke orientations. [local_check.py](local_check.py)
verifies these current identities and the original four-edge cofactor
symbolically in all three source vectors. It also checks the five
discrete path-orientation signs through order five. The integration uses

$$
\int_0^1dw\int_0^1dv\int_0^vdu\;w^i u^j v^k
=\frac1{(i+1)(j+1)(j+k+2)}.
$$

All 8,000 moment identities with $0\le i,j,k\le19$ are checked exactly.
Source antisymmetrization is performed by choosing each remaining source
with its permutation sign; input antisymmetrization chooses each
remaining jet column with its determinant sign. Caching conditional
moments changes neither finite sum. No individual assignment is omitted.

Before starting order five, the same implementation reproduced the full
existing fourth-order physical control:

$$
Q_0Q_4=\frac{275302052713}{156764160000},
\qquad
Q_4Q_0=-\frac{275302052713}{156764160000}.
$$

Both color placements, all 120 output permutations and all 24 input
permutations are included. [order4.json](order4.json) agrees exactly with
the earlier independent permutation-by-permutation integration. The
new run took 66.3 seconds.

## The two complete fifth-order scalar integrals

The complete scalar at both original placements is retained:

| Original input-spoke slot | Original output vertex | Complete antisymmetrized scalar |
|---:|---:|---:|
| 1 | 10 | $-5354719408911241855561/10452908777472000000000$ |
| 5 | 2 | $-5354719408911241855561/10452908777472000000000$ |

In the following display, the subscripts list the original input-spoke
slot and output vertex. Combining the rooted factor, the component sign
and the physical color gives, separately at each placement,

$$
(Q_0Q_5)_{(1,10)}=(Q_0Q_5)_{(5,2)}
=\frac{5354719408911241855561}{20905817554944000000000},
$$

$$
(Q_5Q_0)_{(1,10)}=(Q_5Q_0)_{(5,2)}
=-\frac{5354719408911241855561}{20905817554944000000000}.
$$

The two calculations use respectively 16,284 and 16,387 distinct complete
conditional moments, and 64,560 and 48,012 distinct current transfers.
Both sums include all 720 source permutations and all 120 jet permutations.
All 4,116 physical color comparisons and all 240 input-component signs are
checked during the complete calculation. Its archive SHA-256 is
`7b858bc2a8005abd277ab6a3d7026ee71193c142de1f15d039b44d0a20c3333f`.

The new [suffix_w_integrated.py](suffix_w_integrated.py) changes only the
order of exact polynomial integration. The conditional suffix does not
depend on the local variable $w$, so its local coefficient is integrated
over $0<w<1$ before multiplying that suffix. Every term of the original
finite recurrence remains present. The unchanged `calculate.py` performs
the original physical assembly and all 148 composition entries.

The second implementation
[suffix_triangle_integrated.py](suffix_triangle_integrated.py) also
performs the local triangular integral before multiplication by its
remaining source coefficient. For each homogeneous degree of the full
suffix, it translates by the next source and retains every resulting
degree. The denominators are exactly those obtained by the elementary
monomial moments above. Its transfer formula passes 4,032 exact polynomial
equalities against direct integration, recorded in
[triangle_transfer_checks.json](triangle_transfer_checks.json).

Both implementations reproduce the entire fourth-order archive, including
both scalar placements, all 44 compositions and the counts of conditional
moments and current transfers. The complete fifth-order triangle replay
also finishes both placements. Its independent local integrations use
3,498 and 3,216 exact triangle matrices, respectively. The entire
[order5_triangle_integrated.json](order5_triangle_integrated.json) archive
is byte-for-byte identical to the full $w$-first archive: both nonzero
scalars, all 148 ordered compositions, every color and component check,
and every moment and current-transfer count agree. Both archive hashes
are `7b858bc2a8005abd277ab6a3d7026ee71193c142de1f15d039b44d0a20c3333f`.
The source-pinned comparison is recorded in
[integration_order_comparison.json](integration_order_comparison.json).

## Reproduction

The completed, short checks are:

    python explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/support.py
    python explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/zero_source.py
    python explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/local_check.py
    python explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/lie_colors.py

The completed numerical calibration is:

    python explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/calculate.py --order 4

Replay the complete fifth-order result with its exact local $w$ integral:

    PYTHONPATH=code python -u explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/complete_w_integrated.py --order 5

The independent triangle integration uses:

    PYTHONPATH=code python -u explore/physics/6d-nilpotency/matrix_cycle/order_five_su2/complete_triangle_integrated.py --order 5

Each wrapper compares the entire numerical archive by default. The
`--write` option is reserved for generating its own archive. The unchanged
original recurrence is also available in `calculate.py`.
