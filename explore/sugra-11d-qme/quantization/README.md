# Perturbative quantization of the minimal twist of M-theory

**Subscore at registration, 0/100.** The reference point is [6419584](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/64195845b6df2e817e4d97aa4b041cc1b717d9f1) on 22 December 2026. This is a separate question from the [earlier problem list](../../../subject/PHYSICS_PROBLEMS.md#9-quantum-consistency-of-the-minimal-eleven-dimensional-twist).

Use the [minimal eleven-dimensional theory](https://arxiv.org/abs/2111.03049) on $\mathbb R\times\mathbb C^5$. Work near the flat vacuum, preserving holomorphic translations, the volume and the vacuum. Require finite-order local differential polynomials at each perturbative order and field arity, including zero field strength. Allow the physical curvature correction. The [linear density tadpole](../curvature-coupling/even-weights/physical.md) changes the vacuum. The [enlarged formal theory](../curvature-coupling/even-weights/tadpole/) with that tadpole, the [further twist on the puncture](../further-twist/coherence/), the [planar response](../curvature-coupling/fourth-order/planar-bracket/all-orders.md) and [four-plane solution](../curvature-coupling/fourth-order/rank-four/hodge/) are included in the baseline. No credit is assigned for repeating them.

## Scoring rules fixed before the new calculation

| Required result | Credit |
|---|---:|
| Fourth order, successively solve the unrestricted one-, three-, five- and seven-form equations in the [polynomial criterion](../curvature-coupling/fourth-order/affine/), with common choices for lower coefficients | 5 each |
| Recover a simultaneous fourth-order Ward primitive, including the ten constant-form conditions, positive derivatives and regular dependence on the cubic coupling | 5 |
| Lift the fourth-order solution to the full fields including density and potential gauge transformations | 5 |
| Fifth order on all fields with the same branch and the fourth correction inserted | 5 |
| Sixth order on all fields, including the genuine four-loop contact and lower insertions | 10 |
| Uniform control of the full obstruction at every higher order, including the origin and any necessary choices at lower orders | 20 |
| Construct the resulting formal local interaction and prove its quantum master equation coefficientwise on the full fields | 10 |
| Obtain compatible effective interactions at every positive scale, with the renormalized master equation on arbitrary compactly supported fields | 10 |
| Prove the renormalization group composition and gauge-fixing comparison for this solution | 5 |
| Construct and verify the action of the [residual symmetries](https://arxiv.org/pdf/2506.02246v3#page=25) and their quantum Ward identities up to coherent homotopy | 10 |

Equivalent proofs earn the corresponding points. A general theorem may subsume successive equations. A rank bound, a restricted family or a conditional comparison does not by itself earn the corresponding points. Require exact evidence for finite claims. A genuine uncancellable anomaly would settle a negative existence question, and will be recorded separately. **100 requires the construction.** No uniqueness claim or removal of the twist is required.

## First missing coefficient

Write $g$ for the cubic coupling, $\hbar$ for the loop parameter, $u=\hbar^2$ and $\lambda$ for the coefficient of the five-field curvature interaction $J$. Use the branch with zero one-loop correction. The [class comparison](../curvature-coupling/third-order/comparison.md) requires
$$
\lambda^3=\frac{gu}{14\,155\,776\pi^{10}} .
$$
The action is a series in this calibrated ring. At fixed nonzero $g$ the curvature term has fractional order in $\hbar$. Ordinary integral powers of $\hbar$ with the original classical action have a [separate two-loop obstruction](../curvature-coupling/even-weights/).

With $I$ the tree action, $Q_g=\{I,-\}$ its Batalin–Vilkovisky differential and $\mathcal O_2$ the unrooted two-loop contact, the previous corrections $K,B$ obey
$$
Q_gJ=0,\qquad Q_gK=-\tfrac12\{J,J\},\qquad
Q_gB=\mathcal O_2(I)+\frac{g}{14\,155\,776\pi^{10}}\{J,K\}.
$$

Assign orders one and three to $\lambda$ and $u$. For $I+\lambda J+\lambda^2K-uB-\lambda u C$ the order-four condition is
$$
Q_gC=R_4,\qquad
R_4=\mathcal O'_2(I)J-\{J,B\}
       +\frac{g}{28\,311\,552\pi^{10}}\{K,K\}.
$$
Here the prime inserts $J$ once. The [closed residual](../curvature-coupling/fourth-order/) has twelve inputs. Its potential obstruction is a degree-seventeen continuous cohomology class of the exceptional Lie superalgebra $E(5|10)$ at principal weight 25. A nonzero value on a wave configuration alone cannot show that this class survives.

## Results after registration

**Current subscore 15/100.** The [one-wall construction](wall/) gives simultaneous polynomial solutions of the first three fourth-order equations on unrestricted momenta. Each earns five points. The calibrated interaction through third order has a positive-scale construction and an explicit residual symmetry action. Full-series credit remains contingent on the local equation.

| Fourth-order form count | Inverse determinant exponent | Status | Points |
|---:|---:|---|---:|
| 1 | 4 | [Solved on all jets](wall/branch.md#eighth-power) | 5 |
| 3 | 5 | [Solved with the same one-form choice](wall/branch.md#eighth-power) | 5 |
| 5 | 6 | [Solved by lifting the wall consistency equation](wall/projection.md) | 5 |
| 7 | 7 | Open | 0 |

The [wall consistency identity](wall/heat.md#the-two-identities) combines the bulk and wall defects. The [lower-order comparison](wall/branch.md#the-first-six-powers) removes auxiliary terms before reading off the bulk equations. The [extension argument](wall/extension.md) controls the low-vector-degree tail using a single resonance. The [sixth determinant equation](wall/projection.md) uses an exact projection of the consistency equation. The [seven-pair determinant](wall/radial.md) removes the first possible orthogonal trace relation. At the next order one must control the discarded part of the wall defect or solve the seven-form equation independently.

* The [residual action](residual.md) is obtained by eliminating 22 pairs from the twisted super-Poincaré algebra. The ternary bracket on one residual supercharge and two rotations is required by a [four-input identity](residual.md#a-test-on-four-inputs). The membrane four-cocycle induces the central three-bracket with no further central terms. The coherent identities preserve any obstruction class at the origin by a split injection.
* The [heat calculation](scales.md) treats arbitrary smooth compactly supported external fields, the full linear differential, changes of scale and continuous families of flat heat metrics. The calculation is coefficientwise and keeps the physical vacuum fixed.
* For the [one-form current](triangular/) the fourth residual has a field-strength primitive on arbitrary separated two- and three-dimensional fields through two independent triangular perturbations. The [symmetric function pair](triangular/pair/) gives $2670-1578-1092=0$. For the [alternating pair](triangular/both/) the transverse divergence has an injective degree-five map on cohomology by the joint rank $2317$.
* The [first transverse derivative](transverse/normal.md) of the full Ward equation is detected by seven tangent vectors and five ordinary potentials. The marked two-loop part makes no contribution to that derivative. The [polynomial bounds](transverse/characters.md) leave at most $72\,090$ source and $715\,667$ target coefficients before the remaining Ward identities.
* With [eight planar momenta](transverse/low.md), the eleven known corrections give the required first derivative with at least three low Hamiltonians and arbitrary remaining tangent polarizations. [Two tests](transverse/last.md) suffice for the other tangent choices.
* On the [nondegenerate Hessian orbit](hessian.md) the ordinary formal completion has vanishing obstruction in every order. With support on zero constant field strength the first possible class on that open stratum occurs at order nine. Neither result controls the excluded strata.

Run `bash replay.sh` here with Python 3.11 or later, NumPy, SymPy and Clang C++17. The residual transfer and heat comparison were computed by the independent reviewer `mt_scale_review`, the split currents by `mt_orbit_review`, and the transverse and orbit calculations by `mt_five_review`.
