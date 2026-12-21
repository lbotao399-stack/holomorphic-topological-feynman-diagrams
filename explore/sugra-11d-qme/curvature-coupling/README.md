# The eleven-dimensional curvature coupling on a compact background and on flat jets

The physical coupling $C\wedge X_8$ gives 24 units of membrane charge on the product of two K3 surfaces. Its leading flat curvature vertex admits an explicit five-field completion in the strict divergence-free twist. The completed classical cocycle has a nonzero self-composition on eight inputs. The direct self-bracket has no ten-input term.

In the proposed full bosonic action the [147 eight-flux terms](parallel-flux/README.md) reduce on flat complex self-dual solutions to $9/64$ times the determinant on positive spinors. Its vanishing is equivalent both to a leading constant supersymmetry parameter and to continuation of the flat magnetic solution through the first correction.

## The third-order term on the two-loop cycle

The [bosonic metric calculation](walker/README.md) gives the normalized physical curvature response on finite symmetric metric jets. The [second-order equation](second-order/README.md) then admits a local primitive in the twisted theory. Bracketing that primitive with the original vertex gives the first relevant ten-input term. The [third-order calculation](third-order/README.md) and [dual calculation](../../../notes/reviews/2026-12-13-curvature-cube.md) both give
$$
 3\,483\,648\,\lambda^3 - \frac{63g\hbar^2}{256\pi^{10}}
$$
after including the unrooted graph. This vanishes on the measured line with the [oscillatory calibration](walker/calibration.md). The [independent phase check](../../../notes/reviews/2026-12-13-walker-phase.md) lists the required volume and component normalizations. The two cycles test the same direction. The [bracket ranks](third-order/uniqueness/brackets/) now prove that the cycle detects the full translation-relative group. The [class identity](third-order/comparison.md) holds also after restoring the density.

The [exceptional wall calculation](../walls/) gives the same ratio from one gauge hexagon and half a closed hexagon per wall with the downstairs magnetic flux. The [interval solution](../walls/slab.md) also recovers the signed mixed and gravitational terms of the ten-dimensional quartic.

## The classical twist on all flat jets

The [algebraic differential](linear/zero.md) leaves 768 components.
The [full linear comparison](linear/symbol.md) identifies the free
differential and symplectic pairing by polynomial changes of variables.
The [interaction theorem](linear/trees.md) identifies the physical
two-derivative twist to all orders in the fields. Its two possible
cubic classes are detected by the vector bracket and the
[primitive potential test](walker/cubic.md). The [metric homotopy](walker/gauge.md)
and [local comparison](walker/local.md) now fix the curvature class
of any physical correction satisfying the stated covariance and
cocycle hypotheses. The [first physical correction](superspace/README.md)
supplies these hypotheses by a stationary descent and a local
antifield lift. With mixed three-form conversion one, the
coefficient is the physical expansion parameter divided by 24.
The assertion is first order in this parameter at all field arities.

Independent checks cover the [spinor block](../../../notes/reviews/2026-12-13-spinor-block.md),
[cyclic comparison and orientation](../../../notes/reviews/2026-12-13-cyclic-symbol.md),
[tree induction](../../../notes/reviews/2026-12-13-tree-rigidity.md),
[polarized cubic](../../../notes/reviews/2026-12-13-compact-cubic.md),
[local map](../../../notes/reviews/2026-12-13-local-transfer.md)
and [variation of the map](../../../notes/reviews/2026-12-13-flat-variation.md).

The [absolute weight-ten calculation](weight-ten/README.md) also controls the cohomological ambiguity of the entire degree-seven correction at its specified weight. See the [independent origin ranks](../../../notes/reviews/2026-12-13-weight-ten.md).

## The charge of the surviving three-form

Take an elliptic curve $E$, two K3 surfaces $S_1,S_2$, and spacetime
$\mathbb R\times E\times S_1\times S_2$. A three-form $C$ along
$\mathbb R\times E$ is precisely the surviving component $\gamma^{1;1}$, with one holomorphic, one antiholomorphic and one real leg. Write $p_i$ for real Pontryagin classes and $c_i$ for complex tangent Chern classes. For vanishing $c_1$,

$$
p_1=-2c_2,\qquad p_2=c_2^2+2c_4,\qquad
X_8=\frac{p_1^2-4p_2}{192}=-\frac{c_4}{24}.
$$

On each surface $\int_{S_i}c_2=24$. The Whitney product formula on $S_1\times S_2$ gives

$$
\int p_1^2=2(-48)^2=4608,\qquad
\int p_2=(-48)^2=2304,\qquad
\int C\wedge X_8=-24\int_{\mathbb R\times E}C.
$$

Reduction on either circle of a product flat $E$ gives the same coefficient for the type IIA two-form obtained by integrating $C$ around that circle. [Raghavendran–Saberi–Williams, eq. (23)](https://arxiv.org/html/2111.03049v1#S1) · [Haupt–Lukas–Stelle, eqs. (2.11), (3.3)–(3.6)](https://arxiv.org/pdf/0810.2685#page=11) · [Vafa–Witten](https://arxiv.org/abs/hep-th/9505053)

There are three integral flux checks. Take both surfaces to be Kummer resolutions. Their exceptional curves are disjoint and have self-intersection $-2$. The translations by two-torsion points permute them transitively, so an averaged Kähler class gives them equal area. On $S_1$ take the difference $u$ of two exceptional curves. On $S_2$ take $v$ to be the sum of $r$ such differences on disjoint pairs, for $r=0,1,3$. Here curve classes are identified with their Poincaré duals. These are primitive $(1,1)$ classes in the Kähler sense. The shifted flux quantization condition permits the product class $[T_3G_{\rm flux}/(2\pi)]=u\smile v$, since $c_2/2$ is integral on this product. Here $T_3$ is the membrane tension in the source action.

$$
\int_{S_1}u^2=-4,\qquad \int_{S_2}v^2=-4r,\qquad
\frac12\int_{S_1\times S_2}(u\smile v)^2=8r .
$$

The charge equation in the same tension units gives $24-8r=24,16,0$ membranes wrapping $E$, respectively. This is a cohomological source equation. [Flux and membrane normalization](https://arxiv.org/pdf/0810.2685#page=11) · [Kummer geometry](https://doi.org/10.1070/IM1975v009n02ABEH001477)

## The flat fourth Chern form

Use the strict quotient $\nu=0,\ D_aX^a=0$, with $D_a$ the flat holomorphic derivative and $X^a$ the diffeomorphism ghost. For holomorphic covectors, $\det$ denotes their wedge evaluated against the inverse of the source volume $\Omega$. Label the five conserving input momenta $p_1,\ldots,p_5$. A vector wave has polarization $u_i^a$ with $p_{i a}u_i^a=0$. A potential wave has one-form polarization $c_{i a}$. A constant frame vector under the infinitesimal Beltrami deformation has tangent endomorphism $-D_bX^a$. Applying the holomorphic exterior derivative gives its linear Atiyah curvature. On a vector wave this supplies the rank-one matrix $-u_i^a p_{i b}$ and the exterior factor $p_i$, with the antiholomorphic or real form component carried by the wave.

For four vector waves and one marked potential the polarized fourth Chern polynomial is

$$
\det(c_5,p_1,p_2,p_3,p_4)\,
\det\!\big(p_{i a}u_j^a\big)_{1\le i,j\le4}.
$$

Indeed the coefficient of $t_1t_2t_3t_4$ in the fourth elementary symmetric polynomial of the endomorphism with rank-one summands $t_i u_i^a p_{i b}$ is the displayed $4\times4$ minor by Cauchy–Binet. The four curvature signs multiply to $+1$. For a traceless curvature matrix $R$, the independent trace calculation uses

$$
c_4=\left(\frac{\mathrm i}{2\pi}\right)^4
\frac{(\operatorname{tr}R^2)^2-2\operatorname{tr}R^4}{8}.
$$

The displayed flat symbols give the elementary symmetric polynomial in the curvature entries. Each carries the common characteristic-form factor $-(\mathrm i/(2\pi))^4/24$ for $X_8$. The absolute normalization of any quantum BV insertion would also require the map between the physical and twisted actions.

## Closing the vertex under the cubic differential

On the quotient, the source tree differential on $X,\gamma$ is

$$
QX^a=-X^bD_bX^a+\frac g2
       \big((\partial\gamma)\wedge(\partial\gamma)\big)^{\sharp a},
\qquad Q\gamma=\partial\beta'-\mathcal L_X\gamma .
$$

Here $g$ is the cubic coupling, $\beta'=\beta+X^a\gamma_a$, and
$\iota_{\alpha^\sharp}\Omega=\alpha$ for a four-form $\alpha$.
In the sector with two vectors in slots 1 and 2 and three potentials in slots 3 through 5, add

$$
g\sum_{\substack{k\in\{3,4,5\}\\ \text{marked potential}}}
(p_k\wedge c_k)(u_1,u_2)
\prod_{\substack{i\in\{3,4,5\}\setminus\{k\}\\ \text{other potentials}}}
\det(p_1,p_2,p_3,p_4,c_i).
$$

In the five-potential sector add

$$
\frac{g^2}{5}
\sum_{\substack{\{i,j\}\sqcup\{k,l\}\sqcup\{m\}=\{1,2,3,4,5\}\\
                 \text{ordered blocks of sizes }2,2,1}}
\det(p_1,p_2,p_3,p_4,c_i)\det(p_1,p_2,p_3,p_4,c_j)
\det(p_k,c_k,p_l,c_l,c_m).
$$

The two pairs are unordered internally. There are 30 terms. Any ordered choice of four of the five conserving momenta gives the same product of the first two determinants. All three vertices are local polynomial symbols with the required vector antisymmetry and potential symmetry. [Strict differential](../collaboration/cohomology_11d.md) · [Component formulas](completion.py)

For the master equation, fusing vector waves $i,j$ gives momentum $p_i+p_j$ and polarization $p_j(u_i)u_j-p_i(u_j)u_i$. The Lie derivative of the potential in slot $j$ gives $p_j(u_i)c_j+c_j(u_i)p_i$. Fusing two potential waves gives $g(p_i\wedge c_i\wedge p_j\wedge c_j)^\sharp$. These formulas fix the relative signs and multiplicities with the polarized convention of the source differential.

For example, take the first five momenta to be the ordered coordinate covectors and the sixth to be minus their sum. In that frame the first three vector polarizations have basis labels $2,3,1$; the last three potential polarizations have dual-basis labels $1,4,2$. In units of the common curvature factor and $g$, the three two-form fusions in the first vertex give $0,-1,0$. In the second vertex the Lie derivatives give $+1$ and the vector brackets give zero.

| Vectors among six inputs | Independent components | Components with a nonzero cancellation |
|---:|---:|---:|
| 5 | $4^5\,5=5120$ | 360 |
| 3 | $4^3\,5^3=8000$ | 204 |
| 1 | $4\,5^5=12500$ | 552 |

These are exhaustive identities. On the open set where the first five momenta are independent, a linear change of frame takes them to the five coordinate covectors. The sixth momentum is fixed by conservation. All terms in each row have the same determinant character. The calculation runs over a basis of all transverse vector and unconstrained potential polarizations. Multilinearity proves the result on this open set. Before taking the open set, each vector and its independent momentum satisfy the irreducible equation $p_{i a}u_i^a=0$. The remaining inputs are free, since the dependent last momentum belongs to a potential. This product is irreducible, so the polynomial identities extend to every conserving degenerate frame. The five-input test of the exact shift $c_i=p_i$ uses four independent momenta and gives another $256+400+625=1281$ zero components. Symmetry covers every marked slot. The five-potential term has no vector available for a further two-form fusion. This proves closure at every power of $g$ on the strict quotient. [Exact frame calculation](verify.py) · [Recorded coefficients](checks.json)

The leading vertex already represents a nonzero class among translation-invariant full-wedge holomorphic local cochains. At $g=0$, a primitive for the four-vector, one-potential term would need three vectors and one potential. Setting $\beta'=0$ commutes with the zero-coupling differential. An invariant primitive would need one inverse volume, since there are seven derivatives, one potential covector and three vector polarizations. The four conserving momenta span at most three directions. The marked covector supplies at most one more. Every five-covector determinant therefore vanishes. The invariant tensor theorem reduces the other contractions to evaluations, and averaging over $SU(5)$ supplies an invariant primitive if one exists in this local polynomial space. The leading symbol is nonzero on each of the nine transverse permutation-matrix tests. It follows also that the completed cocycle is non-exact over formal nonnegative powers of $g$.

## The eight-input self-bracket and the two-loop detector

Varying the leading vertex in its potential produces the vector current

$$
(p_1\wedge p_2\wedge p_3\wedge p_4)^{\sharp a}
\det\!\big(p_{i b}u_j^b\big)_{1\le i,j\le4}.
$$

In its self-composition on seven vectors, choose four for the inner current and insert it as the first vector in the outer one, with the sign of that unshuffle. In the ordered frame take the first five vector momenta to be the coordinate covectors, followed by the sums of covectors $1,5$ and $1,2$. The seven vector polarizations have basis labels $2,5,4,1,4,3,5$. The last potential has dual-basis label $4$ and the conserving momentum. Of the 35 unshuffles, only inner slots $\{3,4,6,7\}$ contribute. The self-composition equals $+1$ in units of the square of the common characteristic-form factor. This evaluates the cochain before taking its cohomology class.

Every component of the constructed deformation has five fields. The local BV self-bracket contracts one pair, hence has $5+5-2=8$ inputs. A connected one-loop graph with one such insertion and $v$ ordinary vertices has $v+1$ internal edges. In the source presentation each edge consumes one letter of weight $w=\#\gamma+\#\beta$. Ordinary vertices have weight one, except that a cubic potential vertex has weight three. For $m$ such cubic vertices the surviving weight is

$$
w_{\rm insertion}+v+2m-(v+1)=w_{\rm insertion}+2m-1,
\qquad w_{\rm insertion}\in\{1,3,5\}.
$$

This is even. The measured two-loop defect has ten inputs, nine vectors and one potential, so its weight is one. The direct self-bracket and single-insertion sewing of this strict deformation both have zero projection there.

There is also a character test for lifts away from constant density. Divide each top holomorphic form by the fixed $\Omega$ to read its scalar jet coefficient. In the one-potential sector four vector indices contract against eight derivative covectors and one potential covector. The excess of five covectors gives character $\det^{-1}$ in the current-complex convention. The canonical BV pairings contract a vector against a covector or two scalar slots, so characters multiply in their bracket. Any lift preserving weight parity and the determinant characters displayed above can reach $w=1$ in its self-bracket only by sewing two $w=1$ terms. Their character is $\det^{-2}$. On the measured sector the excess is $23+1-9=15$, giving $\det^{-3}$. This exclusion also covers extra scalar-density insertions in such a homogeneous lift. [Source weights and pairings](../collaboration/current_complex/README.md#finite-one-loop-counterterms-on-the-divergence-free-detector)

The independent five-theta ledger gives $-63g/(256\pi^{10})$ on the same detector. The [density homotopy](density.md) lifts this class to every arity of the full local potential-field complex and proves the same zero projection. The [mass-eight theorem](even-weights/engineering.md) and [component check](../../../notes/reviews/2026-12-13-engineering.md) give a one-dimensional space on all flat components if the two gradings are preserved. A [compact comparison](walker/compact.md) fixes the normalization for transfers satisfying the stated tree and chart conditions. The [three-metric test](walker/boundaries.md) removes the full-wedge hypothesis under those conditions. Construction of a transfer with the required properties remains open. [Detector and theta contributions](../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)

From this directory run

~~~sh
python3 verify.py --check
python3 ../collaboration/current_complex/mixed_integration/six_conserving_nodes.py --verify-exact
~~~
