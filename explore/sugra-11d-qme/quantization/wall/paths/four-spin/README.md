# Four ordered spinor arguments

At determinant eight the order-one derivative can turn a four-spinor coefficient into a two-spinor coefficient. This term then enters the equation for the ninth-order insertion. We describe the gauge comparison in the **formal metric complex** and the spinor loop on its undifferentiated representatives. Finite-rank evaluation is a separate step.

## A polarization using all three relative momenta

Temporarily use four ordered Dirac factors. Let $V$ be an even-dimensional quadratic space, with dimension a multiple of eight. The tensor of four Dirac spaces is a spin module for $V\otimes\mathbb C^4$ with the product form, using the graded tensor product of the four Clifford actions. The four individual skew actions are even and do not depend on the ordering signs of this construction. Use the exterior model on $V\otimes\mathbb C^2$. The projection of the four orthogonal axes onto the creation space can be taken to be the columns
$$
       L=\begin{pmatrix}
            1&0&3\mathrm i/5&-4\mathrm i/5\\
            0&1&4\mathrm i/5&3\mathrm i/5
          \end{pmatrix}.
$$
Indeed $LL^{\mathsf T}=0$ and its rows are independent, so a dual isotropic complement supplies the annihilation parts by the Witt decomposition. The simultaneous skew action is the ordinary induced action on the exterior space. For the individual action on slot $i$ the part raising exterior degree by two has coefficient, up to the common nonzero Clifford scalar,
$$
                   L_{\alpha i} L_{\beta i}.
$$
Here $\alpha,\beta$ enumerate the two creation species. The four symmetric squares sum to zero and any three form a basis of the symmetric square. This is the useful difference from the polarization which pairs axes one and two, and axes three and four, separately.

Eliminate the fourth spinor momentum by parts. The other three momenta are unrestricted. The order-preserving part of the positive gauge differential is $d_g$ on the skew jets. At fixed spinor order $l$ and exterior degree $k$, filter first by $k+2l$. In addition to $d_g$, the part preserving this filtration is the insertion of a first gauge jet and differentiation in one of the three spinor momenta, with precisely the creation coefficient just computed. Indeed a positive gauge jet of order $a$ lowers $l$ by $a$ and can raise $k$ by at most two. Simultaneous constant actions cancel by covariance. The point transport at this filtration acts on the three momenta by the linear vector action and on the other coefficient slots as usual. Nonlinear vector terms on the spinors lower $l$.

## The formal comparison

Use all ordinary metric contractions without finite-rank relations. A coefficient has closed traces, and paths ending at creation labels. An empty path is permitted between the two different species. Products of the empty path are permitted in this formal calculation. The identifications at each fixed number of endpoints can be checked in sufficiently large dimension. No negative chirality or permutation projection is imposed before the calculation.

At fixed exterior degree and momentum order take $d_g$ cohomology first. By the [open path calculation](../README.md#the-open-paths), closed traces give the jets of $D,C_4$. A nonempty path of length $r$ gives an exterior $r$-fold first-jet word, with $1\le r\le5$. Its colour product is completely symmetric. Interchanging its end species gives sign $(-1)^{r+1}$, since reversing the skew word contributes $(-1)^r$ and the creation variables anticommute. In particular the three singleton species $11,12,22$ are odd independent exterior generators in each of the five spatial directions.

These representatives give a subcomplex also for the first-jet creation term. Filtering by the spinor order gives its comparison with the full associated graded. Denote the singleton variables by $x_{\alpha\beta,j}$ for $1\le\alpha\le\beta\le2$ and spatial directions $j$. Change basis on the three independent spinor momenta by the three independent symmetric squares and absorb their common scalar. Call the resulting momentum coordinates $z_{\alpha\beta,j}$. The extra differential is then
$$
          \sum_{\substack{1\le\alpha\le\beta\le2\\
                              1\le j\le5\ \mathrm{directions}}}
                 x_{\alpha\beta,j}
                 \frac{\partial}{\partial z_{\alpha\beta,j}} .
$$
The reverse operation has anticommutator equal to the sum of momentum and singleton degrees. Dividing by this sum on positive degrees contracts all fifteen pairs. No mixed singleton survives. This step uses all three independent spinor momenta.

The surviving cochains have no spinor derivatives and no singleton paths. They are actual gauge cocycles before passing to any associated graded. Transport is exactly the point differential on the closed currents and the exterior factors. Thus their inclusion computes formal semidirect cohomology. For detail, take the gauge comparison first at fixed vector degree and then the vector filtration. In the filtration by $k+2l$ the same representatives at $l=0$ already realize every surviving gauge class and have no correction to their gauge differential. The filtrations are bounded on every fixed upper bound on $k+2l$ and at fixed spatial weight. Taking their union gives the formal result. This argument also allows an inhomogeneous equation whose source lies in the displayed subcomplex, by applying the comparison to its quotient.

For example the single triple of the [oriented insertion](../oriented.md#the-two-tangent-operators) gives a source of this type after completing the metric currents. The two-spinor coefficient is one spinor bracket paired with three skew first jets in a symmetric fourth trace. Substitution of a second spinor bracket for one skew letter gives the exterior derivative on that bracket. Interchanging the two even brackets leaves the symmetric trace unchanged. Averaging puts half the derivative on their product. Exterior derivatives on the remaining first jets vanish. Integration by parts leaves only the derivative of the coefficient, with both brackets undifferentiated. The same argument works on a quintuple with the symmetric sixth trace.

## Vector degrees zero through two

For a homogeneous four-spinor cocycle of total degree twenty, subtract formal boundaries to reach the representatives just described. Write $s,r$ for the counts of $D,C_4$, and $n_j$ for the counts of nonempty paths of length $j$. With $h$ vectors the degree condition is
$$
                 2s+4r+\sum_{j=2}^5 j n_j=16-h .
$$
If there is no fourth trace, the point cohomology in vector degrees zero through two vanishes.

Indeed for $s=0$ the width before the $h$ horizontal vector strips is at most $\sum n_j+h$, whereas it must reach $8+h$ in all five rows. This forces $h=0$ and eight doubletons, which supply only sixteen of the forty derivatives. For $s>0$ there are at most seven exterior marks. In the [point scaling](../marked-scaling.md#point-assertion) each contributes at most one vertical index. The required count of vertical indices is $8+v$ for $v$ vertical ghosts. Thus the open rank-four calculation is zero. The complement has codimension three, proving the claim. Empty paths carry no spatial indices in either argument.

## The first spinor loop

With undifferentiated spinors at the four-spinor mark, only a hexagon with two internal spinor flags can reduce the spinor number to two. Both remaining spinor arguments are on the mark. No derivative falls on them. The orders of the other five vertices sum as in the [circle computation](../../../../../type-i/gravity/#integrating-the-currents). In fact choose the marked phase as the origin. Each scalar transport insertion chooses an arrow to another momentum with the mean-zero circle kernel. A transport with no incoming arrow integrates to zero. Thus the transports consist of cycles of even lengths, with independent uniform ordering of the gauge actions. The momentum determinant uses the five unmarked arguments. The result contracts the marked spin pair against the symmetric product of five, three or one skew actions on the spin representation, with the remaining slots filled by the corresponding polarized tangent traces. All unmarked skew inputs have one derivative. This is an identity before using any cohomology comparison.

In particular this loop preserves every spectator fourth trace. In the ordinary scalar contraction an original nonempty word is never split. In the paired polarization a contraction can join or close words. The same is true after changing the creation plane within its component, since a change of basis, creation of empty pairs and contraction of pairs of free ends generate this action. For a term without fourth traces put $u=n_3+n_5+2(n_2+n_4)$. If the resulting second spinor pair has $a$ closed traces and $m$ nonempty paths then
$$
                          2a+m\le 2s+u+5 .
$$
A closed nonempty trace needs two matrix factors, except for a single even-length path, counted twice for precisely this reason. Empty paths between the two remaining end species do not survive because the final coefficient has just one pair of spinors and its Clifford indices are alternating.

## Finite dimension

The four chiral projectors commute with the actual semidirect differential, and one can alternate the ordered spinor arguments at the end. The particular symbol filtration above need not commute with these projectors. More importantly, at dimension sixteen the metric evaluation has a kernel. In the enlarged determinant resolution the two creation species are two additional alternating sets of endpoints. Some of the seventeen alternating indices can now be creation slots. Thus the formal comparison alone does not prove the corresponding assertion on the actual four-spinor coefficient. Nor does the scalar contraction formula account for a chiral volume term in an uncontrolled lift.

For a direct finite-rank restriction on an undifferentiated term, the spinor coefficient after alternation lies in $\Lambda^4 S^+$. The [weight computation](check.py) gives [nine summands](check.log), each with multiplicity one. In particular there is no scalar or adjoint summand. Thus a term without nonempty paths or with just one skew path vanishes after actual alternation. One symmetric traceless path is allowed.

The calculation uses the $D_8$ weight coordinates with positive half-spin weights $(\pm1/2,\ldots,\pm1/2)$ with evenly many minus signs. For four ordered tuples exclude repeated weights by the set-partition coefficients $1,-6,3,8,-6$ on block sizes $1111,211,22,31,4$ and divide by $24$. Each column of the sign patterns can be summed independently while tracking parity along the four rows. A dominant weight has entries of absolute value at most two, integral with even sum. Apply Weyl denominator alternation with $\rho=(7,6,5,4,3,2,1,0)$ to obtain the multiplicity. The sign of the image of the zero entry is forced by even sign parity. The dimension formula then gives
$$
       135+5304+1820+60060+3638544+716040+162162+6435+6077500
        =10668000=\binom{128}{4}.
$$

Run `python3 -IB check.py | cmp - check.log` for the three-column minors and the decomposition.

At fixed spinor order the [positive skew-jet comparison](finite.md) includes both orthogonal branches through skew degree eleven. At [degree twelve](finite.md) and [degree thirteen](three.md) the argument covers first-column heights at most eight. The determinant twists with longer first column are open at these two degrees. These statements precede the spinor momentum differential. Run the respective checks with the [spinor replay](../spin.sh).

## Determinant nine

At zero vectors the [top relative symbol](top.md) at order 27 is a boundary on the actual chiral coefficient, including both orthogonal branches. This uses the first-jet quotient and the next equation in momentum order. At [order 26](axis.md) the one-axis ranks are $66+372=438$, and restriction detects all 508 primitive coefficients. Consequently the three equations use one actual primitive. The [mixed momentum calculation at 25](mixed.md) gives the common primitive for three pure and three mixed deficit patterns, using an actual gauge restriction for the final three-direction equation.

The [projective-line comparison](bundle.md) includes all jets of both currents and reduces the actual scalar to order at most nine. Its [local gauge calculation](axis-local.md) includes every positive Taylor action in a neighborhood of each of the six roots. The [one-quadratic comparison](quadratic.md) identifies the transport test on the section of the gauge cohomology sheaf. This [removes all spinor derivatives](descent.md), leaving the global first sheaf cohomology. The [lattice at the six roots](lattice.md) and the [commuting-quadratic test](four-currents.md) remove that term, so the actual scalar is a gauge boundary. The [one-vector calculation](one-vector.md) removes the next coefficient with both associated wall changes. It uses the [quadratic presentation](quadratic-presentation.md), [odd lattice](lattice-odd.md) and current-order restriction suggested by the independent reviewer `mt_five_review`. The [two-quadratic comparison](pairs.md) also includes the bracket summand. The [two-vector removal](two-vectors.md) uses the three-quadratic compatibility, both sheaf groups and the stabilizer calculations of the same reviewer. The [two- through four-vector bounds](transport.md) and [higher-vector argument](seven.md) of the independent reviewer `mt_scale_review` give surjectivity in total degree eighteen for homogeneous cocycles. The lower pair in the wall equation can give an inhomogeneous source, so this last assertion alone does not lift the wall defect.

On each layer of the [cycle resolution](../higher/cycles.md) the [first two rows](cap.md) and [plane stabilizer](plane.md) exclude every scalar transport invariant with a fourth-trace current. For two or more metric currents alone, only relative orders 26 and 27 are possible on the associated symbols. The inhomogeneous terms between layers still have to be included.

The [Jacobi calculation](jacobi.md) gives the two-spinor contact identity including the crossed contractions. On an arbitrary actual four-spinor coefficient the two successive contractions admit a formal lift with zero composite. The [complete source](source.md) now satisfies [equation (3)](jacobi.md#an-arbitrary-four-spinor-input) through six vectors. The [all-vector source](all-source.md) by `mt_orbit_review` supplies the identity at the [higher cutoff](../../eleven-nine.md), using the [seven-vector comparison](../spin-ten/upper/README.md#seven-vectors) by `mt_five_review`. The [free tensor calculation](free.md) handles the secondary projection for homogeneous undifferentiated representatives. The [sourced doubleton](../coupled-nine/secondary.md) has a corresponding reduction conditional on the additional transport equation for its three-form. These secondary calculations are by the independent reviewers `mt_five_review` and `mt_orbit_review`.

The [three-vector solution](three-vectors.md) uses the [local torsion](root-torsion.md) and [degree-three passive calculation](passive.md) by the independent reviewer `mt_scale_review`, the [second rotation](lattice-three.md) by `mt_five_review`, and the [torsion-free sections](free-sections.md). At higher orders the [first nonquadratic types](fifth.md) and [current counts](lattice-high.md) constrain the homogeneous equation. The [four-current calculation](active-current.md) treats the indicated fourfold restrictions. Run `bash higher.sh` for these checks and `bash bundle.sh` for the preceding gauge comparisons.

The [five-vector classification](multi-five.md) and [four-spinor source](five-source.md) give the outgoing gauge equation at four vectors. In addition to the triple with six metric currents it has terms with a varied fourth trace and a single quintuple. The [passive comparison](source-types.md), [paired residues](paired-roots.md) and [three marked tensors](source-colours.md) give a [simultaneous solution at four vectors](four-vectors.md). At [five vectors](five-vectors.md) only the first metric variation of the two-spinor coefficient is needed. Its two contacts hold with the same lower solution. The [six-vector lift](six-residue.md) uses a paired residue at infinity and the outgoing seven-vector source. The [source calculation](source.md) verifies both identities with those representatives. The residue method is due to the independent reviewer `mt_five_review`.

For ten metric currents the [point calculation](labelled/) uses exchange of the first two constant currents in the quadratic bracket quotient. The [descent](one-mark-descent.md) removes the single fourth trace at six vectors and both unconstrained marks at five vectors with their four-spinor coefficients. The [alternating lattice](lattice-sign.md) tests the first-jet multiplicities independently. The [mixed Hessian](mixed-mark.md) accounts for both products of marked bilinears at four vectors. The descent, lattice and Hessian arguments are by `mt_orbit_review`. Run `python3 -IB labelled/check.py` for transcript arithmetic and use the [matrix replays](labelled/#replay) for both primes.

The [additional seven-vector test](seven-three.md) and [free six-vector lift](six-free.md) by `mt_orbit_review` give the input for the [operator differential](ten-source.md). The [ordered primitive](ten-spin.md) and [two remaining cuts](ten-bulk.md) solve the bulk equation at seven vectors. The operator differential, outgoing comparison and point weights were separately reviewed by `mt_five_review`. Run `bash higher.sh --full` to include the seven-vector reconstruction.

At nine currents the [homogeneous calculation](nine-spin.md) also gives the sign of the remaining sourced triple. At the last level the higher open Lie degrees can be discarded even beside arbitrary cyclic factors.

The [gradient commutator](weil-mark.md) and [two marked factors](two-mark.md) treat both products of bilinears. The [auxiliary Hessian calculation](operator-chain.md) keeps the two adjoint labels independent until the last projection. These calculations are by `mt_orbit_review`, with the formal incidence projection checked by `mt_five_review`.

The [seven-vector equations](seven-low.md), [Cartan identity](seven-cartan.md) and [spatial derivative on the rank-two support](seven-support.md) cancel the two theta contributions against the [sourced triple](seven-old.md). The [other marks](seven-rest.md) permit a closed seven-metric adjustment. These arguments are by `mt_orbit_review`. The independent [last-level replay](last-level.py) by `mt_five_review` tests all positive momentum orders as well. Run `bash higher.sh` for the short checks and `bash higher.sh --full` to include the two lower point tests over both primes.

The [higher paired source](nine-high.md) by `mt_orbit_review`, with the last-level correction suggested by `mt_five_review`, completes the [simultaneous nine-current argument](nine-joint.md). The [bulk and physical calculation](../../../odd/through-nine.md) includes the third generator as well.

The [eleven-current calculation](next-projection.md) uses the closed tenth-order change and an independent operator for each of the single triple and quintuple. The [six-vector correction](../spin-ten/endpoint.md) leaves the projection unchanged. The calculation is by the independent reviewer `mt_scale_review`, with [separate counts](next-projection-review.py) by `mt_five_review`.

At determinant twelve the [two-mark contributions](two-fourths.md) to the direct third derivative and the induced second derivative both vanish on projection to eleven metric factors. The [pure eleventh source](two-fourths-source.md) has at most nine cycles in this sector. The [two-spinor correction](two-fourths-spin.md) vanishes after the hexagon and the same projection before choosing a primitive. These cochain tests are by `mt_scale_review`. They leave the projection of the primitive to be determined.

For the seventh-order equation at eleven field strengths, the [free six-spinor solution](six-source.md) by `mt_five_review` supplies a particular antecedent through five vectors. Its difference from the actual coefficient is still required. At determinant ten the same reviewer resolves the [two endpoint corrections](ten-extra.md) and [family C](ten-double.md). The [width-ten test](ten-width.md) extends the marked-vector calculation. The [two independent spinor orders](ten-grade.md) give a local criterion for eliminating the paired residue error, using the separate grades suggested by `mt_orbit_review`. Applying this criterion requires both the source test and a global preimage.

For ordered Dirac slots the [second binary line](ten-cross.md) and its [two weight bounds](ten-edge.md) by `mt_five_review` give a simultaneous comparison of the one-tail families. Using the source of the surviving two-term Koszul complex gives the [degree-twenty comparison](ten-cone.md) through seven vectors. This supplies an antecedent through seven whenever the lifted source and the actual equation hold through eight vectors. Its outgoing residue still requires a separate check.

The [lower marked products](mark-removal.md) and [three higher rows](high-mark.md) were removed simultaneously by `mt_scale_review`. After recomputing the lower lifts, the [six-spinor equation](six-reduced.md) is homogeneous through five and has only four free products on its right hand side through seven. It still uses the actual six-spinor coefficient.
