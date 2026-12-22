# The four fourth-order equations from one exceptional wall

At the eleven-dimensional origin the one-, three-, five- and seven-form components of the [fourth residual](../../curvature-coupling/fourth-order/) have a common polynomial primitive. Put $g=1$ temporarily. With $w$ counting closed two-forms and $d_0,d_2$ denoting the parts of the classical differential which preserve $w$ and raise it by two,
$$
 \begin{aligned}
 d_0 C_1&=(R_4)_1,& d_0 C_3&=(R_4)_3-d_2 C_1,\\
 d_0 C_5&=(R_4)_5-d_2 C_3,& d_0 C_7&=(R_4)_7-d_2 C_5 .
 \end{aligned}
$$
All four equations hold on arbitrary five-dimensional jets with the same lower coefficients. The result uses no division by the field strength. These exhaust the [polynomial criterion](../../curvature-coupling/fourth-order/affine/).

The reason a boundary condition helps is that the boundary variation contains the value of the bulk interaction at the wall current. An obstruction in the bulk appears in the consistency equation for that variation. Independent Cartan colours test it on freely varying exact two-forms. Conversely a boundary anomaly represented by a polynomial in currents can be cancelled by a bulk vertex. This determines the next coefficient of the bulk interaction while solving the boundary equation.

1. The [half-space heat calculation](heat.md) gives this identity before assuming existence of either quantization. It includes mixed graphs with real heat rows and either image sign.
2. The [initial equations](initial.md) use one $E_8$ gauge factor and half the constrained vector wheel. They recover the calibrated value of $\lambda^3/(g\hbar^2)$.
3. The [current calculation](current.md) gives the required cohomology through fourteen gauge inputs and faithfulness on up to eight currents. Thus the [induction](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) works through inverse determinant exponent five.
4. At exponent six the [projection of the consistency equation](projection.md) solves the bulk equation. Its proof uses a rank-four Darboux calculation on a dense open and the [seven-pair test](radial.md) on fourteen labelled Cartan arguments. The resulting primitive is polynomial at the origin.
5. The [exceptional colour calculation](sixteen/) and [transport test at sixteen gauge slots](sixteen/sixteen.md) also remove the full sixth-order wall defect. The [quadratic shear test](straighten.md) is applied to the first coefficient outside the lower colour model.
6. The [extension lemma](extension.md) controls the ordinary polynomial cohomology at low vector degrees. It uses regularity before inverting the transverse determinant and one resonant spectrum.
7. At exponent seven the [seven commuting factors](seven.md) suffice. The only marked scalar tests are the [common-current lemma](darboux.md), [two-vector calculation](isotropy.md) and [one-vector calculation](isotropy7.md).
8. [Returning to the calibrated branch](branch.md) and [including the seventh power of the inverse determinant](../fourth.md) remove possible terms in the auxiliary solution and match the specified lower corrections. At fourth order the inverse determinant exponent equals $4+(w-1)/2$.

The proof constructs cochains by finite linear splittings. The individual coefficients of the eleven-input primitive have not been tabulated. The wall is an auxiliary calculation on strict fields. No interacting boundary condition on all fields is asserted.

## Beyond the fourth curvature order

The [orthogonal trace kernel](kernel/) has zero gauge cohomology at the first two relation lengths. Its [total cohomology vanishes at length nineteen](kernel/transport.md). Consequently the wall consistency identity lifts to formal vector traces and solves **all bulk components at determinant order seven**, including those with more vector slots than needed at fourth curvature order. This uses only the wall solution through six. The [diagonal action tests](action/) and the [cubic shear equations](cubic.md) bound the possible error in the lift.

The [full seventh wall equation](full-seven.md) is also solved. The [nineteen-letter diagonal action](action/marked/) removes the last unrestricted action kernel needed in the gauge comparison. The [actual colour comparison at seventeen](seventeen/) has a single relation, whose [Lie substitutions](descents/) inject through nineteen. The [scalar](support/) and [one-vector](h1/) calculations test the next two lengths. The latter uses the [four-coordinate frame](scalar-one.md) and [compatibility of the cubic shears](descendant.md).

The [eight-current calculation](eight.md) solves the three bulk equations with one, three and five vector arguments at determinant order eight. The [resolution by paths](paths/) now solves **all bulk components at determinant order eight**. At the point the first possible cohomology of the trace kernel occurs in gauge degree nineteen. After integration and vector transport the required degree-twenty-one group vanishes. The [last scalar differential](paths/determinant.md) is injective on twenty candidates. The new component with seven vectors and seven forms is needed at fifth curvature order. The eighth wall equation itself is a further condition.

At determinant order nine the [degree-twenty-three trace calculation](paths/nine.md) proves that the kernel of evaluation contributes no obstruction. The [coupled equation](paths/frame.md#the-coupled-equation) uses an off-diagonal contraction to eliminate the last four apparent scalar classes. The vanishing applies on all vector arguments, and also in the truncation required for the nine-form term. It remains to control the [order-eight wall insertion](inserted.md#consistency-through-five-vectors). This term includes the Hessian in the internal gauge directions even when every external field lies in a proper subalgebra.

* On the orthogonal restriction the [reflection-odd part](paths/odd.md) vanishes through five vectors. On the [Cartan](paths/cartan.md) the resulting transport class lifts to a polynomial in one free two-form through the same degrees. A [virtual colour test](virtual/) separates gauge classes of up to eleven free currents. On the exceptional algebra a [projection on nine pairs](virtual/e8/twenty/) commutes with all bracket substitutions through twenty letters.
* An alternative [two-marked-pair test](compatibility.md) would suffice with a compatible primitive. The [intersection](intersection.md) and [overlap relations](relations.md) control the two kernels in that criterion. The [single-root calculation](root/) gives the gauge cohomology of one active factor through six letters.
* At determinant order eight the [scalar and one-vector](shear8.md) and [two-vector](two8.md) calculations bound the possible colour support. The [scalar comparison at twenty](support20/) is an isomorphism on all fifteen required types. The [two-row calculation](pairs18/) and the [tetrahedron projections](tetra18/) separate additional colours and first brackets. For relations with the indicated projections, [Lie substitutions through twenty-two letters](marked19/) have no total degree-twenty-one obstruction. The [comparison on seven additional types](old18/) verifies the older summands there, using the [cyclic projections](cyclic19/). This proves that the two specified relations exist. The [three-row action bounds](marked22/) cover the indicated support through twenty-two letters.

## Replay

Run `bash replay.sh` here for the [sector checks](heat.log), [orientation and branch checks](branch.log), [resonance tests](extension.log), [projection checks](projection.log) and [seven-pair inversion](radial.log). This also rebuilds the exceptional-colour matrices, the horizontal Hamiltonian matrices and the [order-eight frame test](isotropy8.md). Run `bash replay.sh --inputs` to include the hexagons, colour projections, two-field-strength rank calculation at both primes, the weight-ten matrices, support calculations and the degree-fourteen shear test. The [large degree-fourteen bracket certificates](../../curvature-coupling/third-order/uniqueness/ambiguity.md#checking-the-new-minors) have a separate replay.

The half-space calculation, sixth-order projection and horizontal Hamiltonian calculations were carried out by the independent reviewer `mt_orbit_review`, the colour comparison by `mt_five_review` and the extension and scalar shear calculations by `mt_scale_review`. The initial data and the return to the calibrated branch were separately checked against them.

Run `bash higher.sh` for the subsequent determinant-order-seven checks, with Python 3.11 or later. The trace kernel calculation is by `mt_orbit_review`, the exceptional colour comparison by `mt_five_review`, and the scalar and one-vector shear exclusions by `mt_scale_review`. The diagonal action and substitutions in the exceptional relation are checked separately.

Run `bash paths/replay.sh` to reproduce the determinant-order-eight scalar test and all 54 determinant-order-nine tests at two primes. The point calculations at gauge degrees nineteen and twenty and the odd and Cartan restrictions are by `mt_orbit_review`.

Run `bash auxiliary.sh` for the marked inputs, virtual colours, single root, two-row and tetrahedron tests, and the transport support bounds. Use `bash auxiliary.sh --large` to include the twenty-letter scalar calculation and the compatibility tests. The virtual projections, root and exceptional colour tests are by `mt_five_review` and the [cyclic projections](cyclic19/), transport support and [marked relation](marked19/) calculations by `mt_scale_review`.
