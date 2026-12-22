# The first three fourth-order equations from one exceptional wall

At the eleven-dimensional origin the one-, three- and five-form components of the [fourth residual](../../curvature-coupling/fourth-order/) have a common polynomial primitive. Put $g=1$ temporarily. With $w$ counting closed two-forms and $d_0,d_2$ denoting the parts of the classical differential which preserve $w$ and raise it by two,
$$
 d_0 C_1=(R_4)_1,\qquad d_0 C_3=(R_4)_3-d_2 C_1,\qquad d_0 C_5=(R_4)_5-d_2 C_3 .
$$
All three equations hold on arbitrary five-dimensional jets with the same lower coefficients. The result uses no division by the field strength. One equation in the [polynomial criterion](../../curvature-coupling/fourth-order/affine/) remains at $w=7$.

The reason a boundary condition helps is that the boundary variation contains the value of the bulk interaction at the wall current. An obstruction in the bulk appears in the consistency equation for that variation. Independent Cartan colours test it on freely varying exact two-forms. Conversely a boundary anomaly represented by a polynomial in currents can be cancelled by a bulk vertex. This determines the next coefficient of the bulk interaction while solving the boundary equation.

1. The [half-space heat calculation](heat.md) gives this identity before assuming existence of either quantization. It includes mixed graphs with real heat rows and either image sign.
2. The [initial equations](initial.md) use one $E_8$ gauge factor and half the constrained vector wheel. They recover the calibrated value of $\lambda^3/(g\hbar^2)$.
3. The [current calculation](current.md) gives the required cohomology through fourteen gauge inputs and faithfulness on up to eight currents. Thus the [induction](heat.md#solving-the-equations-in-the-order-detected-at-the-wall) works through inverse determinant exponent five.
4. At exponent six the [projection of the consistency equation](projection.md) solves the bulk equation. Its proof uses a rank-four Darboux calculation on a dense open and the [seven-pair test](radial.md) on fourteen labelled Cartan arguments. The resulting primitive is polynomial at the origin.
5. The [extension lemma](extension.md) controls the ordinary polynomial cohomology at low vector degrees. It uses regularity before inverting the transverse determinant and one resonant spectrum.
6. [Returning to the calibrated branch](branch.md) removes possible terms in the auxiliary solution and matches the specified lower corrections. At fourth order the inverse determinant exponent equals $4+(w-1)/2$.

The proof constructs cochains by finite linear splittings. The individual coefficients of the eleven-input primitive have not been tabulated. The wall is an auxiliary calculation on strict fields. No interacting boundary condition on all fields is asserted.

## Replay

Run ./replay.sh here for the [sector checks](heat.log), [orientation and branch checks](branch.log), [resonance tests](extension.log), [projection checks](projection.log) and [seven-pair inversion](radial.log). Run ./replay.sh --inputs to include the hexagons, colour projections, two-field-strength rank calculation at both primes, the weight-ten matrices, support calculations and the degree-fourteen shear test. The [large degree-fourteen bracket certificates](../../curvature-coupling/third-order/uniqueness/ambiguity.md#checking-the-new-minors) have a separate replay.

The half-space calculation and sixth-order projection were carried out by the independent reviewer `mt_orbit_review`, the colour comparison by `mt_five_review` and the extension calculation by `mt_scale_review`. The initial data and the return to the calibrated branch were separately checked against them.
