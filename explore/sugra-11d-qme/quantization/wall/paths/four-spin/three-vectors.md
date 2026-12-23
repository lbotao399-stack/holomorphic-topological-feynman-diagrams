# The three-vector four-spinor coefficient

Keep the [two-vector solution](two-vectors.md). With $C_h$ the remaining four-spinor coefficient on $h$ vectors, the next two relations read
$$
        d_g^{\rm spin}C_3=0,\qquad
        d_X C_3+d_g^{\rm spin} C_4=0 .
$$
In this equation $C_4$ labels the four-vector coefficient. It is unrelated to the fourth-trace current. The relations are homogeneous because the [lower pair](../lower-nine/) is zero through four vectors. We prove that $C_3$ can be set to zero as well.

## The linear and quadratic restrictions

The actual gauge class has degree fifteen. In this degree the [two comparison maps](two-vectors.md#the-two-comparison-maps) give surjectivity on the alternating bracket kernel $K_3$. There is also surjectivity on the scalar type $(9^5)$ in degree fifteen. That type is excluded already in the [three-vector cone estimate](transport.md#the-passive-coefficient), including its linear-field terms. On the shifted derived group the two tests have the same exact sequence
$$
 0\longrightarrow H^1(\mathcal H^{15})
      \longrightarrow\mathbb H^{15}
      \longrightarrow H^0(\mathcal H^{16})\longrightarrow0 .
$$
Here all the gauge cohomology sheaves include the canonical twist. The [second rotation and row count](lattice-three.md) give zero on both restrictions on the left. For the right term the [torsion calculation](root-torsion.md) excludes every open-count torsion factor since all counts are even. The [connecting ranks and row count](free-sections.md#application-to-the-vector-restrictions) give zero on both restrictions in the remaining quotient. Thus neither test has any physical coefficient on the actual gauge page.

For the scalar restriction the physical projection is the usual signed permutation action. For the triple it is used after the following relative reduction. In degree three the only possible positive linear-field contribution to the split Lie algebra calculation is the third cohomology of $\mathfrak{sl}_5$ with the transport invariants in the coefficient. The preceding scalar test excludes it. Take the invariant relative representative, lifting a transport boundary by gauge cocycles and removing any remaining linear-slot gauge boundaries at three vectors. If the primitive is chosen before physical projection, project its full differential at the end. Permuting the spinors on a relative representative cannot add a linear field slot, since changing the eliminated momentum only multiplies the old symbols by spectator momenta. On quadratic arguments only the zeroth such term survives. Thus the physical triple test applies with no additional terms from the choice of momentum.

## The full coefficient

The relative three-cocycle is zero on $K_3$. Its value on three quadratics therefore factors through the alternating bracket sum. Subtract the differential of a two-cochain on one cubic and one quadratic using an equivariant linear section of that bracket image. At each higher total Lie weight the first remaining coefficient is closed under the bracket differential alone. The [degree-three calculation](third-bracket.md#the-required-third-cohomology) gives a primitive at that weight, since the complementary highest weight has first entry at most nine. Subtracting its full differential only introduces higher weights. This ends at weight at most 45.

Lift the resulting two-vector primitive by a gauge cocycle. Clear the remaining gauge boundary at three vectors. Both operations are [simultaneous wall changes](../../eleven.md#a-closed-pair-in-all-grades-at-nine) and neither reintroduces a lower component. The [four-to-two contact and its composite](jacobi.md#an-arbitrary-four-spinor-input) can now be set to zero through three vectors with vanishing bracket source at the same degrees. This calculation does not require a homogeneous outgoing equation on five vectors.
