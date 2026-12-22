# Removing the actual one-vector coefficient

Keep the [scalar removal](lattice.md#the-actual-scalar) and the pure and two-spinor removals at determinant nine. Write $C_h$ for the remaining four-spinor coefficient with $h$ vectors and $d_g^{\rm spin}$ for the positive gauge differential including its action on the four spinors. It follows from the [lower equations](../../eleven.md#a-closed-pair-in-all-grades-at-nine) that
$$
 C_0=0,\qquad d_g^{\rm spin}C_1=0,\qquad
 d_X C_1+d_g^{\rm spin}C_2=0 .
$$
The actual degree-seventeen gauge class of $C_1$ is therefore a transport one-cocycle. At one vector its value on linear fields vanishes on the gauge page. Indeed the coefficient is equivariant, so the cocycle identity on linear fields gives its vanishing on their brackets, which span $\mathfrak{sl}_5$. If necessary, remove the linear gauge boundary by a primitive supported on linear fields. Keep the induced terms on two vectors.

## Lifting the quadratic restriction

For $L_m$ the divergence-free homogeneous fields of order $m$ write
$$
           K_2=\ker(\Lambda^2 L_2\longrightarrow L_3)
$$
for the kernel of the bracket. Use evaluation from the [shifted derived sections](bundle.md#the-bundle-of-formal-coefficients) to the actual complex. On $L_2$ it is onto in gauge degree seventeen by the [one-quadratic calculation](quadratic.md). Here the permutation sign applies after killing the linear value. Changing the eliminated spinor momentum on a quadratic can only introduce lower vector orders, which vanish. Use the [equivariant comparison](descent.md#lifting-the-transport-equation-on-the-gauge-page), including simultaneous reflection. Lift the quadratic restriction by a linear-equivariant map $F$.

On $K_2$ in degree seventeen evaluation is injective. Its kernel would come from degree sixteen of the comparison cone, absent by the [two-quadratic calculation](pairs.md). Thus
$$
            \left.(\mathcal L_X F(Y)-\mathcal L_Y F(X))\right|_{K_2}=0
$$
already on the lifted gauge page. In this formula $\mathcal L$ is the point transport action. The [quadratic presentation](quadratic-presentation.md) extends $F$ to a one-cocycle uniquely. Its evaluation agrees on every Taylor order by generation. Equivalently one can keep only the restriction throughout.

## The two sheaf degrees

For the gauge cohomology sheaves $\mathcal H^j$ including the canonical twist, the shifted degree-seventeen group $\mathbb H^{17}$ has the transport-equivariant sequence
$$
 0\longrightarrow H^1(\mathcal H^{17})\longrightarrow
       \mathbb H^{17}\longrightarrow H^0(\mathcal H^{18})
       \longrightarrow0 .
$$
The [three-strip argument and global descent](sections.md) remove the image of the cocycle in the right-hand term. Lift its degree-zero primitive linearly equivariantly and subtract its action. This leaves a cocycle in the left-hand term. The [odd first-jet lattice and the test on three quadratics](lattice-odd.md) remove it. In particular the three extra relations at nine passive letters do not constitute a transport obstruction. We obtain an invariant $T$ in the middle term with $F(X)=\mathcal L_X T$. Only the linear group is used to split exact sequences. Projection to the physical component can be imposed on the primitive after evaluation.

Represent the evaluated primitive by a gauge cocycle and subtract its full wall differential. The scalar stays zero. Now $C_1$ is a gauge boundary, so subtract the differential of a one-vector primitive as well. Each subtraction uses the [simultaneous change](../../eleven.md#a-closed-pair-in-all-grades-at-nine) at nine, ten and eleven. A primitive starting at four spinors cannot affect the lower pair. In the [contact equations](jacobi.md#an-arbitrary-four-spinor-input) the four-to-two hexagon cannot reduce the vector count. Both the bracket source and the four-to-two term may therefore be taken zero through one vector. The twice-contracted term vanishes in this range as well. This is the joint one-vector assertion.
