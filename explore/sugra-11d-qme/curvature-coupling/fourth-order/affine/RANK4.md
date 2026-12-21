# Absolute cochains on the rank-four open

Let $P$ be principal weight and $w$ form count. For divergence-free vector fields $X$ and closed two-forms $F$, keep all vector slots, including constant and linear ones. At fixed form count use
$$
 d_0 X=-X\cdot\partial X,\qquad d_0 F=-\mathcal L_X F .
$$
Thus $X_j,F_j$ at Taylor order $j$ have respective principal weights $2j-2,2j-1$, and $F_j$ contributes one to form count. Localize over the open where $f=F_0$ has rank four, using the absolute complex and finite-order polynomial jet cochains.

**On this open the absolute hypercohomology is zero in every vector degree if $P+5w>0$.** In particular this applies at $(P,w)=(25,9),(25,11)$.

## A moving frame

Cover by charts on which a four-dimensional principal skew block of $f$ is nondegenerate and a specified entry $\lambda$ of that block is nonzero. Any intersection uses the same construction with one of the chart choices. Write the reference coordinates as $(y^1,y^2,y^3,y^4,z)$ and put
$$
 f_*=dy^1\wedge dy^2+dy^3\wedge dy^4 .
$$
A determinant-one matrix $G_0$ depending regularly on $f/\lambda$ satisfies $G_0^{\mathsf T}(f/\lambda)G_0=f_*$. Take the indicated pair of coordinate vectors as the first symplectic pair. Subtract its symplectic projections from the two other vectors of the block and divide one of them by the resulting nonzero pairing. Subtract all four projections from the remaining vector and normalize this kernel vector to determinant one. Only the specified units have been used.

Temporarily adjoin a square root of $\lambda$. The extension is finite étale and $d_0$ extends by the derivative rule. The initial complex is the invariant part for the two signs, so vanishing descends by averaging. Take
$$
 G=G_0\operatorname{diag}(\lambda^{-1/2}I_4,\lambda^2),
 \qquad G^{\mathsf T} f G=f_*,\qquad \det G=1 .
$$

The divergence-free fields preserving $f_*$ are exactly
$$
 x=H(y)+\psi(y)\partial_z,\qquad
 \iota_H f_*=d_y h(y)
$$
for formal functions $h,\psi$ in the four horizontal coordinates. Indeed $d\iota_x f_*=0$ implies horizontal Hamiltonian form and independence of $z$. Horizontal divergence is zero, so the vertical coefficient too is independent of $z$. This Lie algebra includes all five translations and its vertical fields form an abelian ideal.

Use the de Rham differential $d$ on the extended chart and the ordinary Chevalley–Eilenberg differential of this Lie algebra on $x$. With $u$ the column of the five coordinates, make the substitution
$$
 F(u)=f,\qquad X(u)=(dG)G^{-1}u+Gx(G^{-1}u).
$$
This is the moving-frame map as in the second-order calculation. For $M=(dG)G^{-1}$ we have $dM=M\wedge M$ and $df=-M^{\mathsf T}f-fM$. Differentiating the transported field gives the mixed brackets with $Mu$, and the transported field preserves $f$. Hence the substitution is a chain map.

## Comparison and contraction

Filter by the number of letters other than $f$, counting every vector letter. On the target count every $x$ letter and base differential. At fixed $P,w$ and vector cochain degree these filtrations are bounded. Indeed $P+w$ assigns zero to all chart functions and base differentials, $2j$ to $F_j$ for $j\ge1$ and $2j-2$ to $X_j$. There are at most five negative-cost letters. The frame is of cost zero.

The count-preserving differential on the source comes from the maps on inputs
$$
 X_{j+1}\longmapsto -d\iota_{X_{j+1}}f,\qquad j\ge1.
$$
Here $d$ in the display is the spatial exterior derivative. Each map is onto. In the reference frame choose a homogeneous one-form primitive of the required two-form by Euler contraction. Remove its $dz$ part by subtracting the differential of the integral of that coefficient in $z$. The resulting horizontal primitive gives the four horizontal components by $f_*$. Integrate minus their divergence in $z$ for the last component. All operations preserve the required polynomial orders. The kernels are the positive-order stabilizer fields above. The order-one vector slot, left intact at this step, splits into stabilizer and ten orbit directions by differentiating the frame identity. The order-zero slot is entirely in the stabilizer.

Dualizing these split maps leaves the stabilizer cochains and ten base differentials, since every complementary pair is contractible by dividing the usual contraction by its positive pair count. The substitution is precisely this isomorphism on the first cohomology page. The target differential increases the count by one. Bounded filtered comparison gives a quasi-isomorphism on the chart and every intersection.

For the combined scaling of weight $P+5w$, with parameter $s$,
$$
 f\longmapsto s^4 f,\qquad X_j\longmapsto s^{2j-2}X_j,\qquad
 G(s^4 f)=G(f)\operatorname{diag}(s^{-2} I_4,s^8).
$$
The frame transformation on a horizontal field of order $j$ supplies $s^{2j-2}$, and on a vertical field supplies $s^{2j+8}$. Thus the target ghost weights are zero for $H_j$ and $-10$ for $\psi_j\partial_z$, including $j=0$. This makes the substitution homogeneous. The vertical ghost count $k$ is preserved by the differential, since the vertical fields are abelian and the horizontal fields form a subalgebra. The base de Rham weight on this summand is
$$
 P+5w+10k.
$$
When positive, contraction with the infinitesimal base scaling divided by that weight contracts the total complex. It anticommutes with the stabilizer differential by the tensor product signs. The same computation can be taken in each $P,w$ separately, since the two commuting scalings act through powers of the same diagonal frame correction. Descent to the original charts and the finite Čech comparison prove the assertion.

## Passage to the affine relative group

At $w=9,11$, write $h$ for vector degree plus Čech degree and $P=25$. The zero constant form has codimension ten and hence contributes no support below $h=10$. The absolute rank-two support calculation on $f\ne0$ gives vanishing for $h\le17-w$. Together with the rank-four result the two support triangles imply affine polynomial absolute vanishing in this range.

One also has a direct injection from affine polynomial relative cohomology at $h=17-w$ to absolute cohomology. Filter the relative complex by positive vector count. Its first differential is translation transport on $w$ forms and the vector slots of Taylor order at least two. The momentum vanishing lemma of the uniqueness calculation puts its cohomology in translation degree five since $w\ge9$. Thus relative cohomology vanishes for vector degree below five. In the absolute filtration by slots outside the linear subalgebra the second page is the relative cohomology tensored with scalar $\mathfrak{sl}_5$ cohomology. All modules are finite-dimensional in each degree and fixed polynomial bidegree. A differential hitting $(17-w,0)$ could only come from $(17-w-r,r-1)$ with $r\ge4$, since scalar cohomology vanishes in degrees one and two. Its first index is at most four. This proves the injection without imposing relative cochains on any localization.
