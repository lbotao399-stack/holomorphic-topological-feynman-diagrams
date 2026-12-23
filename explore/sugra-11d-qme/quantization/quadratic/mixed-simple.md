# Binary cubics with a double derivative root

Use the [rank-two mixed orbit](mixed-two.md) and write
$$
 P_3=ay^3+by^2t+cyt^2+dt^3,\quad
 I=c^2-3bd,\quad J=2c^3-9bcd+27ad^2.
$$
In this calculation $J$ denotes the cubic polynomial in the coefficients, distinct from the integrated curvature vertex. The following statements hold.

1. For $R=q+zy+P_3$, the adjoint differential at $dz\wedge dR$ is exact on vectors **if and only if** $P_3$ is not a cube of a linear polynomial, counting zero as a cube.
2. For every pair of scalars $\alpha,\beta$ with at least one nonzero, the same [supported seventh obstruction](cone.md) vanishes on the entire principal open
   $$
                      \alpha I^3+\beta J^2\ne0 .                 \tag{1}
   $$
   In particular $J\ne0$ includes all double-root cases with $d\ne0$ and noncube $P_3$. It also includes the incidence $d=0,c\ne0$ of [regular quadratic pencils](nearby.md).
3. With additional support $c=d=0$ on $b\ne0$, the map from degree zero of the [complex of equations](cone.md#the-complex-of-equations) to the absolute obstruction is zero as well.

The second assertion is for each principal open separately. On their union an overlap in Čech degree one remains to be tested. The third assertion concerns a class **with** the stated extra support in every column. It does not supply such a lift.

## Exactness on vectors

The three translation minors are
$$
   6ac-2b^2,\qquad 9ad-bc,\qquad 6bd-2c^2.
$$
They vanish together exactly for a cube, since they measure linear dependence of the two partial derivatives. Also $J=2cI+3d(9ad-bc)$. The case $I\ne0$ was treated by the [four-variable Gaussian](mixed-two.md#the-homogeneous-family-has-no-vector-homology).

When $I=0,d\ne0$, substitute $t-cy/(3d)$ for $t$. The resulting cubic is $dt^3+J y^3/(27d^2)$. When $I=d=0$ one has $c=0$. For $b\ne0$ a shear then leaves just $b y^2t$. Constant factors in the choice of volume change neither exactness nor the preserving-vector equation, so we may rescale this last polynomial to $y^2t$.

In both noncube cases the four horizontal derivatives of $R$ form a regular sequence, by first eliminating $x^1,x^2$ and $z+(P_3)_y$, leaving the nonzero polynomial $(P_3)_t$. For a polynomial vector $X$ preserving volume and the two-form, put $u=Xz$ and $v=XR$. By [horizontal division](adjacent.md#the-two-horizontal-gaussian-calculations),
$$
           u,v\in\mathbb C[z,R],\qquad u_z+v_R=0 .
$$
If both are zero the same division in exterior degree three makes $X$ the image of a closed two-form. These arguments apply in each spatial weight $(3,3,2,2,4)$ on $(x^1,x^2,y,t,z)$.

First let $P_3=ay^3+dt^3$ with $ad\ne0$. At $z\ne0$ take $y_c^2=-z/(3a)$ and $R_c=zy_c+a y_c^3$. Then
$$
     R-R_c=q+(y-y_c)^2(3a y_c+a(y-y_c))+dt^3 .
$$
Make the middle term a square in a formal coordinate. The leading density in the new coordinates is a nonzero constant times $z^{-1/4}$. Use Gaussian integration by parts in the three quadratic variables and in the last variable the functional with
$$
 \langle t^{3j}\rangle=
    \frac{\prod_{0\le k<j}(k+1/3)}{(ds)^j},\qquad
 \langle t^{3j+1}\rangle=\langle t^{3j+2}\rangle=0 .
$$
Here $s$ is the formal Gaussian parameter and $j\ge0$. These moments give $\langle\partial_t p\rangle=3ds\langle t^2p\rangle$. For $r=R-R_c$ the ratio of the consecutive moments $\langle r^{n+1}\rangle/\langle r^n\rangle$ is $(n+11/6)/s$, since the three quadratic variables contribute $3/2$ and the cubic contributes $1/3$.

Expand $u=\sum_{n\ge0}u_n r^n$ and $v-R_c'u=\sum_{n\ge0}v_n r^n$. Integration of the divergence at the coefficient of $s$ gives $v_0=0$. If $u_n$ is the first nonzero coefficient, the planar equation kills $v_1,\ldots,v_n$. Only the leading density contributes at order $s^{-n}$, giving
$$
 u_n'-\frac{u_n}{4z}+(n+11/6)v_{n+1}=0,\qquad
 u_n'+(n+1)v_{n+1}=0,\qquad
 10z u_n'+3(n+1)u_n=0.
$$
This is impossible for a nonzero polynomial in $\sqrt z$. Hence both planar components vanish.

Now let $Z=zy+y^2t$ and $R=q+Z$. Average $X$ over rotations and reflections of $x$. This keeps $u,v$ fixed. The averaged $x$ component is radial, so $Xq$ vanishes at $q=0$ and the divergence in $x$ is $\partial_q(Xq)$. Write $u=G_R,v=-G_z$ for a polynomial $G(z,R)$. The change from $q$ to $R$ has Jacobian one. Thus at fixed $z,R$ the remaining divergence is
$$
                  \partial_y(Xy)+\partial_t(Xt)=0 .
$$
Take a polynomial primitive $W(z,R,y,t)$ with $Xy=W_t,Xt=-W_y$. Write $W_0=W(z,Z,y,t)$. At $q=0$ tangency gives
$$
             G_z(z,Z)+y G_R(z,Z)+Z_y(W_0)_t-Z_t(W_0)_y=0 ,
$$
since the two terms differentiating the second argument of $W$ cancel. Invert $y$ and substitute $t=(Z-zy)/y^2$. The equation becomes
$$
        \left.\partial_y W_0\right|_{z,Z}
             =\frac{G_z(z,Z)}{y^2}+\frac{G_R(z,Z)}{y}.
$$
A Laurent derivative has zero residue, forcing $G_R=0$. Hence $W_0=-G_z(z)/y+C(z,Z)$ with $C$ polynomial. Substituting back $Z=zy+y^2t$ forces $G_z=0$ by polynomiality at $y=0$. This proves exactness also on the last noncube family.

For a cube with $d\ne0$ reduce to $P_3=dt^3$. The field $z\partial_y$ preserves the volume and the two-form, with $XR=z^2$. Every vector in the wedge image annihilates $R$. For a cube independent of $t$, the constant field $\partial_t$ preserves both structures and is outside the image since the two-form vanishes at the origin. This proves the converse.

## Affine comparison on (1)

Write $L=\alpha I^3+\beta J^2$ and let $S=y\partial_t$ act on cubic coefficients. The weights of $I,J$ under the [determinant-one torus](mixed-two.md#intrinsic-cubic-and-choice-of-frame) are $-12,-18$. The identities
$$
 SI=SJ=0,\qquad
 S\left(\frac{\alpha I^2}{2}(bc-9ad)+\beta J(9acd-6b^2d+bc^2)\right)=L
$$
give a single affine slice by setting the expression in parentheses to zero and $L=1$. The first condition uses its ratio to $L$ as shear parameter. The second uses a thirty-sixth root and finite invariants. The simultaneous reflection of $x^1,t$ preserves the slice.

For the two translation mates use the first-jet coefficients of $y^2,yt,t^2$. Their matrix at the homogeneous field is
$$
                  \begin{pmatrix}3a&b\\2b&2c\\c&3d\end{pmatrix}.
$$
The minors generate the unit ideal on this affine slice. Hence the matrix has a left inverse over its coordinate ring, obtained by combining the two-row adjugates. For the third coordinate take the determinant with these columns followed by the vector of the three coefficients. Together these rows give an invertible change. Indeed the first two columns split off a rank-two free summand and determinant identifies the quotient with the free line. The left inverse may be averaged for the finite actions. The third coordinate is the passive first-jet pole.

The other blocks, effective weights and finite filtration are those of the [three-pole calculation](mixed-two.md#keeping-all-jets-and-the-three-passive-poles). In particular the two normalized frame parameters are removed before taking linear homology. The remaining cubic tangent directions are form cycles and the vector calculation above gives exactness on every fibre. Thus the relative group has odd parity and multiplication by the square of the rotation curvature is onto. The [three closed frame generators and the deformed equation](mixed-two.md#the-absolute-obstruction) now give the second assertion.

## Two additional supported coefficients

At $c=d=0,b\ne0$ normalize $a=0,b=1$ by shear and torus, using $Sa=b$ and torus weight two for $b$. The same tangent block is invertible in the formal neighborhood. Pair the translations with the $y^2,yt$ coefficients and retain $t^2$. In addition to the constant $dz\wedge dt$, this first-jet coefficient and the rotation curvature, retain poles in $c,d$. Both new coordinates are independent even linear classes by the intrinsic cubic calculation. In particular the residual shear and torus do not move them to first order at the central cubic.

To ensure finiteness use spatial weights $(30,30,21,18,39)$. The potential has weight $60$, the two-form weight $99$ and the volume weight $138$. Subtract $69$ on form slots and $30$ per ordinary degree to form the effective weight. The five passive weights in the preceding order are
$$
                         -42,-24,-60,-3,-6 .
$$
All remaining nonparameter form jets have positive effective weight after removing the same horizontal gauge and normal blocks. The lower raw bounds for second-jet potentials with an $x^i$ or $z$, third-jet potentials, third-jet horizontal parts in the kernel and fourth or higher forms are respectively $105,111,114,108$. Only finitely many exterior generators have nonpositive weight. Thus the signed degree in deviations, negative on poles, is bounded at each effective weight. In particular higher terms differentiating the two new poles are allowed. Any term nonlinear in deviations increases the signed degree and the first differential is the linear one.

Five passive shifts give odd relative parity, with surjective curvature square as before. The same cone argument proves the third assertion. This uses no extrapolation of the Gaussian computation to a pure cube.

Run `python3 -IB mixed-simple.py | cmp - mixed-simple.log` for [the finite checks](mixed-simple.log). The sampled ranks include both types of double root and the failure at a pure cube.
