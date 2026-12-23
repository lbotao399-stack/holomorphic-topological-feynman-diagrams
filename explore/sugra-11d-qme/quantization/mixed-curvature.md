# A curvature term in the mixed-frame lift

In the mixed calculation the three rotation ghosts have even $D$-images among the supported coordinates. Horizontal representatives omit those ghosts. A direct decoupling of the scalar slice from the rotation curvature would need to lift its stabilizing even fields at the undeformed scalar origin. The following example gives an obstruction to that lift. It makes no claim that the physical residual is nonzero.

Use $R=q+zy$ as in [the adjoint calculation](mixed-three.md) and set $u=x^3$. For a rotation parameter $\epsilon$ along the third axis take
$$
 F_\epsilon=dz\wedge dR+\epsilon\,du\wedge dy.
$$
Then $F_\epsilon\wedge F_\epsilon/2$ is exactly the fixed linear rotation in the first two coordinates after contraction with the volume, with its orientation determined by the chosen volume. Its order-two coefficient in $\epsilon$ vanishes.

Consider the bare Hamiltonian $H=z^2R^2$. Define the following polynomials, with partial derivatives at independent $z,R,y$:
$$
 B=\frac{10}{3}R^2+\frac23 zyR,\qquad
 C=-\frac{11}{3}Ry^2-\frac29 zy^3,\qquad
 G=H+\epsilon u B+\epsilon^2 C .
$$
Take
$$
 Vz=G_R,\qquad Vy=-B,\qquad
 Vx^i=\frac{2zR}{3}x^i+\epsilon\,\delta^i_3 C_y .
$$
The constant order is the vector lift of $H$. The divergence vanishes. At first order its two nonzero contributions are $(22/3)uy$ and $-(22/3)uy$, while the second-order $z$ component $-11y^2/3$ is independent of $z$.

Since $B_y=2zR/3$ and $C_y=-B_z-yB_R$, one has
$$
 Vq=2q B_y+\epsilon u C_y,\qquad
 VR=-G_z-\frac{35}{9}\epsilon^2 y^3 .
$$
Indeed the constant-order identity is $2qB_y+yH_R-zB=-H_z$, and $C_z+yC_R=-(35/9)y^3$. Contraction gives
$$
 \iota_V F_\epsilon=dG+\frac{35}{9}\epsilon^2 y^3 dz,\qquad
 \mathcal L_V F_\epsilon=-\frac{35}{9}\epsilon^2 dz\wedge d(y^3).
$$
Thus the first correction preserves the two-form through linear order, and at quadratic order there is a nonzero multiple of $B_{0,3}$ in odd adjoint homology.

This coefficient does not depend on the equivariant first-order choice. Let $A=dz\wedge dR$ and $B'=du\wedge dy$. Two first-order vector corrections differ by an even cycle in the rotational triplet. The [adjoint homology](mixed-three.md) contains only rotational scalars, so the difference is $[A,S]$ for an equivariant odd $S$. Evaluating the equivariant map on its own axis gives $[[A,B'],S]=0$, since $[A,B']$ is that axis rotation. Graded Jacobi therefore makes $[[A,S],B']$ exact. Changing the vector lift at second order contributes only a boundary.

One can also allow an equivariant change of the form with the same fixed curvature. Its first-order difference is an odd cycle in the triplet, hence a boundary. A formal divergence-free coordinate change removes it, preserving the axis rotation because the corresponding equivariant vector commutes with that rotation. The remaining second-order form difference is an odd cycle. Its variation under $H$ cannot affect the $B_{0,3}$ coefficient. Indeed the even action of $z^2 R^2$ sends each odd row $j$ to $j+2$. Finally a change of the zeroth-order lift by a boundary can be made directly using the full form: for an invariant odd $S_0$, the field $[F_\epsilon,S_0]$ preserves $F_\epsilon$ by graded Jacobi and rotation invariance.

Consequently a comparison requiring a rotation-equivariant lift of this scalar generator at a fixed scalar origin, independent of the curvature, fails already at order two in the rotation parameter. This does not exclude a more general comparison with additional curvature terms.

[Replay](mixed-curvature.py) checks all spatial components of the contraction, the divergence, and the polarized curvature matrix.
