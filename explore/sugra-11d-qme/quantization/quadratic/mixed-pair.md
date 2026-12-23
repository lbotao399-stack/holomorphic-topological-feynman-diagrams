# One supported lift for the fifth and ninth frame insertions

In the [three-weight cone](cone.md#the-complex-of-equations) at curvature order seven there is a single lift with support at the mixed first-jet orbit satisfying
$$
 \begin{aligned}
     [\Delta_9(A+\epsilon B)]&=0,\\
     [\Delta_5(A+\epsilon B)]&\in
          \operatorname{im}\big(H(\mathcal R)\longrightarrow H(\mathcal A)\big).
 \end{aligned}                                                     \tag{1}
$$
Both groups here use pairs, $D=Q+\epsilon V_J$ modulo $\epsilon^2$. The complexes $\mathcal R,\mathcal A$ are the relative and absolute complexes with the indicated support. The assertion keeps the actual physical residual and does not assume a solution at seventh order.

## Two primitives before restricting the first jet

Write $Y=A+\epsilon B$ in the quotient by relative cochains. Start with the [ninth-insertion lift](mixed-cone.md#adjusting-the-boundary-in-the-support-sequence). In the large open adjoining the mixed orbit to the [higher transverse ranks](regular/puncture.md), a supported lift consists of the class there and a primitive on the smaller open $O$. Write $W$ for the pair of quotient entries of this primitive, so $DW=Y|_O$. Use the right-ordered contraction convention of the ninth-insertion calculation. In particular $\Delta_5^2=\Delta_9^2=0$ and $\Delta_5\Delta_9+\Delta_9\Delta_5=0$ as operators by exterior contraction. All these operations kill relative cochains.

Before restricting the first jet, with $F_0=0$ support, choose absolute pairs $H_9,H_5$ and a relative pair $R$ such that
$$
              \Delta_9Y=D H_9,\qquad \Delta_5 Y=D H_5+R .
$$
Here $H_9$ is the primitive in the [ninth-insertion construction](mixed-cone.md) so $\Delta_9 W-H_9|_O$ is exact. The second primitive exists by the [global relative lift](mixed-relative.md). Their degrees at $T=7,9$ are respectively $T+1,T+5$. The pairs
$$
             \Delta_5 H_5,\qquad
             \Delta_9 H_5+\Delta_5 H_9                              \tag{2}
$$
are closed in degrees $T,T-4$. The first is exact by the [ordinary low-degree vanishings](cone.md#removing-the-first-two-columns-together) and the [puncture degrees](regular/physical.md#lifting-to-support). At weight 35 the preceding puncture degree six is absent. At weight 45 the whole puncture is acyclic.

There is one possible issue for the second pair in (2). At $T=7$ its degree is three. Every supported class there is the boundary of an absolute puncture class $\psi$ of degree two since ordinary degree three vanishes. By the [two frame lifts on the puncture](../origin/frame.md#lifting-both-frame-classes), $\psi$ has a preimage in absolute puncture degree eleven under $\Delta_9$, obtained by adjoining the ninth frame generator and dividing by its nonzero primitive coefficient. Naturality of the support sequence gives a **closed** supported cochain of degree twelve with prescribed degree-three insertion class. Use the suspension sign of the connecting map.

Add such a cochain to the first member of $H_5$ to cancel the first class of the second pair in (2). Its first variation is relative modulo a boundary, since the supported quotient at weight 45 in degree fifteen [vanishes](mixed-relative.md#lifting-the-two-coefficients-together). Thus the added cochain extends by a degree-fourteen second member so that its pair differential is relative. Subtract that differential from $R$. The first pair in (2) remains exact for the same degree reason. The second is now exact as well, since the remaining closed coefficient after subtracting a pair boundary lies in supported degree five at weight 45, which is zero. This correction would be missed by checking ordinary cohomology alone.

## One change of the cone primitive

By [relative vanishing on the higher ranks](mixed-levels.md), take a relative pair $L$ on $O$ with $DL=R|_O$. Hence
$$
                     Z=\Delta_5 W-H_5|_O-L
$$
is a closed **absolute** pair of degrees $T+5$. The class of $Z$ is in both insertion kernels. Indeed
$$
    \Delta_5 Z=-\Delta_5 H_5|_O,\qquad
    [\Delta_9 Z]=-[\Delta_5 H_9+\Delta_9 H_5]|_O .
$$

On the regular frame the [corrected degree-five generator](regular/multiplier.md) acts on the absolute pair after the radial substitution. It is closed through first order, has nonzero constant fifth insertion and has zero ninth insertion. These projections are right graded derivations on products with this multiplier by the [transgression triangle](regular/cube.md#detection-by-group-insertions) for the varied connection. The radial inclusion $e_3\kappa$ commutes with both projections. Consequently multiplying $[Z]$ on the right by the corrected generator and dividing by its fifth insertion gives a closed pair class $[X]$ of degrees $T+10$ satisfying
$$
                        \Delta_5[X]=[Z],\qquad \Delta_9[X]=0 .
$$
Transfer it to $O$ using the [absolute comparison through $T+10$](mixed-cone.md#adjusting-the-boundary-in-the-support-sequence). This step is on the absolute complex. Multiplication of two supported classes is never used.

As in the ninth-insertion construction, lift the absolute pair $X$ on $O$ to a closed element of degree minus one of the full cone. Use the quotient of $X$, third entry zero and last entry the coefficient of $\epsilon^2$ in $(Q+\epsilon V_J+\epsilon^2 V_K)X$. Subtract this cone element from the primitive on $O$. The ninth insertion still agrees with $H_9$ modulo a boundary. Its fifth insertion now agrees with $H_5|_O+L$ modulo a boundary. Thus the fifth insertion of the mixed-supported lift is represented by the **relative** cocycle $(R,L)$ in the support triangle, proving (1). The underived pair on the larger open has been kept fixed.

By [the noncube comparison](mixed-noncube.md#the-fifth-generator-and-the-scalar-test), (1) removes the entire obstruction on $I\ne0$ or $J\ne0$ with a single lift. The [support sequence on the whole first jet](mixed-two.md#one-supported-lift-on-the-entire-first-jet) now applies with the closed conditions $I=J=0$ in place of $I=0$. The obstruction is supported at map rank at most two or on the mixed orbit at $I=J=0$. This does not yet exclude $c=d=0,\ b\ne0$ or the nonzero cubes.
