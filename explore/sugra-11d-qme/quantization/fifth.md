# Fifth-order quantization at the flat vacuum

For the [minimal twist](https://arxiv.org/abs/2111.03049) on $\mathbb R\times\mathbb C^5$, take the classical interaction $I$ with cubic coupling $g$. Put $u=\hbar^2$ and use the [calibration](../curvature-coupling/third-order/comparison.md) $\lambda^3=gu/(14\,155\,776\pi^{10})$. Give $\lambda,u$ orders one and three, respectively. With the same first three corrections $J,K,B$ as at [fourth order](fourth.md), there exist simultaneous local corrections $C,I_5$ for which
$$
             I+\lambda J+\lambda^2 K-u B-\lambda u C+\lambda^2 u I_5
$$
solves the local quantum master equation through order five. This statement includes the density and the potential gauge symmetry, with polynomial jets at zero field strength. The leading part of $I_5$ has thirteen inputs. The construction chooses a fourth-order primitive that extends. It does not establish this property for every fourth-order primitive.

## The first two marked vertices

Write $Q_g=\{I,-\}$ for the classical differential. For the unrooted two-loop contact $\mathcal O_2$, primes denote derivatives in the interaction. At coefficient $\lambda^2 u$ the equation is
$$
 \begin{aligned}
 Q_g I_5&=-R_5,\\
 R_5&=\mathcal O_2'(I)K+\tfrac12\mathcal O_2''(I)(J,J)
                      -\{J,C\}-\{K,B\}.
 \end{aligned}                                                     \tag{1}
$$
There are twelve vertices and thirteen edges at two loops. For the symmetric twelve-linear contact before division by $12!$, the coefficients are $12/12!=1/11!$ and $\binom{12}{2}/12!=1/(2\cdot10!)$. The tree contact is half the bracket of the action with itself. The two mixed terms each occur twice with negative sign.

For a sign check put $S=I+\lambda J+\lambda^2K$. The tree defect $\{S,S\}/2$ is zero through $\lambda^2$. In the [interior consistency identity](scales.md) the terms of loop count two are
$$
       \{S,\mathcal O_2(S)\}+\mathcal O_2'(S)\big(\{S,S\}/2\big)=0 .
$$
Its coefficient of $\lambda^2$ gives
$$
 Q_g\left(\mathcal O_2'(I)K+\tfrac12\mathcal O_2''(I)(J,J)\right)
  =-\{J,\mathcal O_2'(I)J\}-\{K,\mathcal O_2(I)\}.
$$
For the tree terms use $Q_gK=-\{J,J\}/2$ and the lower equations for $Q_gB,Q_gC$. The terms with $\mathcal O_2$ cancel. The terms with $B$ cancel by $\{J,\{J,B\}\}=\{\{J,J\},B\}/2$. The remaining terms are
$$
 \frac{g}{14\,155\,776\pi^{10}}
       \left(\tfrac12\{J,\{K,K\}\}+\{K,\{J,K\}\}\right)=0
$$
by odd Jacobi. Hence $Q_g R_5=0$ on the full fields.

## One choice of the lower coefficients

First set $g=1$. In the [strict algebra](wall/branch.md) the vectors are divergence-free, each has at least one derivative, and the potential $\gamma$ enters the corrections by its closed two-form $F=\partial\gamma$. The auxiliary wall parameter has power $m$. At vector count $h$ and form count $w$, the interaction has $h+w=m+3$, the bulk defect has $h+w=m+4$, and the determinant order is $n=(m+w-1)/2$. Truncate simultaneously at $m\le10$ and $n\le9$. This is compatible with the local heat operations. The two degrees add on trees, and a contact with $l$ loops adds $3l$ and $l$ respectively.

The [joint solution through seven](wall/full-seven.md), [eighth bulk equation](wall/paths/) and [ninth equation through five vectors](wall/paths/fifth.md) give a solution on this entire bulk truncation. Indeed $h=2n+5-2w$ in the defect, so at $n=9$ only $h=1,3,5$ occur in the truncation. All coefficients through $m=8$ are complete because $n\le m+1$. The [changes of representative](wall/branch.md#the-first-six-powers) remove powers one, three and five and match the specified $\lambda J,\lambda^2K,-uB$. Powers seven and nine cannot contribute to the even equations through ten. Their possible odd partners have already been removed, and odd interior loops vanish by reflection.

There is a further choice at $m=8$. Let $A'$ denote the strict integrated algebra and $B'$ its subcomplex annihilated by the ten constant two-form actions. For constant $f$ these send $X$ to $g(f\wedge F)^\sharp$ and $F$ to $-\partial\iota_X f$, with $\sharp$ defined by the volume. Divide the power-eight coefficient by the coefficient of $-\lambda u$ in that power. Its difference from the [previous Ward solution](fourth.md#simultaneous-ward-conditions) is a closed eleven-input term of weight 35. The [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md) gives
$$
       H^{11}(B')_{35}\ \xrightarrow{\ \cong\ }\ H^{11}(A')_{35}.
$$
Add a Ward representative of the difference class to the previous solution. This defines the $C$ used here. The remaining difference is a boundary. Use the [generator flow](wall/branch.md#changing-the-representative) at power eight to change it, retaining the induced change at power ten. This step uses surjectivity on classes, without any assumption that the difference class vanishes. Only differentiated vectors and the ten actions are required of the new $C$.

## The seven form counts

Divide the power-ten coefficient by the scalar coefficient of $\lambda^2 u$ at unit coupling. This is a ratio of coefficients in the auxiliary parameter, so no field is inverted. Denote the resulting components by $(I_5)_w$. Write $d_0$ for vector transport and $d_2$ for the substitution $X\mapsto(F\wedge F)^\sharp/2$. The equations in the truncation are
$$
 d_0(I_5)_w=-(R_5)_w-d_2(I_5)_{w-2},\qquad
 w=1,3,5,7,9,\qquad (I_5)_{-1}=0 .
$$
In particular the two marked vertices and both brackets in (1) use the same lower choices at all five counts. The last equation uses the internal half-spinor contribution in the [wall Hessian](wall/paths/spin-contact.md).

The [translation comparison at fixed count](wall/branch.md#translation-comparison-at-fixed-count) applies to each step. In ordinary cohomology the defect has degree nineteen and principal weight $35=5\cdot7$. At $w=11,13$ the remaining equations are $d_0$-closed by (1) and the preceding counts. Their ordinary vector degrees are eight and six. The [extension theorem](wall/extension.md) applies since $11\le7+6$ and $11\equiv7\bmod 2$. At $w=13$ there is no vector left in the interaction for the quadratic substitution. This proves simultaneous exactness in $A'$.

For strict reduction of (1) use the [two orientations of every edge](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions). The derivative of a Wick pairing under a constant two-form action is zero. The off-shell divergence in the classical variation vanishes on a free transverse vector or transfers to a gradient on a potential edge. The latter vanishes by exact-shift invariance after any other variations. These arguments apply to each of the two distinct marked vertices. The [bivalent heat composition](../curvature-coupling/fourth-order/#strict-reduction-and-translations) gives a derivative on each surviving classical vector. The other external letters keep their derivatives. Thus $R_5$ belongs to $B'$. Injectivity of
$$
                    H^{14}(B')_{45}\longrightarrow H^{14}(A')_{45}
$$
gives one thirteen-input primitive in $B'$ obeying all seven equations.

Restore the cubic coupling by the [homogeneous powers](../curvature-coupling/fourth-order/#orders-and-the-remaining-group). The following derivative counts include the derivatives extracting the field strengths from the potentials.
$$
\begin{array}{c|rrrrrrr}
 w &1&3&5&7&9&11&13\\
 h=13-w&12&10&8&6&4&2&0\\
 \text{power of }g&1&2&3&4&5&6&7\\
 5n+h-w&36&37&38&39&40&41&42\\
 n&5&6&7&8&9&10&11
\end{array}
$$
Indeed the differential increasing $w$ by two introduces one $g$, and the two Ward variations agree at each output power. The construction is regular also at $g=0$.

## Density and potential

Use $\rho=1-\nu$ for the density and $X=\mu/\rho$. First lift the chosen $C$ by the [fourth-order recursion](fourth.md#lift-to-the-full-potential-theory). With $D_a$ denoting total differentiation and $a,b$ tangent slots, the full differential on the variables needed here is
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_gX^a=-X^bD_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_g F=-\mathcal L_X F .
$$
The scalar-potential vertex $\beta\,\mathrm{div}\,\mu$ would have to be internal in a positive-loop contact, since a univalent vertex gives zero. Transferring its divergence gives the same gradient zero as above, also with the $K$ insertion or two $J$ insertions. All surviving density legs are external. The second variation of the three-potential vertex leaves a field strength. Tree brackets between the corrections contract only a vector and a potential. Consequently the full closed $R_5$ projects to the strict expression used above, with no additional source from the scalar potential.

Extend the strict $I_5$ to these variables. The error $Q_g I_5+R_5$ is in the kernel of setting $\nu=D_aX^a=0$ with their jets. At the least arity the differential is $\nu\mapsto D_aX^a$, zero on the other letters. The [integrated density resolution](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential) makes this kernel acyclic in the arities used here, starting at fourteen for the error. Subtract a kernel primitive at each least arity. All nonlinear terms raise the arity, so the recursion is finite at every coefficient. The linear primitive exchanges a vector derivative for a density. Transport introduces one vector and one derivative, and the quadratic variation exchanges one vector for two potentials and adds two derivatives. Hence the table persists with density fields excluded from $h$ and their derivatives included in the derivative count. This proves (1) on the full fields. There is no linear term and the vacuum remains the flat one.

For the [positive-scale theory](scales.md) use integer degrees two and three on $\lambda,\hbar$. The defect vanishes through degree ten. Degree eleven would require an odd loop number. The scale composition, gauge-fixing comparison and [residual identities](residual.md) therefore hold modulo degrees at least twelve.

## The sixth equation

At coefficient $u^2$, write $\mathcal O_4$ for the genuine four-loop contact. The lower solution yields the closed residual
$$
\begin{aligned}
 R_6={}&\mathcal O_4(I)-\mathcal O'_2(I)B+\tfrac12\{B,B\}\\
 &+\frac{g}{14\,155\,776\pi^{10}}\left(
  \mathcal O''_2(I)(J,K)+\tfrac16\mathcal O'''_2(I)(J,J,J)
                         +\{J,I_5\}-\{K,C\}\right).
\end{aligned}
$$
The [coefficient replay](fifth.py) checks the signs, multiplicities, contact and field counts, coupling powers, and the arithmetic of the finite rank tests. It does not evaluate the four-loop contact. A solution at sixth order requires cancelling the sum with compatible lower choices.
