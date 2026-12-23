# First variation and radial differential together

In the [regular frame test of the physical residual](physical.md), the scalar upper bound drops from [twenty](rotation.md) to **eleven**. The pair of lower inputs in exterior count six has at most **one** class after imposing the first variation. The ten remaining directions in the bound come from positive radial levels at the final weight. This computation does not assign a value to the physical residual in that space.

## The lifted action

Use the [rotation notation](rotation.md#horizontal-scalar-action-at-nonzero-curvature) and $Q+\epsilon V_J$ modulo $\epsilon^2$. Keep the same boundary coordinates $A(z,R,0)=\int_0^R a(z,t)\,dt$, $B(z,R,0)=-b(z,R)$, projecting out the torus only at the end. Write $P=H_{yyy}$ and $\Delta_3=2q\partial_q^2+3\partial_q$. For functions of $q$ this is the Laplacian in the three $x$ directions. The [potential variation](variation.md) at exterior count one is $S_z dz+S_y dy$ with
$$
       S_z=-P\Delta_3 B,\qquad
       S_y=-P\Delta_3 A_q+L\,\partial_q S_z .
 \tag{1}
$$
Indeed $\Delta_x(L B_q)=L\,\partial_q(\Delta_3 B)$, since $L=\beta\cdot x$. The variation is evaluated at $\epsilon=0$ whenever multiplied by $\epsilon$.

With $A_y,B_y$ initially taken at fixed $R$, solve
$$
 \begin{aligned}
 A_y+U\mathcal D_z B-\epsilon P\Delta_3 A_q&=0,\\
 C=\mathcal D_z A-H_y B+2qB_y+\epsilon(1+2q\partial_q)S_z,\qquad C_R&=0.
 \end{aligned}
$$
Use the vector
$$
 X^z=A_R+LB_R,\qquad X^y=-B,\qquad
 X^{x^i}=(B_y+\epsilon\partial_q S_z)x^i-\beta^i\mathcal D_z B.
$$
The divergence is $\partial_R C$, since the extra $x$ divergence is precisely $\epsilon(3+2q\partial_q)\partial_q S_z$. Moreover
$$
 \begin{aligned}
 XR&=-A_z-LB_z+C-\epsilon S_z,\\
 XL&=A_y+L B_y+\epsilon S_y,\\
 \iota_X F&=d_{\rm sp}(A+LB)-C\,dz+\epsilon(S_z dz+S_y dy).
 \end{aligned}
$$
Thus the differential on $H$ to count one is again $-C+C(z,0)$. The [ambient vector variation](variation.md#polarization) has zero constant term on the entire family of forms. This permits the same pair choices as in the rotation calculation, now with the first-order lift just given. In particular the rotation and shear projections of this vector vanish. The equations at zero vector and first exterior count are unchanged on the eliminated coordinates.

For the recursion at fixed $q$, write $A_k,B_k$ for coefficients after $R=q+H$. The exact equations modulo $\epsilon^2$ are
$$
 \begin{aligned}
 \partial_y A_k&=(k+1)H_y A_{k+1}-U\partial_z B_k
   +\epsilon P(k+1)(2k+3)(k+2) A_{k+2},\\
 \partial_y B_k&=(k+3/2)H_y B_{k+1}-\tfrac12\partial_z A_{k+1}
   +\tfrac{\epsilon P}{2}(2k+3)(k+2)(2k+5)B_{k+2},\\
 C&=\partial_z A_0-H_yB_0-3\epsilon P B_1 .
 \end{aligned}                                                   \tag{2}
$$
In the second line the coefficient follows by imposing the vanishing of the $q^{k+1}$ term in $C$. The boundary values in $y$ are independent of $\epsilon$. Each new $y$ coefficient can therefore be computed directly, through any required $U$ degree.

## Reading the vector action at the axis

Temporarily write $D=Q+\epsilon V_J$. As in [the rotation calculation](rotation.md#the-vector-bracket-and-the-rotation-axis) use
$$
 G=A+LB-\int_0^z C(t,0)\,dt,\qquad
 D\gamma+\iota_XF-\epsilon S=d_{\rm sp}G
$$
at first exterior count. Apply $D$ again and restrict to $y=0$ on the rotation axis $L^2=2Uq$. Take the spatial $dL$ coefficient with $z$ fixed. The count-two equation is
$$
 \begin{aligned}
 \frac{L}{U}Da-(1+2q\partial_q)Db
   ={}&\partial_L\bigl(X^z XR+(XL)X^y\bigr)\\
      &+\epsilon\left(\frac{L}{U}V_J X^z-V_J X^y+
                 X^z\partial_L S_z+X^y\partial_L S_y\right).
 \end{aligned}                                                   \tag{3}
$$
Here $\partial_L$ includes the dependence of $q$ on $L$. Indeed relative to the ordinary rotation identity the extra terms are $\epsilon(\iota_{V_JX}F-\iota_X d_{\rm sp}S-DS)$, where $V_JX$ is the ambient vector variation. The last term has no $dL$ component since $S$ has only $dy,dz$ components. The other two give the displayed terms with the odd factors in their prescribed order. A correction of count two to the form in the term $\iota_{V_JX}F$ contributes nothing at this count, by the vanishing of the constant vector variation. The form perturbation of the four-form vector cancels inside its full contraction as in the rotation identity. Unlike an evaluation at $x=0$, the axis comparison retains all powers of $U$.

For explicit coefficients use the following formulas at $y=0$. Put $\delta=S_z(z,0,0)-S_z(z,q,0)$ with the arguments in the order $z,q,y$. The order-$\epsilon$ correction inside the spatial derivative in (3) is
$$
          (a-Lb_q)\delta+\frac{L\delta}{2q}\,b .
$$
In fact $C(z,0)=H_y(z,0)b(z,0)+\epsilon S_z(z,0,0)$, and $(B_y+\epsilon\partial_q S_z)|_{y=0}$ changes by $\epsilon\delta/(2q)$. There is no pole since $\delta$ vanishes at $q=0$. In the second line of (3) one has
$$
       S_z=P\Delta_3 b,\qquad S_y=-P\Delta_3 a+L\partial_q S_z .
$$
The pieces besides the two ambient vector terms have odd part $L/U$ times
$$
              a_q\delta-bP(\Delta_3 a)_q
$$
and even part
$$
 -(b_q+2q b_{qq})\delta+
  (1+2q\partial_q)\left(\frac{\delta b}{2q}\right)
       +b(1+2q\partial_q)\partial_q S_z .
$$
These follow by cancelling the term from $\partial_L\delta$ against $X^z\partial_L S_z$. The even part is then divided coefficientwise by $-(1+2q\partial_q)$ to read the variation of $b$.

## Ambient vector terms

There is a possible further contribution in (3) from varying the zero-vector part of $V_J X$ against the count-two correction of the potential on the horizontal slice. It vanishes in both required components. Indeed in [the five-potential symbol](../../../curvature-coupling/completion.py) eliminate the momentum of the varied slot. Three unvaried potentials are the background $-R\,dz$, since $L\,dy$ is killed by the two determinant derivatives. For a nonzero last determinant its three potential covectors must include the varied covector, the corrected potential and one background $dz$. This rules out the $z$ component. For the $y$ component the last determinant already has $dy,dz$. Expand its two momenta using conservation. They cannot both come from the single corrected potential by antisymmetry. At least one must therefore take a third derivative of a background $R$. Every background derivative of order at least three has all its directions in the $y,z$ plane, so this last determinant vanishes too.

For the two-vector terms use [the ambient formula](variation.md). To describe the implementation, choose $\beta=(r,0,0)$, write $w=x^1$ and restrict to the axis after all differentiations. Then $L=rw$, $U=r^2$, $q=w^2/2$ on the axis. On expressions in $w,q$, write a $w$ derivative for $\partial_w+w\partial_q$ and a $q$ derivative for $\partial_q$. For two scalar arguments $f,g$ of this form the bilinear expression in the ambient formula is
$$
  2H_{yy}(f_{ww}g_q+f_qg_{ww}+f_qg_q)
   +(f_{ww}+2f_q)g_{yy}+f_{yy}(g_{ww}+2g_q)-2f_{wy}g_{wy}.
$$
This follows directly since the transverse Hessian is diagonal on the axis, with entries $f_{ww},f_q,f_q$. Use it on $X^j,\partial_j X^i$ for $j=z,y,1$ with $i=z,y$. For $j=2,3$ the two arguments have a common linear factor $x^j$. Writing $\lambda=B_y$ at fixed $R$, the sum of their contributions before the overall minus sign is
$$
                -4H_{yy}\lambda_w(X^i_q)_w-4\lambda_y(X^i_q)_y .
$$
Here all derivatives on the already constructed fields use the original spatial coordinates. These formulas use the undeformed lift throughout. In (3) multiply the coefficient of $w^{2k+1}r^{2m-1}$ by $2^k$ to obtain the $U^m q^k$ coefficient of $Da$, and multiply that of $w^{2k}r^{2m}$ by $-2^k/(2k+1)$ for $Db$.

## Normalizing translations with the variation

Return to [the scalar translation letters](pairs.md), with $x,y$ denoting the two odd translations. For the leading count differential with one insertion keep $Z,W,Q'$ as in the normalized rotation calculation, now including the variation. Use $W y$ for minus the coefficient of $y$ in the differential of $y$ at $x=0$, and $Q'y$ for its component free of $x,y$. The potential variation has no translation input, since the lifts of those inputs are constant fields and all the Laplacians in (1) vanish. In the vector variation the ambient terms differentiate each vector, and the undifferentiated $a$ cancels in (3). Hence $Z$ is unchanged, as are $Wl=2Zt$, $Zy=c$. Write
$$
                Q f=-xl-2yt+f^\circ .
$$
This $Q$ denotes just the operator raising count by one, including $\epsilon$. The coefficient $f^\circ$ has no translation letters. Taking the coefficient of $x$ at $y=0$ in $Q^2f$ gives $Q'l=-2ct+Z f^\circ$ modulo $f$. Indeed the torus curvature in the projected square acts on $f$ by a scalar times $f$.

The normalized words stay the same by the filtration in $\epsilon$ and radial order. Rule (4) of the translation calculation is unchanged. For $G$ free of $l$ its other rule becomes
$$
 xyF_{p+1}tG\ \longmapsto\
  \frac{xyF_pWG-xF_p Q'G+p xF_{p+1} f^\circ G}{2p}.
$$
The last term requires the first rule if it contains $l$. Without $l$ it is discarded since it is free of $y$. Thus this substitution terminates even when the pole initially stays fixed. The two direct equations are
$$
 \begin{aligned}
 Q(xyF_pG)
 &=\mathcal N\!\left(xyF_p(Q'G+(Wy)G)-p\,xyF_{p+1}f^\circ G-xF_p(Q'y)G\right),\\
 Q(xF_1 lG)
 &=\mathcal N\!\left(-xF_1(l Q'G-f^\circ ZG)+xyF_1(lW-2tZ)G\right).
 \end{aligned}                                                    \tag{4}
$$
In the second line $Z(f^\circ G)$ comes from reducing $xF_2l f^\circ G$, and the term $(Z f^\circ)G$ cancels the corresponding part of $Q'l$. A factor of $f$ in $f^\circ$ gives exactly the same rule since $Zf=l$. These derivations also show why differentiating only the regular coefficients while leaving the scalar pole fixed would give a different matrix.

## The two-weight matrix

After the lower-count eliminations of the [physical quotient calculation](physical.md#dimension-bound-for-the-physical-coefficient) the first two inputs at count six obey the joint cocycle equation modulo $\epsilon^2$. Its differential is exactly the leading increment computed above, by the same pair filtration. Any boundary of this joint complex can be removed at count six by a boundary of the full differential times $e_3$ in the physical quotient. This removal retains the induced order-two correction, whose value is immaterial for an upper bound.

The [replay](test_insertion.sh) gives the following [ranks](test_insertion.log) over the same prime field as the [scalar calculation](ranks.md).

|Input and levels|Incoming space|Middle|Target|Incoming rank|Outgoing rank|Upper bound|
|---|---:|---:|---:|---:|---:|---:|
|Count six, $T=7,9$ jointly, all levels|182947|306831|292929|$130102+2171$|$172225+2332$|1|
|Count seven, $T=11$, positive levels|92089|89462|47994|$52171+1273$|$35578+440$|0|

The second row is the target for extending the joint input to the final equation modulo level zero. Its vanishing means this positive-level test alone cannot further obstruct a lower input. The count-six ambiguity at the final weight has dimension at most ten by the [radial calculation](rotation.md#coupled-ranks). Consequently the bound on the ordinary count-seven scalar output is
$$
                            1+10=11 .
$$

Run `bash test_insertion.sh`. In the first run the final argument `1` to [the transfer code](transfer.hpp) includes both weights and the [Hamiltonian variation](insertion.hpp). The ordering adds one thousand to the reported level at the second weight, retaining the previous radial and signed grading within each weight. Every word is included using the same finite ranges as the radial calculation. In particular the largest normalized exterior second-index sum is at most $5+(9+7-1)/2$, below the cutoff. No term can return from above it: a variation of a commuting letter adds a vector, while a variation of a vector at $U^i$ increases the total exterior second index by $1+i$ plus the number of new commuting factors by the weight equations. The same holds with the translation prefixes included before normalization. All new divisions are by units modulo $251$. The five composition evaluations are implementation checks. The square-zero identity used for the ranks follows from the full differential and the quotient comparison.
