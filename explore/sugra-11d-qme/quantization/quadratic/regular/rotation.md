# Computing the radial differential before restricting the physical class

In the [physical quotient test](physical.md) the bound $51$ drops to **20**. At weight $45$ the entire count-six input disappears, including the twenty-six possibilities from the separated radial levels. For a genuinely [relative class](radial.md) at weight $55$ the bound drops from $13$ to **10**. These are dimension bounds before imposing the actual two Hamiltonian variations on the surviving inputs.

## Horizontal scalar action at nonzero curvature

Use the frame of [the radial comparison](radial.md). Write $\beta$ as a rotation three-vector and
$$
 U=\beta\cdot\beta=-s/2,\quad L=\beta\cdot x,\quad
 q=x\cdot x/2,\quad R=q+H(z,y),\quad H(z,0)=0 .
$$
In this section $x$ is the spatial three-vector, and $L$ the linear function, not the signed count of scalar forms. Normalize the radial residues by replacing $v_m$ by $(-2)^m v_m$, so multiplication by $U$ lowers the index by one with coefficient one. Use the constant-rotation family
$$
 F=dz\wedge dR+dL\wedge dy,\qquad
 \tfrac12 F\wedge F=dz\wedge dq\wedge dL\wedge dy.
$$
With the rotation orientation fixed by this equality the only vector curvature at zero vector coordinates is the linear rotation about $\beta$. The family preserves the scalar first jet, all supported equations except the designated scalar constant and rotation triplet, and the ordinary equations at zero vector. Use its form coordinates before passing to the Laurent quotient.

We need precisely the part of the scalar differential raising exterior count by one. First retain the torus connection and project out only the rotation connection. Denote the remaining two families of odd coordinates by
$$
 a(z,q)=\sum_{v,w\ge0} A_{v,w}z^v q^w,\qquad
 b(z,q)=\sum_{v,w\ge0} D_{v,w}z^v q^w .
$$
To compute the vector at exterior count one use functions $A,B$ of $(z,R,y,U)$ linear in these odd variables. Derivatives in the next display hold the other displayed independent variables fixed. Put $\mathcal D_z=\partial_z+H_z\partial_R$. Impose
$$
 \begin{aligned}
 A(z,R,0,U)&=\int_0^R a(z,t)\,dt,&
 B(z,R,0,U)&=-b(z,R),\\
 A_y+U\mathcal D_z B&=0,&
 C&=\mathcal D_z A-H_y B+2q B_y,\qquad C_R=0 .
 \end{aligned}                                                     \tag{1}
$$
Then a lift is
$$
 X^z=A_R+L B_R,\qquad X^y=-B,\qquad
 X^{x^i}=B_y x^i-\beta^i\mathcal D_z B.
 \tag{2}
$$
Indeed
$$
 \begin{aligned}
 XR&=-A_z-LB_z+C,& XL&=L B_y+A_y,\\
 \iota_X F&=d_{\rm sp}(A+LB)-C\,dz,&
 \operatorname{div}X&=\partial_R C=0 .
 \end{aligned}
$$
Here $d_{\rm sp}$ differentiates the spatial coordinates. For the divergence, the terms $L\mathcal D_z B_R$ cancel between the $z$ and $x$ derivatives. The rest is $\mathcal D_z A_R+2B_y-H_y B_R+2q B_{yR}$. Consequently the leading differential on the scalar potential is
$$
                     QH=-C+C(z,0),\qquad C(z,0)=H_y(z,0)b(z,0).
 \tag{3}
$$
The linear rotation and shear projections vanish: the $x$ derivative of $X^x$ at the origin is scalar and the $x$ derivative of $X^y$ is zero. The torus projection is $-A_{1,0}/2$.

For an explicit solution of (1) expand $A,B$ in $q$ **after** replacing $R$ by $q+H$, and write $A_k,B_k$ for the coefficients of $q^k$. In these equations $\partial_y,\partial_z$ hold $q$ fixed. Then
$$
 \begin{aligned}
  \partial_y A_k&=(k+1)H_y A_{k+1}-U\partial_z B_k,\\
  \partial_y B_k&=(k+3/2)H_y B_{k+1}-\tfrac12\partial_z A_{k+1},\\
  C&=\partial_z A_0-H_y B_0 .
 \end{aligned}                                                     \tag{4}
$$
For a single input monomial first take $U$-degree zero, then each higher degree in order. At each step the $A$ equations use only the previous $B$ and the $B$ equations use the new $A$. Integration from $y=0$ and descent from the largest $q$ power determine the answer uniquely. Equivalently compute increasing $y$ coefficients using (4), which uses only lower $y$ powers on the right when solving a positive power. This also gives coefficientwise finiteness on full Taylor series. At $U=0$ one recovers exactly [the scalar lift](../../odd/regular.md#the-scalar-differential), with $B$ the negative of its spatial $y$ coefficient.

These choices can be made in the horizontal pair reduction. Choose the transverse form coordinates to vanish on the displayed family at zero vector and the transverse vector coordinates to vanish on (2) to first exterior order. This includes the first members of the twenty-two normal pairs: subtract the restriction of each projected quadratic vector on (2), which at $\beta=0$ is already zero. Such choices are invertible by the original linear splitting, with corrections of higher deviation count. The horizontal differential of a transverse form vanishes on the lift to exterior order one by (3), and that of a transverse vector vanishes at exterior order zero by the four-form identity. The three translation partners vanish at count one for the same reason as the transverse forms. Modulo the constant forms and odd variables the normal support equations are unchanged, as $\beta=0$ there. Thus the ordinary pair projections and supported residue inclusions of the radial calculation apply. The projected scalar vector has no term of count zero in its differential. Higher corrections to $F$ start at exterior count two and to $X$ at three. The scalar differential raises exterior count by at least one, also before the torus projection: on rotation scalars a vector-free term in a vector equation would contradict the zero-vector family. Hence these higher corrections cannot alter (3).

## The vector bracket and the rotation axis

Write $\alpha=-R\,dz+L\,dy$ and $G=A+LB-\int_0^z C(t,0)\,dt$. To exterior order one,
$$
                   Q\alpha+\iota_X F=d_{\rm sp}G .
$$
To obtain the bracket apply the projected differential again and restrict to the rotation axis $x\parallel\beta$. At count two
$$
          d_{\rm sp}QG=-\tfrac12 d_{\rm sp}\iota_X\iota_X F
                      =d_{\rm sp}\bigl(F(X,X)/2\bigr)
 \tag{5}
$$
after pullback to this axis, using odd vector coefficients. Indeed the full form differential is $-\mathcal L_X F$. The vector differential is $-[X,X]/2$ plus the volume dual of the full wedge square and the correction subtracting the rotation. The wedge-square vector contracts to zero against the full two-form in five dimensions. The rotation vector itself vanishes on its axis, including against any count-two correction of the form. The remaining terms in $Q(\iota_X F)$ are $\iota_X\mathcal L_X F-\mathcal L_X\iota_X F$ divided by two, giving (5) by Cartan's identity. The projected square on $\alpha$ is zero by rotation covariance. This argument uses the full form before truncating the wedge term. Replacing it by its count-zero part in $\iota_X F$ on the left changes the first identity only in exterior count at least three.

On the section $y=0$ put $h_z=H_y(z,0)$ for this calculation only. With $q=L^2/(2U)$, (5) determines $Qa$ by differentiating the even part in $q$, and $-Qb$ by the coefficient of $L$ after separating the odd part. The omitted function independent of $q,L$ cannot affect either. This comparison may first use real nonzero $\beta$ and the free axis coordinate, and then the resulting polynomial identities in $q,U$ hold coefficientwise. The right side before spatial differentiation is
$$
 \begin{aligned}
 X^z\,XR+(XL)X^y
  &=(a-L b_q)(-A_z+L b_z+C(z,0))+(L B_y+U b_z)b,\\
 2q B_y&=C(z,0)-A_z-h_z b ,
 \end{aligned}
$$
where $B_y$ in this display holds $R$ fixed. The even curvature correction is $U b_z(b+2q b_q)$ and the odd coefficient has no curvature dependence. After discarding the torus letter the resulting count-one increment of the scalar differential is therefore
$$
   Qa=Q_0a+U\partial_q\!\left(b_z(b+2q b_q)\right),\qquad
   Qb=Q_0b ,
 \tag{6}
$$
with $Q_0$ the undeformed scalar action. In particular the vector bracket in (6) is independent of higher powers of $U$. These claims concern the leading exterior increment alone.

## The two translation quotients at nonzero curvature

Return to the notation of [the translation calculation](pairs.md), so $x,y$ again denote the two translation letters. Write the exterior-count-one increment as $Q=\sum_{i\ge0}U^i Q_i$ on the scalar coefficients, projecting out the torus. Its square on invariant cochains vanishes by taking the count-two increment of the square of the full horizontal differential. Use $Q'$ for its translation-free part on ordinary letters, and $Z,W$ for minus the coefficients of $x,y$ as in the translation calculation. Write $r=D_{2,0}$. Equations (3)–(6) give
$$
 \begin{aligned}
  Q f&=Q_0 f-2Ur,& Q l&=Q_0 l-6U D_{3,0},\\
  W A_{i,j}&=W_0 A_{i,j}+U(i+1)(j+1)D_{i+1,j+1}.
 \end{aligned}
$$
The other $W$ values and all $Z$ values are unchanged. Indeed the terms of positive $U$ order in the potential variation have no translation input, since the $A_{0,0},D_{0,0}$ lifts are constant vector fields. For a $Y_{p,j}$ output, terms of order $U^i$ have total form second index $j-2i$ or $j-2i+1$ for a vector of type $A$ or $D$, respectively, by the weights. Thus at $j=1$ only $i=1$ and a $D$ input without form factors can enter. The two low coefficients follow from the $U$ term in (4) at $H=0$.

Keep the same normalized words (1) of the translation calculation. Both quotients remain comparisons by filtering by radial level, with the old proof at each preserving step. Rule (4) there is unchanged. In rule (5) use the new $W,Q'$ in place of $W_0,D'$. The extra term $-U x F_{p+1}rG$ from the differentiated pole has no $y,l$, and is discarded since $G$ is free of $l$. For the direct action replace (6) there by
$$
 \begin{aligned}
 Q(xy F_pG)
   &=\mathcal N\!\left(xyF_p
       \left(Q'G+\tfrac32(p+1)vfG\right)+2pUxyF_{p+1}rG\right),\\
 Q(x F_1 lG)
   &=\mathcal N\!\left(-xF_1(lQ'G+2UrZG)
                   +xyF_1(lW-2tZ)G\right).
 \end{aligned}                                                     \tag{7}
$$
Here $\mathcal N$ includes both substitutions and the discarded terms of the quotient. For the second line the extra pole term gives $-2UxF_1 Z(rG)$ after rule (4), and $Zr=3D_{3,0}$ cancels the new term from $Ql$. At fixed radial level every substitution decreases the pole. Terms of positive $U$ order decrease radial level, so the full procedure is finite.

## Coupled ranks

Apply (7) to the [count-six inputs](physical.md#dimension-bound-for-the-physical-coefficient). For $T=7,9$ keep all radial levels. At $T=11$ use the quotient by level zero. Indeed the final output is an ordinary count-seven class at level zero, so every level-zero input there contributes only an ordinary boundary. In each case levels $m\ge4$ have zero normalized count-six cochains by the first-index bound. We retain the same adjacent levels for the differentials. The [calculation](test_rotation.log) gives the following modular lower bounds.

|$T$|Incoming space|Middle|Target|Incoming rank|Outgoing rank|Upper bound|
|---:|---:|---:|---:|---:|---:|---:|
|7|36633|50876|38432|$24500+546$|$25369+451$|10|
|9|146314|255955|254497|$105602+1625$|$146856+1872$|0|
|11|51821|92089|89462|$37519+1116$|$52171+1273$|10|

These are genuine reductions of the count-six bound for (2) of the physical calculation. Process increasing $\epsilon$ order, retaining all radial levels together. The leading input at each order is a cocycle for the count-one increment (7) in the corresponding radial complex. If exact, subtract the full differential of the primitive at that order times $e_3$. This changes only later orders, higher exterior counts or the final level zero. The count-six cohomology bound thus replaces the separated-level sum at each order. The total bound is $10+0+10=20$, and for the relative image only the last $10$ remain.

Run `bash test_rotation.sh` for [the replay](test_rotation.sh). The [additional coefficient generator](rotation.hpp) evaluates (4), (6), (7) directly. The [rank code](transfer.hpp) takes the number of extra radial levels as its last optional argument. Level zero of the computed range uses the given initial $h$, and each additional level subtracts four from $h$. The reported level index is signed form count minus one hundred times the radial level relative to the initial one. This implements descending radial order, followed by the [previous filtration](ranks.md#rank-computation-and-checks). The signed interval contains every word in these runs. The upper cutoff on the exterior second-index sum can still be used: that sum never decreases under any of the substitutions. In (6) it increases by one in the curvature term, and replacing $Y$ adds a nonnegative exterior second index. All arithmetic uses the same prime $251$, including the $y$ and $q$ divisions in (4).
