# The nonlinear scalar differential on the mixed orbit

Use the [mixed scalar letters](mixed-four.md#the-letters-before-fixing-a-cubic) and retain the rotation curvature $\gamma$. The following formulas give the full part $\partial_0$ of the classical differential increasing exterior count by one. They include the Hessian, the constant $dz\wedge dt$ coefficient and all higher potential coefficients. The anchor here means the derivation on these commuting coefficients belonging to one exterior generator. The formulas are on **regular** coordinates and then act on the supported row by the Laurent derivative rule.

## The Hamiltonian calculation

Write
$$
 q=((x^1)^2+(x^2)^2)/2,\qquad
 Z=zy+H(y,t),\qquad R=q+Z,\qquad
 F=dz\wedge dR+\gamma\,dy\wedge dt,
$$
where $H=ft+\sum_{n\ge2} H_n$ with $H_n$ homogeneous of degree $n$. Use
$\{Z,W\}=Z_yW_t-Z_tW_y$ at fixed $z$. The form $F\wedge F/2$ gives just the rotation in $x$. Take rotation-invariant divergence-free vector fields $X$ tangent to this family with variation
$$
                      \mathcal L_X F=dz\wedge dK ,
$$
where $K$ is a binary potential omitting the constant and $y$ terms. We keep $\gamma$ fixed.

For the nonangular components in $z,R,y,t$ use the polynomial Hamiltonian
$$
       \mathcal H=G(z,R)+\gamma W(z,y,t),\qquad
       \iota_X F=d\mathcal H-K\,dz .
$$
Then
$$
 Xz=G_R,\qquad XR=K-G_z-\gamma W_z,\qquad
 Xy=W_t,\qquad Xt=-W_y.                                          \tag{1}
$$
At $q=0$ tangency in the radial coordinate requires $Xq=0$. This gives the scalar formula
$$
       K=\left.\partial_z\right|_{y,t}G(z,Z)+\{Z,W\}+\gamma W_z .
                                                                        \tag{2}
$$
Here the first derivative differentiates both arguments after substitution. Conversely (2) makes $Xq=XR-yXz-Z_yXy-Z_tXt$ divisible by $q$. The radial components $Xx^i=x^i(Xq)/(2q)$ are polynomial. The volume in $z,R,y,t$ and the angular coordinate is constant since replacing $q$ by $R$ has Jacobian one. The divergence in (1) is zero by commutation of the mixed derivatives and $K_R=0$.

For completeness, Cartan's identity gives $d(\iota_XF+K\,dz)=0$, hence a polynomial Hamiltonian by Euler contraction in the original variables. It may be averaged over the rotations. At fixed $z,R$ its two remaining derivatives are $-\gamma Xt,\gamma Xy$. Therefore it has the form $G+\gamma W$ with $W$ initially allowed to depend on $R$. No inverse power of $\gamma$ is required. In the general case restriction of $W$ to $R=Z$ gives the same right side of (2), since the two derivatives of this argument in the binary bracket cancel and the $z$ derivative of $Z$ is $y$.

To justify making this restriction also on the vector letters, use $q\,d\theta=(x^1dx^2-x^2dx^1)/2$ and $\Omega=dz\wedge dR\wedge dy\wedge dt$. With the corresponding orientation the volume is $\Omega\wedge d\theta$. If the Hamiltonian changes by $\gamma(R-Z)U$ and $K$ is fixed, the nonangular difference satisfies
$$
 \gamma\,\iota_{\Delta X}\Omega=d(\gamma qU)\wedge F,\qquad
 \iota_{\Delta X}(\Omega\wedge d\theta)=F\wedge d(qU\,d\theta).
$$
The first identity uses $F\wedge F/2=\gamma\Omega$. The cancellation is a polynomial identity, and the last primitive is regular even at $q=0$. This is exactly the eliminated wedge image. Pure angular vectors are in the same image: for an angular coefficient $L(z,R,y,t)$ take the primitive $(\int^y L(z,R,v,t)\,dv)dt$, adjusting the sign for the position of the angular coordinate. Conversely an invariant polynomial one-form is a base one-form in $z,R,y,t$ plus $qU\,d\theta$. The base part of its wedge action is purely angular. Thus these are all the invariant wedge changes. In particular the following substitution is allowed:
$$
          W\longmapsto W-C(z,Z),\qquad
          G\longmapsto G+\gamma C(z,R).                         \tag{3}
$$
It changes $\mathcal H$ by a multiple of $\gamma(R-Z)$. All identities extend by weight to Taylor series.

## Normalization and the binary anchor

Use the following generators, in the normalization of the [adjoint representatives](../../curvature-coupling/fourth-order/pencils/TWO-MIXED.md#linear-homology). In the third row the second input is the value at $t=0$.
$$
\begin{array}{c|cc}
  &G&W(z,y,0)\\\hline
 V_{p-2},\ p\ge2 & -z^p/p &0\\
 H_{p,r-1},\ r\ge1,\ p+2r\ge4 & z^p R^r/r &0\\
 T_{j,l},\ j,l\ge0 &0&-\dfrac{j!\,l!}{(l+j+1)!}\,z^j y^{l+j+1}
\end{array}                                                       \tag{4}
$$
Here $V_0=\partial_y$ and $T_{0,0}=\partial_t$ at the base. Retain $G=zR$ temporarily for the torus, with zero value of $W$ at $t=0$.

For $W=\sum_{j\ge0}z^j W_j$ and $A=\partial_z|_{y,t}G(z,Z)$, take successively for $j\ge1$ in **decreasing** order
$$
 \partial_t W_{j-1}=-[z^j]A-\{H,W_j\}-(j+1)\gamma W_{j+1}.
$$
The constants of integration are those in (4). All positive $z$ powers of (2) disappear. The provisional output is
$$
                   [z^0]A+\{H,W_0\}+\gamma W_1 .
$$
If its constant and $y$ coefficients are $c_0,c_y$, replace $G$ by $G-c_0z-c_yR$. These two Hamiltonians have outputs $1,y$ and do not change the recursion. The normalized result is $K$. On coefficients use the anchor $-\delta_K$, where $\delta_K H=K$, $\delta_K\gamma=0$.

The recursion exhausts the choices up to (3). At $t=0$ write $Z_0=zy+H(y,0)$. At highest remaining power $z^j$, a term $z^jy^m$ with $m\le j$ is removed by subtracting $z^{j-m}Z_0^m$ in (3). The terms with $m>j$ are precisely the third row of (4). Descending in $j$ gives a unique decomposition since the highest monomials of the subtracted polynomials are distinct. The remaining $G$ is read in the first two rows, the torus and the two endpoint directions, ignoring constants. At $H=\gamma=0$ the third row has $Xt=j!l!\,z^jy^{l+j}/(l+j)!$, whose [radial projection](../../curvature-coupling/fourth-order/pencils/BRACKETS.md#bracket-computation) is $q^j y^l$. The first two rows give the stated plane Hamiltonians. Their last components have no extra pure-$t$ class, since they are odd in $t$ at the base whereas the surviving pure-$t$ vector coefficients are independent of $t$. Thus the change of vector coordinates is invertible at the adjoint complex.

For example before deleting the two endpoint terms in $K$ one gets
$$
\begin{array}{c|l}
   &K\\\hline
 V_0&H_y\\
 T_{0,l}&y^l H_t\\
 H_{0,1}&yH-y^2H_y+2ytH_t\\
 V_1&\gamma t-\{H,\int_0^t H_y(y,v)\,dv\}\\
 G=zR&H-2yH_y+2tH_t .
\end{array}
$$
For $T_{1,l}$ one has
$$
 W=-\frac{z y^{l+2}}{(l+1)(l+2)}
       -\frac{y^{l+1}}{l+1}\big(H(y,t)-H(y,0)\big).
$$
The subtraction of $H(y,0)$ is needed for the stated choice at $t=0$. At first order in $\gamma$ with $H=0$ the outputs on $V_1,H_{2,0},T_{1,0}$ are $\gamma t,-3\gamma yt,-\gamma y^2/2$, respectively. These are the [pole coefficients](mixed-one.md#the-two-vector-grades).

## The commutator

Work on spatial coordinates and the potential coefficients together. For row $i$ of the normalized generators write $\delta_i=\delta_{K_i}$. At fixed original $q$ the compensated vector is $X_i-\delta_i$. In the coordinates $z,R,y,t$ the $R$ component becomes $-(\mathcal H_i)_z$ since $\delta_i R=K_i$. The other spatial components are the Hamiltonian ones. In these coordinates let the coefficient derivatives hold $z,R,y,t$ fixed. For two Hamiltonians the spatial bracket is
$$
 (\mathcal H_i)_R(\mathcal H_j)_z-(\mathcal H_i)_z(\mathcal H_j)_R
 +\gamma(W_{i,t}W_{j,y}-W_{i,y}W_{j,t}).
$$
Consequently the commutator has
$$
\begin{aligned}
 G_{ij}&=G_{i,R}G_{j,z}-G_{i,z}G_{j,R}-\delta_i G_j+\delta_j G_i,\\
 \widetilde W_{ij}&=W_{i,t}W_{j,y}-W_{i,y}W_{j,t}
        +G_{i,R}W_{j,z}-G_{j,R}W_{i,z}-\delta_i W_j+\delta_j W_i,\\
 W_{ij}&=\left.\widetilde W_{ij}\right|_{R=Z},\\
 K_{ij}&=\delta_j K_i-\delta_i K_j .
\end{aligned}                                                     \tag{5}
$$
The two mixed terms come from differentiating $W$ in the plane direction $z$. At this stage $\widetilde W_{ij}$ can depend on $R$. Passing to $W_{ij}$ discards a Hamiltonian $\gamma(R-Z)U$ with $U$ polynomial, exactly the regular wedge change above. This does not change $K_{ij}$. The compensated vector is tangent at $R=Z$, so (2) holds for (5). The coefficient action is the commutator of the two negative anchors.

For bracket **coefficients** in (4), keep every spatial term in (5), using the already normalized $G_i,G_j$ there. The variations $\delta_i G_j$ have only endpoint terms and $\delta_i W_j$ at $t=0$ is zero. Use (3) on $W_{ij}(z,y,0)$ in decreasing $z$ order. Add the corresponding $\gamma C(z,R)$ to $G_{ij}$. Read the coefficients of (4) on the two polynomials. Omit the torus component in the horizontal differential. The discarded endpoint derivatives matter to the identity of the full Hamiltonians in (5). They can be omitted only for extracting the coefficients on the displayed basis.

For example at $H=\gamma=0$ the pair $H_{0,1},T_{1,0}$ has Hamiltonian inputs $G_i=R^2/2$, $W_i=-y^2t$, $G_j=0$, $W_j=-zy^2/2$. The binary term at $t=0$ is $zy^3$ and the mixed term is $-Ry^2/2$. At $R=zy$ their sum is $zy^3/2$, the coefficient $-3$ of $T_{1,1}$.

## Identification with the horizontal differential

Here are details ensuring that the computation gives the transferred differential on the whole mixed frame, including the cubic zero locus.

In the [horizontal pair comparison](mixed-four.md#the-letters-before-fixing-a-cubic), take the scalar even representatives to be the displayed family. The part of an even coordinate differential linear in the remaining vector ghosts is obtained by differentiating this family. An eliminated even coordinate and its differential impose tangency. An eliminated vector coordinate and its differential impose a choice of representative modulo the wedge image. Indeed their linear blocks are the injective normal wedge blocks or the ordinary adjoint pairs. The corresponding wedge changes can be chosen rotation invariant by averaging. On the entire family those changes preserve $F$, by the invariant primitive calculation above. Thus one can set the selected vector components to zero by these changes. The linear block at the base is invertible, and the same holds formally by successive correction. At fixed jet degree the substitutions in supported directions truncate on a Laurent coefficient. Corrections in positive jets are finite at fixed excess as in the cited comparison. The three translation components eliminated by the constant-form pairs are exactly the three tangency conditions there. The remaining linear tangency equations on the higher jets are just $\mathcal L_X F=dz\wedge dK$. Conversely (1) and (2) realize each normalized column by such a tangent vector. Rotation gives no action on the scalar coefficients.

One can take the coefficient of $zR$ in the normalized $G$ as the residual torus connection on these representatives. It vanishes on the wedge changes by (3) and its value on the torus row is one. It differs from another normalized connection by a horizontal linear functional. Such a functional extends to the original chart by the pair coordinates and torus weight splitting. Changing the splitting adds the infinitesimal torus action to the connection formula and leaves the basic calculation unchanged. Equivalently keep the torus row until after taking the bracket. The map from (4) to the surviving vector coordinates is homogeneous and invertible at the base, hence gives an invertible formal change as for the even coordinates. This proves the formula for the action on commuting coefficients.

For the differential of exterior coordinates one can avoid choosing a projection of any higher vector commutator in the eliminated directions. The horizontal square on even coefficients is the curvature action of the connected frame group. At two exterior letters its equation expresses the commutator of the anchors in the anchor columns, allowing also the torus column. The rotation acts trivially. The terms of higher exterior increment in the full differential do not contribute, by the [count congruence](mixed-four.md#which-increments-are-possible). Thus the quadratic ghost coefficients are forced whenever the columns including the torus are independent.

They are independent at the homogeneous pencil $H=P_3,\gamma=0$ for every noncube. In degree two the two translation columns are the independent derivatives of $P_3$. In degree three the shear has column $y(P_3)_t$. At the highest $t$ power present in the cubic this column is zero, whereas the torus column has nonzero weight there, one of $-5,-1,3,7$. The shear is nonzero. In all higher weights use [exactness on vectors](mixed-simple.md#exactness-on-vectors). A zero column combination would give a preserving vector. Its plane Hamiltonian has to be constant, and the remaining Hamiltonians with $G=0$ are functions of $z,Z$ by the [binary column reduction](singular-transition.md#the-binary-gauge-action). Their normalized value at $t=0$ has no allowed part in (4). This gives independence in every finite weight block.

Consequently the expression of a commutator is unique over the generic cubic and persists to each successive order in the other variables. More explicitly, in a putative relation take the lowest degree in the other potential coefficients and $\gamma$. The resulting polynomial relation is between the homogeneous columns over the cubic ring. It vanishes on the dense set of noncubes and therefore identically. Repeat at each degree, working at finite spatial weight for the homogeneous columns. This argument compares **regular** structure coefficients before passing to Laurent support. Injectivity of multiplication by an arbitrary nonzero polynomial on supported coefficients is unnecessary. Equation (5) gives one such expression and therefore the actual coefficients in the horizontal differential, even at a pure cube. In the cochain convention the coefficient on an ordered pair of ghosts in the differential of an exterior coordinate is minus the corresponding bracket coefficient. This completes the determination of $\partial_0$.

## Polynomial replay

Run `python3 -IB mixed-anchor.py | cmp - mixed-anchor.log` with SymPy. The [replay](mixed-anchor.log) compares 1540 brackets at $H=\gamma=0$ to the adjoint calculation. It also uses an asymmetric quartic potential with all four supported coefficients nonzero and indeterminate $\gamma$. For 91 generator pairs it differentiates the recursion over the dual numbers in both directions, compares the resulting action with (5), then reconstructs it using only the projected spatial coefficients. In 58 pairs the plane and binary Hamiltonians have a nonzero mixed term. In 21 pairs the restriction to $R=Z$ removes a nonzero wedge term.
