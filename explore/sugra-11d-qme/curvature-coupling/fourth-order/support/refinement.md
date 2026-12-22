# Removing the last possible extra class

Continue the [kernel calculation](seed.md). The length-increasing differential on the puncture can **lower** the sheaf degree by one. The relevant component is insertion of the curvature in a shear cochain. It gives
$$
 H^{12}(K)=0,\qquad
 H^{12}(B)_{25}\xrightarrow{\ D_1\cdots D_{10}\ }H^{12}(S)_{35}
 \quad\text{an isomorphism}.
$$
Consequently at fourth order a $q_+$-closed seed of a product representative requires **no extra column**. Its class in $B$ is independent of the closed preimage chosen. This statement determines the comparison of two obstruction spaces. It leaves the value of the physical cocycle in either space to be computed.

## A filtered model for the puncture

Use the affine variety of pairs $(f,\lambda)$ with $\lambda$ in the dual space and $\langle\lambda,f\rangle=1$. The fibers over $f\ne0$ are affine spaces of dimension nine. In the ordinary polynomial complex adjoin $\lambda$ and its differential $z$, with
$$
 Q\lambda=z,\qquad Qz=0,\qquad
 \langle\lambda,f\rangle=1,\qquad
 \langle z,f\rangle+\langle\lambda,Qf\rangle=0 .
$$
The degrees of $\lambda,z$ are $-1,0$, their weights one, and their parities even and odd. Give $z$ insertion $\iota_A z=A\cdot\lambda$. In horizontal variables $z_h=z-\omega\cdot\lambda$ the last relation is
$\langle z_h,f\rangle=-\langle\lambda,Q_h f\rangle$,
where $Q_h f$ sets the linear ghost to zero. Therefore the independent vertical forms are the nine components of
$$
 \alpha=z_h+\lambda\langle\lambda,Q_h f\rangle,\qquad
 \langle\alpha,f\rangle=0.
$$
Take invariants in these horizontal variables as in the [basic calculation](horizontal.md). Filter by positive length. The differential preserving length is the fixed-length jet differential plus the fiber de Rham differential. Indeed $Q_h f=-\tau^aF_{1,a}$ has one positive slot, and $Qz_h|_{\omega=0}=-\Omega\cdot\lambda$ also has one.

Here is a filtered comparison with the cone used in [the preceding calculation](seed.md#the-image-and-the-kernel). In the auxiliary factor substitute
$$
 \xi=t\lambda,\qquad \theta=dt\,\lambda+t z
$$
with $t$ an even degree-zero variable. The twisting exponential has exponent $t$. The substituted differential is $Q+dt(\partial_t+1)$. Take $I$ zero on terms without $dt$, and $I(dt\,t^l)=(-1)^l l!$ with $dt$ first. Then $IL+QI=e$ by the one-coordinate identity. The map $(p,v)\mapsto p+I(v|)$ from the cone is a chain map respecting basic cochains. In particular substitution takes the horizontal $\eta$ to $dt\,\lambda+t z_h$. This shows it is filtered.

At fixed positive length this comparison is a quasi-isomorphism. Before invariants both sides are complexes over the polynomial ring in $f$. On each coordinate chart the auxiliary complex is acyclic by its top Laurent comparison. The fiber forms have just their constants by the ordinary affine-space contraction. The map on these polynomial terms is the identity. To pass to global cochains, the cone at fixed length computes the punctured Čech complex by [the augmented map](README.md#an-equivariant-complex-for-the-support-map). Its restriction to the Čech resolution for that same cover is a quasi-isomorphism by the double Čech contraction on each intersection. On the affine incidence variety the ten coordinate opens already cover the whole space. Thus the same restriction is a quasi-isomorphism there by affine descent. The cone comparison before taking invariants follows. The comparison map itself is equivariant on rational spaces, so it remains a comparison on invariants.

## The term lowering sheaf degree

At fixed positive length filter by fiber form degree. The first calculation is the jet cohomology sheaf pulled back to the incidence variety. This uses flatness of the affine-space bundle and the fixed-length [orbit calculation](../STRONG.md#localization-below-the-diagonal). The fiber de Rham resolution then computes its sheaf cohomology. More explicitly it is a resolution locally on each trivializing open by affine-space contraction. Its terms are acyclic for global sections since the bundle projection is affine and the total space is affine. Hence the form-degree filtration realizes the sheaf page in [the endpoint calculation](../endpoint.md#computing-the-missing-dimensions).

At the first length increase the part lowering form degree acts only on $\alpha$. Its value is
$$
 -\Omega\cdot\lambda+\lambda\langle\lambda,Q_h^2 f\rangle
 =-\Omega\cdot\lambda+\lambda\langle\Omega\cdot\lambda,f\rangle .
$$
Here $Q_h^2 f=-\Omega\cdot f$ by the horizontal Cartan identity, equivalently by differentiating the horizontal projection of $Qf$. Terms differentiating $\lambda$ in $\lambda\langle\lambda,Q_h f\rangle$ either contain a form or have two positive letters. The displayed correction is exactly the projection to the tangent space of the fiber. On the surviving orbit representatives $\Omega$ stabilizes $f$. Indeed there are only the planar linear block from $\tau X_2$ and the normal and shear blocks from $*(f\wedge F_1)$ in the [fixed-length evaluation](../STRONG.md#localization-below-the-diagonal). Thus the operation is contraction by $-\Omega\cdot\lambda$. This computes the action on the jet cohomology sheaf by multiplication by the represented curvature components followed by contraction. At fixed length the jet differential is a derivation, and the orbit representatives compute the components by restriction. Equivalently the length-zero and length-one pieces of the differential anticommute on basic cochains. In the fiber filtration this gives a filtered chain map of filtration shift $-1$. The term just computed gives its map on the sheaf page and hence on the associated graded of the survivors.

Here is the identification of this operation with shear contraction. At the chosen form $f=dp\wedge dq$ let $P,N$ be the two and three covector blocks, $U=\operatorname{Hom}(N,P)$ the shear space and $\lambda_0$ the dual plane bivector. The stabilizer has Levi part $SL(P)\times SL(N)$ and abelian radical $U$. Invariant sections over the orbit are stabilizer-invariant sections on this fiber. The map
$$
 U\longrightarrow\{\lambda:\langle\lambda,f\rangle=1\},
 \qquad u\longmapsto\exp(u)\lambda_0
$$
is an equivariant retract up to polynomial homotopy. Indeed the mixed bivector block changes by the linear isomorphism $u\mapsto u\cdot\lambda_0$ in that block, and the normal bivector block on this orbit is quadratic in $u$. Subtract that quadratic graph from the normal block. The remaining three coordinates are unchanged by shears because a pure normal bivector is fixed by them. Scaling these three residual coordinates to zero is equivariant and the polynomial de Rham homotopy integrates in the scaling parameter. The same reduction works with the jet cohomology sheaf as coefficient since its fiber is constant on this affine fiber, with the given stabilizer action.

Restricting invariant forms to $U$ and evaluating at its identity gives the ordinary shear cochain complex with Levi invariance. At $\lambda_0$ the Levi part of the curvature fixes the bivector. The shear part is the projection of $*(f\wedge F_1)$ to $U$. The planar block contributes no shear. Thus the operation is insertion of the shear coordinate, up to the overall choice of Lie action sign.

## Trace extension detects the insertion

Write $Y$ for the shear block of $*(f\wedge F_1)$ and $M$ for its traceless normal block. Let $\epsilon$ be the exterior shear coordinate. In the frame of [the trace calculation](../../third-order/uniqueness/weight25/) the shear action sends the normal block to a shear by multiplication. Up to overall signs the operators in these variables are
$$
 d=(\epsilon M)\cdot\partial_Y,\qquad
 I=Y\cdot\partial_\epsilon .
$$
The planar factor is a spectator since shear corrections there are exact on the orbit sheaf. The possible extra source and the target are
$$
 (n,r,u,c,a')=(3,9,5,4,4)\longrightarrow (3,9,6,4,3).
$$
Both use the same planar component of highest weight seven. The trace extension allows the matrix $M$ to be arbitrary, with $t_0=\operatorname{tr} M$. A direct anticommutator gives
$$
 dI+Id=(YM)\cdot\partial_Y+(\epsilon M)\cdot\partial_\epsilon
       =\frac{u+a'}3 t_0
$$
on $SL(N)$-invariants. Indeed the traceless part of $M$ acting on the two right indices is an infinitesimal special-linear action, and its commutator with $M$ itself vanishes. Thus when $t_0=0$ the insertion takes cycles to cycles.

For clarity the multiplicities of the highest weight seven in the **traceful** shear cohomology are
$$
 \begin{array}{c|rrrrr}
 (u,c,a')&(5,4,4)&(5,3,4)&(4,4,5)&(6,4,3)&(6,3,3)\\ \hline
 \text{multiplicity}&1&0&0&0&0 .
 \end{array}
$$
These are the full branching numbers with complementary degree $6-a'$. Hence a generator $x$ at the source before trace removal maps to a generator after trace removal, by the exact sequence for multiplication by $t_0$. The insertion on its restriction has connecting image
$$
 [dIx/t_0]=3[x]\ne0 .
$$
This proves rank one on the indicated entries of the sheaf page. The factor three comes from $(5+4)/3$ and is unchanged in magnitude by either convention for shear signs.

## Checking the higher sheaf differentials

The extra source at length twelve and the proposed target at length thirteen are in shifted degree $-1$. There is no higher outgoing sheaf differential from either because shifted degree zero has only sheaf degree zero. The degree $-2$ rows from [the replay](kernel.py) are
$$
 \begin{array}{c|l}
 m&(n,r,u,c,a')\\ \hline
 12&(6,12,0,6,0),\ (3,8,7,2,5),\ (4,8,6,2,6)\\
 13&(7,12,0,6,0),\ (3,8,8,2,4),\ (4,8,7,2,5),\ (5,8,6,2,6).
 \end{array}
$$
Thus the only possible incoming maps are $d_4$ from the first entry at length twelve and $d_3$ from the first entry at length thirteen, respectively.

If the source is killed, the earlier dimension bound already gives $H^{12}(K)=0$. Otherwise the first $d_4$ vanishes. Its entire domain survives, since shifted degree $-1$ at length twelve has only sheaf degrees zero and four. The first length differential on these surviving sections surjects onto the first degree-$-2$ entry at length thirteen. Indeed the [planar restriction on the cone](seed.md#the-small-sheaf-calculation) evaluates the sheaf degree zero component there as well. The normal degree is six with two spectators, the square of the cubic trace and the cube of the quadratic trace. The balanced planar map from length six to seven has rank three with target dimension three. Hence all degree-zero sections in question at length thirteen are realized by actual cocycles. Their outgoing $d_3$ is zero. The target of insertion therefore survives as well.

The insertion gives a nonzero sheaf-degree-three component of the length differential on a class of sheaf degree four. That image has zero degree-zero component. The [previous rank-one bound](seed.md#the-small-sheaf-calculation) for the same arrow was detected in degree zero, so the two ranks add. In this case the kernel space $K^{12}$ has dimension three, its outgoing rank is at least two and its incoming rank is one. In the other case these numbers are two, at least one, and one. In both cases $H^{12}(K)=0$, proving the claim.

[Exact branching and degree checks](kernel.py) · [Output](kernel.log)
