# The mixed orbit with nondegenerate binary derivative

At order seven the [common supported lift](cone.md) has zero absolute obstruction on the following open of transverse rank two and map rank three. Write
$$
  q=((x^1)^2+(x^2)^2)/2,\qquad A=dz\wedge d(q+zy),
  \qquad P_3=a y^3+b y^2t+c yt^2+d t^3 .
$$
Here $P_3$ is the cubic of the second form jet on $\ker A$, defined below. The open is
$$
       I=c^2-3bd\ne0 ,
$$
equivalently $\partial_t P_3$ has rank two. This includes the [mixed incidence of a regular quadratic pencil](nearby.md#the-incidence-at-nonzero-first-jet). No restriction is placed on higher Taylor coefficients. The result includes the gluing across $d=0$.

## Intrinsic cubic and choice of frame

Use the [mixed orbit](../../curvature-coupling/fourth-order/pencils/TWO-MIXED.md#the-orbit) of dimension fifteen. At $F_0=0$ the second jet $F_2$ need only be considered where $A\wedge F_2=0$. A nonzero component of this wedge contracts by its cubic vector slot on the complement, by the [off-integrable argument](nearby.md#a-larger-support-on-an-invariant-chart). The same argument with the next vector slot permits imposing $A\wedge F_3+F_2\wedge F_2/2=0$. In relative cochains the corresponding vector slots are horizontal for linear insertions. Equivalently apply the contraction before the invariant Cartan comparison, filtered by Cartan degree. On the orbit chart one can split off the independent normal equations directly as below. The comparisons on the whole [cone](cone.md#the-complex-of-equations) follow by filtering by the three weights.

Write $d_h$ for spatial differentiation in $x^1,x^2,y,t$ and $\theta=d_h(q+zy)$. By the [horizontal division](adjacent.md#the-lowest-weighted-form), at homogeneous order $j$ the horizontal part of a closed form killed by $A\wedge$ is $\theta\wedge d_h u_j$. This uses the three regular entries $x^1,x^2,z$ and exactness through exterior degree two. Remove that part by the Lie derivative of $A$ with a divergence-free field of order $j$ and prescribed $z$ component. An ambiguity in the component is a function of $z,q+zy$. Indeed after inverting $z$ the horizontal differential of this component is proportional to $\theta$, and setting $y=0$ excludes negative powers of $z$. At $j=2$ the residual form is $dz\wedge dP$ with $P$ homogeneous cubic. Its restriction $P_3=P|_{x=z=0}$ is independent of the choice. The variation of $q+zy$ on the plane $x=z=0$ is $y$ times the $z$ component, zero for the stated ambiguity. In particular the evaluation of $F_2$ on $\partial_z,\partial_t$ at that plane is $\partial_t P_3$, since any quadratic vector variation has zero such evaluation.

The stabilizer of $A$ preserves the $dz$ line, the plane $\ker A$ and the distinguished $t$ line in this plane. The cubic transforms by its binary change of variables and the scale of $dz$. In particular the determinant-one torus of weights $(1,4,-4,-2)$ on $(x^i,y,t,z)$ gives weights $(10,2,-6,-14)$ to $(a,b,c,d)$. The shear $S=y\partial_t$ acts by
$$
       S(a,b,c,d)=(b,2c,3d,0),\qquad
       S I=0,\qquad S(bc-9ad)=2I .
$$
The invariant $I$ has torus weight $-12$. Normalize
$$
                    I=1,\qquad bc-9ad=0 .                      \tag{1}
$$
The shear translates $(bc-9ad)/(2I)$, and the torus normalization uses a twelfth root. Thus (1) is a single affine parameter space modulo a finite action. In particular there is no choice of one of the roots of $\partial_t P_3$ in the frame. The remaining reductive frame group has identity component the rotations $SO_2$ of $x$ and the finite components from the normalization and the simultaneous reflection of $x^1,t$. The other six shears give the affine frame fibres in the [moving-frame comparison](../mixed-support.md#a-moving-frame-for-absolute-cochains). The orbit frame and (1) eliminate seventeen tangent directions with their differential partners. The finite cover is handled by invariants, exact in characteristic zero.

## The homogeneous family has no vector homology

Take the family
$$
              F_*=dz\wedge dR,\qquad R=q+zy+P_3 .
$$
Use spatial weights $(3,2,2,4)$ in the order $(x^i,y,t,z)$. The weights of $R,F_*$ are $6,10$. The horizontal derivatives $x^1,x^2,z+(P_3)_y,(P_3)_t$ form a regular sequence. For any homogeneous divergence-free vector preserving $F_*$, its two components $u=Xz,v=XR$ are polynomials in $z,R$ satisfying $u_z+v_R=0$. This follows by iterating the horizontal division of $d_h u$ by $d_hR$ in decreasing weight, as in the [weighted adjoint calculation](adjacent.md#the-two-horizontal-gaussian-calculations).

Choose a projective root of $(P_3)_t$ at which $(P_3)_y$ is nonzero. Such a root exists. If both simple roots also annulled $(P_3)_y$, the two binary quadratics would be proportional. Then $P_3$ would be a cube of a linear form up to scale, contradicting $I\ne0$. At $z\ne0$ scale the root by a constant times $\sqrt z$ to obtain a stationary point of $zy+P_3$. Its two-dimensional Hessian is nondegenerate. Along the radial vector the derivative of the gradient is $2(-z,0)$ by homogeneity, and in a transverse direction the derivative of $(P_3)_t$ is nonzero by simplicity. Its determinant is a nonzero multiple of $z$. Thus including $q$ gives four Morse variables and leading volume density a nonzero constant times $z^{-1/2}$.

Write $R_c$ for the critical value, a constant times $z^{3/2}$, and set $r=R-R_c$. In the variables $z,r$ let $u=\sum u_n(z)r^n$, $v-R_c'u=\sum v_n(z)r^n$. The coefficients of $u$ have no negative powers of $\sqrt z$. The planar divergence is unchanged. Apply the formal Gaussian integration by parts in the four Morse variables. Its moments at parameter $s$ obey $\langle r^n\rangle=(n+1)!s^{-n}$. First $v_0=0$ by the coefficient of $s$. If $n$ is the first index of a nonzero $u_n$, all $v_j$ through $j=n$ vanish by planar divergence. The coefficient of $s^{-n}$ then uses only the leading density. The two equations are
$$
        u_n'-\frac{u_n}{2z}+(n+2)v_{n+1}=0,
        \qquad u_n'+(n+1)v_{n+1}=0 .
$$
They imply $2z u_n'+(n+1)u_n=0$, impossible for this polynomial. Thus $u=v=0$. The horizontal closed three-form obtained by contracting the vector with horizontal volume is killed by $d_h R$. Regular-sequence division through degree three and the same decreasing-weight induction write it as $d_hR\wedge d_h\lambda$. This is precisely a vector from wedging $F_*$ with a closed two-form. The calculation holds on every fibre of (1), regardless of the discriminant of the full cubic.

## Keeping all jets and the three passive poles

Here are the details ensuring the homogeneous argument computes the supported comparison over the affine parameters. Use the effective weight
$$
          \text{spatial weight}-3\,\text{ordinary degree},
$$
subtracting half the volume weight, seven, in the spatial weight of form slots. Thus a form slot has effective weight its raw spatial weight minus ten. The differential changes the effective weight by $-3$. The two terms of $F_*$ both have weight zero. A class of degree $D$ and principal weight $5T$ has effective weight $7T-3D$, by compensating the spatial scaling by a determinant-one frame.

The following choices allow the remaining unsupported variables to be polynomial at fixed effective weight.

* For the second jet first remove its horizontal gauge part $\theta\wedge d_h u_2$. Use a homogeneous complement to the functions of $z,q+zy$ in $u_2$, lifting each component to a divergence-free quadratic vector. This is an ordinary affine choice of coordinates, also before passing to cohomology. At $F_0=0,F_1=A$ use the formal volume-preserving exponential of the chosen vector and include its Maurer term on the odd field. On the second jet it translates by the Lie derivative of $A$. The linear projection to the horizontal gauge part is invertible on the complement. Thus the parameter and its differential give ordinary de Rham coordinates. All transformations of a given jet are polynomial there since the field has order two. In the supported directions the same inverse is obtained by the formal inverse with this linear block. Only finite powers of those directions act on a Laurent coefficient. The choices can be made equivariant for the remaining reductive frame group. The three zero-weight gauge parameters from quadratics in $y,t$ are removed by this step as well.
* Use support in the independent components of $A\wedge F_2$ and $A\wedge F_3+F_2\wedge F_2/2$. On the preceding slice the second jet modulo the first equations is divisible by $dz$, so the second set reduces to the independent components of $A\wedge F_3$. Split these supported directions by pairing the corresponding cubic and quartic vector slots with their actual differentials. The two diagonal blocks are the wedge maps, of ranks $58,122$. They are triangular in jet order when the lower support coordinates are set to zero. Modulo exterior variables the new equations give the same support radical by the invertible normal blocks. In particular this removes the negative-weight horizontal deviations of $F_2$ and the weight-zero deviations of $F_3$ outside the kernel. After these operations the second jet potentials containing an $x^i$ or $z$ have strictly positive effective weight. A horizontal part of $F_3$ in the kernel has raw weight at least $6+6$, by the division with $u_3$. The $dz$ part and every form jet of order at least four have raw weight at least twelve.
* For the other supported pairs start with [the orbit calculation](adjacent.md#support-and-elimination-of-pairs). The three translations detected by $A$ use the $dz\wedge dx^i,dz\wedge dy$ constant coefficients. The remaining two translations use the $yt,t^2$ coefficients of the first-jet potential. By differentiating $P_3$ with respect to $y,t$ their block is
  $$
          \begin{pmatrix}2b&2c\\ c&3d\end{pmatrix},
          \qquad \det=-2I .
  $$
  Use also the twenty-two quadratic-vector pairs with the independent first-jet normals. Their vector images have zero $z$ component since $A$ contains $dz$, so they do not use the quadratic gauge slots already removed. The six horizontal constant forms give the injective wedge map to six linear stabilizer fields. These fields do not move the two normalizations in (1), by the [linear-slot identity](adjacent.md#support-and-elimination-of-pairs) or by the six directions consisting of the rotation and five shears. In the relative frame retain the rotation connection. Pair the five other linear ghosts with the five corresponding horizontal constant forms. There is one unpaired horizontal linear ghost, along $z\partial_y$ at the base. Replace the last horizontal constant, the $dy\wedge dt$ coefficient, by the rotation curvature $\gamma$. Its linear derivative is invertible since wedging with $A$ gives rotation of $x$. These equations retain the lower-jet terms, including the product of $F_0$ and the second jet in the quadratic-vector equations.

There are $10+25$ initial supported coordinates before adding the second- and third-jet normals. Exactly $5+22+5=32$ are paired in the relative frame. Each added normal has its own pair. As in the [horizontal pair comparison](../odd/rank-three.md#the-supported-pairs-and-the-curvature-term) use the product of odd-over-even residues. The remaining three supported coordinates are the $dz\wedge dt$ constant, the $y^2$ first-jet coefficient and $\gamma$. Their ideal is stable on setting the pairs to zero. For clarity, retain the single unpaired linear ghost $\xi$ as in the [exterior correction calculation](adjacent.md#support-and-elimination-of-pairs). When $\xi=0$ and all three passive coordinates vanish, take $F_0=0,F_1=A$, with translation and horizontal linear ghosts zero. The differentiated normalizations do not see the quadratic vector variation of $A$ by the intrinsic cubic calculation. For arbitrary $\xi$ keep $F_0$ and the translations zero. The linear ghost is a multiple of $\xi$ in the stabilizer of $A$. Its square is zero. The quadratic-vector equations determine the normal deviation of $F_1$ as a multiple of $\xi$ by the same invertible normal block, retaining the bracket of the linear and quadratic vectors. Hence the first-jet and constant-form variations still vanish. The two differentiated frame normalizations solve for the torus and shear components of the linear ghost, also multiples of $\xi$. Their matrix is invertible modulo deviations, including after the higher normal equations have determined their own variables. Products of two multiples of $\xi$ vanish. Uniqueness in the formal inverse proves the claimed stability.

The three passive coordinates are independent in even linear homology. Use $dz\wedge dt$, $dz\wedge d(y^2)$ and $dy\wedge dt$ as variations of $F_*$. The last has wedge vector exactly a rotation, omitted from the horizontal equations, and detects $\gamma$. Removing the rotation connection from the linear complex leaves this additional even class. Indeed in the original linear pairs its differential is the independent curvature coordinate. The absence of odd linear cohomology follows from the vector calculation and the other pair removals.

Filter by the degree of deviations from $F_*$ outside the affine parameters, counting pole powers with negative sign. The preserving operator is the linear adjoint differential on the remaining variables, with the tangent directions of (1) omitted. Those directions split as even classes since varying the cubic alone gives form cycles and quadratic vector images have zero intrinsic cubic. The blocks at each spatial weight have constant ranks over (1). Exactness at the vector terms forces this by the rank sum on every fibre. Hence the finite blocks split over the affine parameter ring. The filtration is finite at fixed effective weight. Indeed the passive variables have effective weights $-4,-2,-6$, respectively, all remaining nonparameter forms have positive weights, and only finitely many exterior variables have nonpositive weight. The pair filtrations use finite pole order on each individual input as in the [polynomial fixed-frame calculation](three-chart.md#a-polynomial-fixed-frame-computation).

On this page there are only commuting form classes with the three passive pole factors. Each paired residue contributes zero to parity including its support shift. Thus all relative cohomology has **odd parity**, where parity counts exterior slots and support degrees. The page collapses since the differential is odd. Multiplication by $\gamma^2$ is surjective on relative cohomology. On this page increase the inverse power of $\gamma$ by two to take a preimage. The curvature is closed and the filtration is finite at each of the two weights, so lifting successively proves surjectivity. Finite frame invariants preserve these assertions.

## The absolute obstruction

On the connected rotation algebra the traces of powers two through five are
$$
         -2\gamma^2,\qquad 0,\qquad 2\gamma^4,\qquad 0 .
$$
Consequently in the [horizontal comparison](regular/radial.md#comparing-the-two-frame-complexes) the absolute complex is the relative one with $Qe_3=-2\gamma^2$, tensored with exterior generators of degrees five, seven and nine that can be chosen closed. For degree seven add $\gamma^2 e_3$ to its trace transgression. These statements apply also to the deformed differential of [the common lift](cone.md#the-complex-of-equations) through $\epsilon^2$. Use its connection and curvature before eliminating any pairs. The comparison follows by the finite $\epsilon$ filtration and the undeformed comparison. In particular one needs the parity computation only for the undeformed coefficients.

At order zero the complex with just $e_3$ adjoined has only **even parity**, by surjectivity of the curvature square and the odd relative parity. Its quotient by the relative complex also has only even parity. In absolute and quotient cochains split the three closed exterior generators by subsets. For a nonempty subset the quotient and absolute summands are identical. The parity on either cohomology is the cardinality of that subset modulo two. Parity for the actual classes equals ordinary degree minus principal weight modulo two, so $A,B,C$ of the cone have odd parity and $P$ has even parity.

On subsets of odd size the absolute obstruction thus vanishes. On subsets of even size the first input in the quotient is exact. Subtract a full deformed boundary using its primitive, then do the same for the second input, keeping the induced terms. The last equation now makes the projection of $P$ exact in the quotient. On the empty subset its kernel in cohomology is the relative image, zero at even parity. On every other subset projection is already an isomorphism. This proves zero for the restriction of the same supported absolute lift, hence by the support sequence a lift excluding the entire stated open. The argument makes no claim about a rank-one binary derivative.

## One supported lift on the entire first jet

Inside the closed common-factor locus of transverse rank at most two retain the map-rank-at-most-two locus, including zero. At map rank three retain the locus
$$
                       A\wedge F_2=0,\qquad I=0 .
$$
This union is closed. On the map-rank-three stratum the mixed orbit is the only possibility, the cubic is intrinsic on the indicated wedge locus, and the zero set of $I$ is invariant. Boundary points of smaller map rank are included.

Take the complement. The [two pieces of the integrable first jet](regular/overlap.md#returning-to-the-full-first-jet) remain disjoint there. Every singular three-space pencil has map rank at most two. Delete the common factors or delete the three-space pencils. The first restriction vanishes by [both tests on the invertible pencil](../origin/physical-pencil.md). On the second open the [cone lift](cone.md) is supported on the mixed stratum. Off $A\wedge F_2=0$ the cubic vector contraction applies. On the remaining part the preceding calculation kills its projection to the absolute group **with that support**. This gives zero on the second open by the support sequence. The intersection is acyclic by the quadratic vector contraction for $A\wedge A\ne0$. These statements use the same physical coefficients and the same absolute class. The exact sequence for the two opens, followed by the support sequence at $F_0=0$, gives one lift of $[R_7]$ supported in the closed union above. The first two columns of the cone need not vanish there.

Run `python3 -IB mixed-two.py | cmp - mixed-two.log` for the [finite checks](mixed-two.log). They include the normal ranks and the vector ranks through weight twelve in five examples. The Gaussian and filtration arguments above cover all weights and the whole affine family.
