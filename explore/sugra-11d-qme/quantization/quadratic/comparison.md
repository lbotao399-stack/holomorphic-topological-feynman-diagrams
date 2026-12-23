# Absolute and relative support at a regular quadratic pencil

On the [invariant open](adjoint.md#one-invariant-principal-open) $P_0(F_2)\ne0$ take the [absolute differential](../origin/puncture.md), with support at $f=F_0=0$ and $A=F_1=0$. Write $H$ for a point of the [regular pencil locus](adjoint.md) $\mathcal R$ and $S_j(H)$ for its form deformation quotient there. Write $B_j\in S_j(H)$, omitting $j=2$. The space $S_1$ has rank five.

Use regular functions on $\mathcal R$, the all-negative Laurent module in $B_1$ with support shift five and ordinary polynomials in $B_j$ for $j\ge3$. Tensor these spaces over the coordinate ring of $\mathcal R$. Give $H$ degree one and principal weight three, $B_j$ degree one and weight $2j-1$, counting inverse powers with their signs. Call the resulting graded vector space $M$. The supported cohomology on this open is
$$
 \boxed{\displaystyle
 H^d_{f,A}(P_0(F_2)\ne0)_P
    =\bigoplus_{l\ \text{linear-field degree}}
          H^l(\mathfrak{sl}_5)\otimes
          (M^{d-10-l}_P)^{SL_5}.}                              \tag{1}
$$
The relative group, omitting linear vector fields and taking $SL_5$ invariants, is the $l=0$ term. These are isomorphisms of spaces. A choice of equivariant complements below need not be canonical.

At odd $T=2k-3\ge11$, $P=5T$, $d=T+12$, the relative group is zero, whereas the absolute group is nonzero. The map to ordinary cohomology **completed at $f=A=0$** is zero in all degrees. The latter statement has a specified target. It does not identify the image in the [uncompleted global calculation](../zero-first/origin.md).

## A nonlinear map

Use the tautological plane of the two quadrics $Q,R$ over $H=dQ\wedge dR$. Write $d$ on these functions for spatial differentiation. For each $j=1$ and $j\ge3$ choose a linear lift of $B_j$ to polynomials $u_j,v_j$ of degree $j$ such that
$$
                 du_j\wedge dR+dQ\wedge dv_j
$$
represents $B_j$. This uses [the division result](adjoint.md#division-and-potentials). Intrinsically the lift is a map from the plane of quadrics to degree-$j$ polynomials, evaluated on $Q,R$. A determinant-one change of the ordered generators changes the pair by the same matrix. Choose the lifts regularly and equivariantly under $SL_5$ and scalar multiplication of the form. Indeed all the summands are vector bundles of constant rank by [the ranks](adjoint.md#ranks-and-geometry-of-the-open). The base is affine, so the quotient maps split. Averaging splittings in the rational modules of bundle maps gives equivariant ones. Scalar multiplication of $H$ and all $B_j$ scales the lifted pair in the same manner as the generating quadrics. This also gives the principal grading by combining this scaling with spatial homogeneity.

Adjoin a translation parameter $s$ of degree zero and weight $-2$, the translation ghost $\tau$ of degree one and weight $-2$, and the traceless linear ghost $\omega$ of degree one and weight zero. Use power series in $s,B_1$ with polynomial higher Taylor coefficients. The target differential $D$ is translation de Rham plus the diagonal linear-field differential. Thus
$$
 Ds=\tau+\omega s,\qquad D\tau=\omega\tau,\qquad D\omega=\omega^2 .
$$
On the base and the $B_j$ use the linear action, with the sign giving $DH=-\mathcal L_{\omega Z}H$ in the spatial variable $Z$. Map the original fields to
$$
 \begin{aligned}
 X(Z)&=\tau+\omega Z,\\
 F(Z)&=d\Big(Q+\sum_{j\ne2,\ j\ge1} u_j\Big)(Z-s)
       \wedge d\Big(R+\sum_{j\ne2,\ j\ge1} v_j\Big)(Z-s).
 \end{aligned}                                                  \tag{2}
$$
Both sums are spatial Taylor series. Each coefficient is well defined in the indicated completion, since for a given spatial order each higher power needs an extra $s$. Equivariance gives $DF=-\mathcal L_X F$. The form squares to zero and $DX=-X\cdot\partial X$, proving the full chain identity.

At $s=B_1=0$ the constant and first forms vanish and the second is $H$. Modulo terms at least quadratic in $s,B_1$ the first form is
$$
          du_1\wedge dR+dQ\wedge dv_1-\partial_s H,               \tag{3}
$$
where $\partial_s$ denotes spatial differentiation in direction $s$. These ten directions identify the parameters with $K_1=\ker(H\wedge-:W_1\to\Lambda^4)$. In particular the support pulls back to $s=B_1=0$. The constant form starts at order two there. The invertibility of the ambient $P_0(F_2)$ persists by formal expansion at $H$. Thus (2) gives a map on augmented Čech complexes with the indicated supports.

## Filtered comparison

We give the filtration details since an unsupported substitution of the linearized adjoint homology could miss interactions. On the original all-negative row in $f,A$ let $N$ count every letter except $F_2$, with signed exponents. On the target use this count for $s,\tau,\omega,B_j$ and zero for base functions. Filter by increasing lowest $N+d$ at cochain degree $d$, including support shifts. On the source the pieces of the differential change $N$ by $-1,0,1$, respectively. At the first step only
$$
                      X_4\longmapsto(H\wedge H)^\sharp/2
$$
occurs, writing $H=F_2$ at this step. Taking its Koszul cohomology restricts to $\mathcal R$. There are seventy-eight independent regular normal equations, as proved in [the tangent calculation](adjoint.md#ranks-and-geometry-of-the-open). Locally take these first, then the redundant equations, which vanish on the quotient. In the vector test space of order four this replaces $V_4$ by its quotient by the image of wedging with $H$ on $W_2$.

The next differential is the linear action of $H$, omitting its own Taylor space and the linear vector ghosts. Indeed the linear-field action on $F_2$ increases $N$ by one, and the term $H\wedge H$ has already been taken. The surviving $V_4$ quotient is exactly the one required for the truncated adjoint calculation. The ten constant forms and thirty complementary first forms pair with vector letters of orders two and three by $X\mapsto H\wedge(f,A)$ on cochains. The five derivatives of $H$ in the first forms pair by $A\mapsto-\partial_\tau H$ with translations. The five remaining first forms give $B_1$. By the [vector calculation](adjoint.md#the-vector-calculation), all other vector letters except $\omega$ are paired, and [equation (1) there](adjoint.md) leaves precisely the $B_j$ for $j\ge3$. The ranks are constant, so the calculation works in split vector bundles locally on $\mathcal R$.

An ordinary linear pair is contractible apart from constants. For a supported even coordinate $b$ and odd $\xi$, the pair with $D\xi=b$ has Laurent homology generated by $\xi/b$, identified with the ordinary constant by forgetting that support. For $Db=\xi$ the Laurent homology is again $\xi/b$, now the supported de Rham class. These assertions follow by multiplication and differentiation of the strictly negative powers, respectively. This explains why the forty first pairs in the previous paragraph disappear under restriction to (2), whereas the five translation pairs retain their residue.

Here is a verification of the map between the filtered rows. On a chart choose ten fixed coordinates of $A$ giving an isomorphism on the ten-dimensional space in (3). Order them first in the original fifty-coordinate list. Lift the source row by the [finite Čech lift](../zero-first/origin.md#the-connecting-map-on-representatives). Keep the component in just those ten denominators after substitution, and project to the Laurent row there. Projecting to the selected sublist computes the target support, since these ten pulled-back coordinates already generate the support ideal in the completion. They are formal coordinates by (3). Use their linear parts to identify the associated graded row. The change of support coordinates to $s,B_1$ is filtration preserving in both directions by its invertible linear part. Under a nonlinear change each extra term in a substituted coordinate raises the count, including in the expansion of an inverse. In top local cohomology only a finite part can contribute to each input.

Exactly forty Čech descents are needed. In the lift, a previously removed coordinate stays nonnegative. The contraction deletes the least nonnegative index, and vanishes if that index is already absent. Thus every descent must make a new, smaller index nonnegative. The pure $H\wedge H$ term cannot do this. All effective terms preserve or increase $N$. At equality the only terms clearing poles are the insertions from $X_2\mapsto(H\wedge f)^\sharp$ and $X_3\mapsto(H\wedge A)^\sharp$. They remove the forty simple poles by the determinant of the respective linear pairing. The remaining ten first-form coordinates transform by (3). In (2) the higher form slots start with the chosen linear representatives of $B_j$, the base starts with $H$, and the translation and linear slots are unchanged. This proves that the induced map is the pair comparison just described. In particular it is an isomorphism after the first two steps, the target having only the translation de Rham differential at the second step. The local calculations use the same underlying map of derived supports, so they also establish the comparison on chart intersections.

For boundedness use $P-3d$ at fixed degree and weight. In the source each extra inverse power in $f,A$ costs four or two, each $F_j$ for $j\ge3$ costs $2j-4$, and $X_j$ costs $2j-5$. Negative vector costs occur in finite exterior spaces only. The $F_2$ localizations cost zero. In the target the extra poles of $s,B_1$ each cost two, and the higher $B_j$ cost $2j-4$. Thus the counts on the two supported rows are bounded on both sides. Finite affine covers suffice and the algebraic sections of the supported rows compute the groups since both bases are affine.

The comparison for ordinary cochains completed at $f=A=0$ is simpler. Use the same $N+d$ filtration without the support shifts, and (2) directly. The first two steps are the ordinary Koszul calculation and ordinary linear pairs. This time the translation variables give ordinary de Rham constants. The comparison is again an isomorphism on this page. At fixed degree and weight the filtration is bounded below and complete. Indeed with upper bounds on the powers of $f,A$, the calculation with $P-3d$ bounds all other orders and counts except the base. Conversely a bound on $N$ bounds the powers of $f,A$. The analogous statement holds for $s,B_1$ on the target. Successive correction in the cone therefore converges in the given completions. The ordinary and supported comparisons commute with forgetting support by construction.

## The two calculations on the model

On support, integrate the five translation pairs by the residue of the top $\tau$ coefficient divided by the five $s$ coordinates. This map is equivariant since the two determinant lines cancel, and it gives degree ten and weight zero. The remaining complex is the Lie algebra complex for $\mathfrak{sl}_5$ on $M$. All modules here are rational. The semisimple Lie algebra theorem on each finite-dimensional summand and passage to their union give (1). The scalar exterior generators have degrees $3,5,7,9$.

For the relative comparison one can take the horizontal differential with $\omega$ set to zero on invariant sections of the original Laurent row. Its square is zero there by the linear-field Cartan identities. The principal open is invariant, so taking rational invariants is exact throughout the two initial calculations. The relative page after them is $M^{SL_5}$ shifted by ten, without linear ghosts. Every term has odd $d-P$, since the five first-form simple poles have weight $-5$ and contribute degree zero after support shift, and all remaining even parameters have odd weights and degree one. Thus no further relative differential is possible. At the physical degree $d-P=12-4T$ is even, proving relative vanishing.

In the completed model the forgetful map from support preserves the homogeneous degree in $B_1$ alone. Translation de Rham and the entire linear action both preserve this grading. The source has only degrees at most $-5$ after the Laurent projection, whereas the target has only nonnegative powers. Equivalently use the torus rescaling $B_1$ alone on the model. It acts on each homogeneous coefficient of the completed target, and an equivariant image of a negative weight is zero. The homogeneous projection commutes with the differential, and the target is the product in these degrees, whose cohomology is the product of the cohomologies. This proves the claimed zero map.

## Actual absolute classes on this open

Let $a$ be the excess pole order in $B_1$, $h$ the signed homogeneous degree in $H$ alone, and $n_j$ the polynomial degrees in the $B_j$ for $j\ge3$. Scaling $H$ alone preserves the subquotient spaces $S_j$ in the fixed form spaces. Formula (1) requires
$$
 \begin{aligned}
 d &=10+l-a+h+\sum_{j\ge3}n_j,\\
 P &=-5-a+3h+\sum_{j\ge3}(2j-1)n_j .
 \end{aligned}                                                  \tag{4}
$$
Both sums count higher Taylor orders. For $d=T+12,P=5T$, take
$$
                 l=3,\qquad n_j=0,\qquad
                 h=2T+3,\qquad a=T+4 .
$$
We verify these degrees contain an invariant section, so this example is more than a character bound.

Take five eigenvalues with no nonidentity projective symmetry of their unordered set, for example $0,1,2,3,7$. The orbit of the corresponding $H$ under $SL_5$ and uniform rescaling of $H$ is closed in $\mathcal R$. Indeed on the finite cover ordering the five roots of the binary determinant, send the first three to $0,1,\infty$. The remaining two give regular cross-ratios. A fixed unordered projective configuration is a finite union of fibres there, hence closed also downstairs. Diagonalization identifies two pencils with this configuration by a linear change of axes. Rescaling $H$ removes the ordered-generator determinant and permits taking the spatial transformation in $SL_5$.

The stabilizer acts on the five coordinate covectors by $c\epsilon_i$ with $\epsilon_i=\pm1$, $c^5\prod_i\epsilon_i=1$, and scales $H$ separately by $c^{-4}$. In fact the action on the pencil must be scalar since the five roots have trivial projective symmetry. Preservation of both diagonal quadrics up to the same scalar forces precisely the indicated signed axes. The quotient $S_1$ has one direction for each axis. Before dividing by translations, (1) of [the adjoint calculation](adjoint.md) gives two linear coefficients per axis, and the derivative in that axis removes one. In these coordinates $b_i$ a spatial substitution acts by $c^3\epsilon_i$.

On the Laurent fibre choose the monomial
$$
                \prod_{i=1}^5 b_i^{-1-e_i},\qquad
                    (e_1,e_2,e_3,e_4,e_5)=(T,1,1,1,1).
$$
All exponents $1+e_i$ are even. The spatial substitution acts on this expression by $c^{-3(5+a)}$. This equals $c^{-4h}$ since $c^{10}=1$ and $4h-3(5+a)=5(T-3)$. The equality is exactly the stabilizer condition for an invariant section of $H$-degree $h$. In detail, rescaling $H$ by $c^{-4}$ multiplies the value at fixed $b$ by $c^{-4h}$, while the spatial action alone changes the base to $c^4 H$ and $b_i$ to $c^3\epsilon_i b_i$. The two factors in the invariance equation cancel.

This fibre value thus extends by equivariance over the orbit. The degree-$a$ Laurent bundle is a vector bundle on the affine $\mathcal R$. Restriction of its sections to the closed orbit is surjective. Exactness of invariants for $SL_5$ times the scaling torus, with the indicated degree character, gives a section on $\mathcal R$ extending that value. Multiplying by the degree-three linear primitive in (1) gives a nonzero absolute supported class at every stated order.

This construction uses sections of the regular open, which may have a denominator in $P_0(H)$. Whether a specific class extends from the full [polynomial simultaneous support](../zero-first/origin.md) or has a nonzero uncompleted ordinary image requires a further calculation.

Run `python3 -IB quadratic.py | cmp - quadratic.log` here. The [checks](quadratic.py) test the roots, the linear ranks and the degree equations independently.
