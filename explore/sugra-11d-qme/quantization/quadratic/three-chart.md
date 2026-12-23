# The cubic open at transverse rank three and map rank three

Impose support in $f=F_0=0$ and the orbit of the first jet $A=F_1$ with common factor, transverse rank three and map rank three. Take the absolute complex, including all linear fields, with polynomial higher jets before localization. Denote the quadratic jet by $H=F_2$. We give an open condition on $H$ and an absolute test with two terms for this open. The [physical calculation](three-physical.md) will remove both terms for the same order-seven solution.

In an adapted frame write
$$
               A=dz\wedge dq,\qquad q=((x^1)^2+(x^2)^2+(x^3)^2)/2 .
$$
Let $K=\ker A$ in the spatial vector space. It is the $(z,y)$ plane. The line of $dz$ is intrinsic, so the $y$ axis $K\cap\ker dz$ is intrinsic too. The restriction of $H$ to points and vectors of $K$ has the form
$$
         H|_K=(a y^2+bzy+c z^2)\,dz\wedge dy .
$$
Call the binary quadratic in parentheses $B$. The open condition is
$$
                            b^2-4ac\ne0 .                       \tag{1}
$$
It is independent of the frame even for ambient $H$ without any integrability assumption. If $H$ is a regular pencil of quadrics and $A\wedge H=0$, then $a=0$ and $b\ne0$ by [the mixed coefficient](nearby.md#the-incidence-at-nonzero-first-jet). For a variation $H=dz\wedge dP$ it tests the derivative $P_y$ of the cubic restricted to the plane. This explains the terminology.

Take the cover choosing a root line of $B$ different from the $y$ axis. The two tests at weight $55$, degree $23$ are
$$
 \begin{array}{c|c|c}
  \text{Čech degree}&\text{space}&
       \text{only possible linear frame degree}\\\hline
    0&\text{chosen root}&7\\
    1&\text{ordered distinct chosen roots}&14
 \end{array}                                                     \tag{2}
$$
The second line is an alternating quotient on overlaps. The first line is tested by the degree-seven frame projection followed by the fixed-frame restriction. On the second line the degree-nine projection is injective on cohomology, including the quotient. Moreover in degree thirteen at weight $45$ the fixed-frame restriction to the chosen-root chart vanishes.

## The root cover

Over the reduced support the chosen-root map is surjective étale. On each fibre the two distinct roots give one or two allowed choices. The ordered pair of distinct choices is the first chart further restricted to $a\ne0$, since then the other root is determined. The alternating resolution has terms only in degrees zero and one. Indeed any three choices use a repeated entry. Equivalently first split the degree-two étale root cover locally and remove the locus where a chosen root equals the distinguished line. This gives the usual two-open resolution over the splitting, with descent by the interchange.

For supports one may work in formal neighborhoods of the reduced support and use the same étale maps there. Locally the lift of a simple root is unique once its reduction is prescribed. Lift a differential operator acting by derivations by differentiating the root equation, whose root derivative is a unit. The resolution computes the supported complex. To verify this without assuming linearity of the jet differential over $H$, take the local cohomology row first. Its terms are unions of modules killed by finite powers of the ideal of support. The formal and étale pullbacks on these modules reduce to the same pullbacks on the finite ideal neighborhoods. The alternating resolution there is exact by the split-cover description, or by faithfully flat descent. These comparisons commute with the derivations, and there are only two cover degrees. In using the row one works locally on smooth support coordinates, with the finite Čech resolution for any additional base opens. In particular the additional degree in (2) cannot be dropped just because there is a distinguished root on $a=0$.

On the selected chart put the chosen line along the $z$ axis. This uses the shear $z\partial_y$ and fixes $c=0$. Normalize $b$ to one using the torus of weights $(1,-1,-2)$ on $(x^i,y,z)$. Indeed the weight of $b$ is $-6$. The coefficient $a$ ranges over the whole affine line, or its puncture on the overlap. The stabilizing reductive group is
$$
                           K_0=SO_3\times\mu_6 .
$$
To check the remaining directions, an adapted change before these last choices has
$$
        z'=s^{-2}z,\qquad x'=s O x,\qquad
        y'=s^{-1}y+u x+c' z,\qquad O\in SO_3 .
$$
This follows by comparing coefficients in $dz\wedge dq$ and imposing determinant one. The three components of $u$ are the remaining affine freedom, since the chosen line fixes $c'$ and the normalization fixes $s$ modulo sixth roots. Thus the chosen frame space modulo $K_0$ has affine-three fibres along the normalized support.

Use the [absolute moving-frame resolution](../mixed-support.md#a-moving-frame-for-absolute-cochains) with these adapted frames. More explicitly pull back to the product with $SL_5/K_0$, formally impose the chosen-frame conditions there, and use the relative de Rham differential at fixed original jet. The completed normal directions to the affine-three fibre contract by Euler contraction, followed by polynomial de Rham contraction of the affine fibre. This is a comparison for the supported complex. One may first use this relative de Rham calculation on each jet cochain term, before the jet differential. The relative form degrees lie in a fixed finite interval. Locally at the reduced support choose a frame by étale trivialization and then allow the infinitesimal frame changes. In these coordinates the three free parameters and the normal formal parameters are independent, and the frame differential at fixed original jet is ordinary de Rham differentiation on them. Finite pole orders in the original support ideal are retained throughout. This verifies the comparison on every intersection as well. After moving the frame include its Maurer form in the transported linear ghost. This gives the same simultaneous basicness for $K_0$ as in that calculation. Invariant cochains suffice by the linear-field insertion identity and reductivity, using the rational affine resolutions for invariant opens. Averaging over the compact form in formal directions is performed on each finite formal coefficient.

The original support in the frame is on $f$ and the twenty-four normals of the first jet. The sixteen orbit-tangent directions in the first jet and the two directions fixing $b,c$ are ordinary formal de Rham pairs. Eliminate them as in [the two extra frame constraints](adjacent.md#support-and-elimination-of-pairs). The derivative of $(b,c)$ by the torus and shear is invertible everywhere on this chart. In the order $(b,c)$ the columns are $(-6,0)$ and $(2a,1)$, up to the convention on the infinitesimal action. At fixed $A$ the constraint coefficients do not see the variation $\mathcal L_{X_2} A$. The remaining quadratic jet coordinate on $K$ is $a$.

## The homogeneous family

For the chart after fixing the frame the family at the center of the weight calculation is
$$
   F_a=dz\wedge dR,\qquad R=q+zy^2/2+a y^3/3.                    \tag{3}
$$
Give $x^i$ weight three and $z,y$ weight two. All terms of $R$ have weight six. For every $a$ this family has no vector homology for the adjoint differential. Here are the small changes needed in [the Gaussian argument](adjacent.md#the-two-horizontal-gaussian-calculations). The horizontal entries $x^1,x^2,x^3,zy+a y^2$ are regular. For a homogeneous preserving vector $Y$ write $u=Yz=\sum u_n(z)R^n$ and $v=YR=\sum v_n(z)R^n$. The same horizontal division gives these polynomials and $u_z+v_R=0$.

At $z\ne0$ near $y=0$ use the coordinate $\eta=y\sqrt{z+2ay/3}$. Then $R=q+\eta^2/2$ and the new volume density is a series in $\eta$ with constant coefficient $z^{-1/2}$. The Gaussian divergence equation first forces $v_0=0$. If $m$ is the first nonzero index of $u$, the divergence in $z,R$ gives $v_j=0$ for $j\le m$. At the coefficient of $t^{-m}$ in the normalized Gaussian divergence equation all positive powers of $\eta$ in the density drop out. Indeed odd powers have zero moment and positive even powers cost at least one more $t^{-1}$. Thus
$$
    u_m'-u_m/(2z)+(m+2)v_{m+1}=0,\qquad
                      u_m'+(m+1)v_{m+1}=0 .
$$
This gives $2z u_m'+(m+1)u_m=0$, impossible for a nonzero polynomial. The horizontal volume argument then removes $u=v=0$ by wedging a closed form with $F_a$.

The surviving form homology uses only even spatial weights. In fact the horizontal two-form division in [the weighted calculation](adjacent.md#the-lowest-weighted-form) reduces a form cycle to $dz\wedge dP$. Modulo divergence-free vector variations the polynomial $P$ can be averaged over $SO_3$ on the $x$ coordinates. Each rotation derivative $(x^i\partial_j-x^j\partial_i)h$ is the variation of $q$ by the divergence-free field with components $\partial_j h,-\partial_i h$ on these axes. The rotation derivatives span the complement of the invariants by semisimplicity. The remaining potentials depend only on $q,z,y$ and have even weights. The division respects the grading of (3).

## A polynomial fixed-frame computation

Use the same thirty-three supported pairs as for transverse rank three in [the local calculation](adjacent.md#support-and-elimination-of-pairs). The two translations in $K$ now pair with the first-jet normal coefficients of $zy,y^2$ by the nonsingular derivative matrix of $B$, with determinant a nonzero constant at $c=0,b=1$. The six linear and twenty-two quadratic pairs retain the same invertible blocks. They remove all linear ghosts on the fixed chart. The remaining supported coordinate can be chosen to be the $dz\wedge dy$ constant, denoted by $p$. Its ideal is stable under the residual differential. In fact at $p=0$ the constraint solution has $f=0$, the first jet equal to $A$ and $X_0=X_1=0$, even with arbitrary higher jets. To check the two additional frame equations here, $\mathcal L_{X_2}A$ restricts to zero on $K$ and the other variations there contain $f$, $X_0$ or $X_1$. This is the rank-three case of the exterior-term verification in the cited calculation.

The degree bounds that allow this calculation without completing the remaining positive-weight jets are important. Let $w$ be the spatial weight above, with the half-volume subtraction $13/2$ on forms. Define the effective weight of a cochain by
$$
                             w-\tfrac32 d,                       \tag{4}
$$
where $d$ includes exterior frame forms and support or Čech shifts. The differential lowers this weight by $3/2$. On the normalized frame $A,b,c,a$ have weight zero in (4). The fixed-frame transformations and the supported pair changes are homogeneous with the assigned degrees. The remaining unsupported second-jet coefficients outside the one parameter $a$ have strictly positive weight in (4), since each has at least one $x$ coordinate or differential. Higher forms have strictly positive weight too. The passive pole in $p$ has weight four per inverse power before the support shift. The remaining vector letters have weight at least $-1/2$, with negative values at only finitely many quadratic-vector letters, all exterior. Thus at fixed effective weight the possible monomials outside $a$ are finite. For the supported pairs before elimination the filtration by signed pair count starts at a finite pole order for each cochain and terminates at count zero. In particular the geometric inverse matrices in the supported coordinates use only finite expansions on each Laurent term. No bound on the degree of the polynomial coefficient in $a$ is needed.

Filter the remaining row by the total number of deviations from (3) outside the parameter $a$, counting the $p$ poles by their signed powers. The filtration-preserving differential is the linearized adjoint of (3) with the removed pairs and the $a$ direction omitted. Indeed the linear differential of $a$ is zero on the slice. Varying $a$ alone gives an actual form cycle, so the omitted coordinate contributes a separate even summand before omission. Likewise $p$ is independent in linear homology, detected by the constant variation $dz\wedge dy$. The stable ideal permits the signed count. Each weight block of the linear complexes of generators has constant ranks over the $a$ line. To see this, exactness at every vector term gives a sum of adjacent ranks equal to its dimension on every fibre. Each rank can only drop from its generic value, so neither drops. The finite blocks therefore split over this affine base, also after inverting $a$. One can shift the weights of the two consecutive maps by their fixed increments to use ordinary finite matrices. The linear calculation leaves polynomials in even form homology coordinates and the Laurent line in $p$, with no surviving vector. Its effective weights before support shifts are even integers by the form calculation, including the four units per inverse $p$. The filtration is finite in each weight and the page is of a single parity, so there is no further differential. These arguments use the whole scalar chart with arbitrary higher jets.

## Frame degrees and the overlap

The [absolute frame decomposition](../mixed-support.md#the-frame-cohomology) applies with $K_0=SO_3\times\mu_6$. Its frame-degree spectral sequence has the same surviving relative group forms as for the mixed orbit, exterior on primitive degrees $5,7,9$. For clarity, the rotation trace class restricts the degree-three group generator nontrivially, so the relative scalar forms give the quotient by that generator. The rotation curvature is retained in the basic complex. The lift by an auxiliary quadratic rotational invariant and its degree-three transgression applies unchanged, or equivalently one may use the [intrinsic projection](../mixed-frame-image.md#an-intrinsic-projection). Forgetting joint basicness on the frame and taking the quotient of group cohomology by the degree-three generator identifies the full chart cohomology with the exterior algebra in $5,7,9$ times the finite-component invariants of the fixed cohomology. The finite component acts trivially on group classes. In this projection a group-degree component is read by the corresponding ambient frame operation followed by fixed-frame restriction, by the same moving-frame identity. In particular the fixed-frame image of an operator commuting with the group action and extending by the quotient rule is computed before any choice of splitting.

On a class of principal weight $P$ the spatial weight in (4) is $13P/10$, since this scaling differs from principal scaling by a determinant-one transformation. Right action on the relative scalar group cohomology contributes zero spatial weight. A frame factor of degree $h$ contributes $-3h/2$ in (4). Of the supported pairs the five translation residues each contribute $-3$ and the other twenty-eight contribute zero. The simple $p$ pole including its shift contributes $4-3/2=5/2$. In a Čech term of degree $j$ the total effective weight of the remaining factors, including the excess $p$ powers, must therefore be
$$
                  \frac{13P}{10}-\frac32(d-j-h)+\frac{25}{2}
                           \quad\in 2\mathbb Z_{\ge0}.           \tag{5}
$$
Here $d$ is the total degree including that Čech degree. At $P=55,d=23$ the expression is $(99+3j+3h)/2$, so $j+h=3\bmod4$. This leaves precisely (2) among the subset sums of $5,7,9$. At $P=45,d=13$ the term $j=h=0$ would require weight $103/2$, which is impossible.

On the ordered overlap the only possible group degree in the second row of (2) is $14=5+9$. For the Čech quotient the degree-nine operation is still injective. Indeed a closed scalar frame form of degree nine from the common transverse-rank-three frame, constructed in [the physical calculation](three-physical.md#two-closed-frame-forms), acts by multiplication on the overlap and the single chart and commutes with the two restrictions. In the intrinsic projection it is multiplication by the degree-nine group primitive. Write $M_9$ for this action. It kills the entire possible degree-fourteen overlap space, since the primitive is already present. With $\Delta_9$ the ambient group coefficient, $\Delta_9M_9+M_9\Delta_9=1$. Thus $M_9\Delta_9$ is the identity on this space and descends to the alternating quotient. This proves the stated injection without a choice of splitting between chart and overlap. The Čech filtration has length two, hence the overlap quotient is a subspace of total cohomology. These arguments leave no higher gluing degree.

The [integer replay](three-chart.py) tests the two frame trace identities and the degree tables, and checks the weighted vector ranks through weight eleven at three values of the cubic coefficient. Run `python3 -IB three-chart.py | cmp - three-chart.log` here with [the adjacent rank routines](adjacent.py).
