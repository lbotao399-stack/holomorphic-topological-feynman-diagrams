# Removing the generic invertible three-space pencils at order seven

Use the [absolute support sequence](README.md) with the ordinary degree $d=T+12$ and principal weight $5T$. On the smooth integrable locus of the [invertible three-space pencils](../../curvature-coupling/fourth-order/pencils/#the-invertible-traceless-pencils) the first jet is $A=\iota_{My}\nu_3$ in a split frame. Here $M$ is traceless invertible and $\nu_3$ is the three-dimensional volume. Only the spectrum up to common scale and permutation is intrinsic.

At $T=11$ the global class restricts to zero on the **whole open** where the three eigenvalues are distinct and, through Taylor order fifty, the only resonances are forced by trace zero. More precisely, let $\lambda_i$ be the eigenvalues. Discard spectra with a relation
$$
             \alpha\cdot\lambda=\lambda_i,\qquad
             \alpha\in\mathbb Z_{\ge0}^3,\quad 2\le|\alpha|\le50,
             \qquad \alpha-e_i\notin\mathbb Z(1,1,1).
 \tag{1}
$$
The symbol $e_i$ denotes the coordinate vector in the exponent lattice. The cutoff is chosen larger than needed for the neighboring cochain degrees. All higher jets are allowed. In particular **no completion at a chosen invertible matrix** is used to infer the global vanishing. We compute derived sections on the open stratum.

This gives a support reduction at $k=7$. Take the closed subset of the integrable locus consisting of the common-factor pencils and the remaining three-space pencils, including collisions and the finitely many spectra (1). Its supported group maps onto the absolute obstruction group. On the nonintegrable open the contraction in [the support calculation](../zero-first/projection.md#two-commuting-families) applies. The same comparison to the commuting family holds for any $k\ge7$ with cutoff $5T+50$ in (1). Here the vanishing of its global image is used only at $k=7$.

## The normalized moving family

Choose an ordering and normalize $\det M=1$. Let $\mathcal M$ be the affine open of these diagonal matrices satisfying the exclusions. Write $G=SL_5$ and let $K$ be the product of the diagonal determinant-one normal torus and $SL_2$ on the plane. Over the normalized ordered cover the base of pencils is
$$
           G/(N\rtimes K)\times\mathcal M ,
$$
where $N$ consists of the six shears $y^i\partial_p,y^i\partial_q$. Indeed the pencil determines its normal three-space of covectors. Normal changes act by conjugation and a factor given by the normal determinant or its inverse according to the direction of the change. Normalizing the determinant takes a cube root, and ordering the three distinct eigenvalues then leaves just $N\rtimes K$. The finite choices give an étale cover. One can see this on a local split chart by adjoining the root and the ordered roots of the characteristic polynomial, all simple. Pullback is injective on derived cohomology by the normalized trace. The same holds on the formal neighborhoods used below, since derivations extend uniquely over étale changes and commute with trace. Adjoining a complementary plane replaces $G/(N\rtimes K)$ by $G/K$ with affine six-space fibres.

Set $t=y^1y^2y^3$, and use the diagonal matrix
$$
     B=M^2-\operatorname{tr}(M^2)1_3/3 .
$$
It is independent of $M$ by distinctness of the three eigenvalues. Take single odd and even coefficients $c_r,\xi_r$ for each $r\ge1$. With $s,\tau,x$ as in [the commuting restriction](toric.md), put
$$
 U(y)=\sum_{r\ge1} c_r t^r B y,\qquad
 Y(y)=My+\sum_{r\ge1} \xi_r t^r B y.
$$
In split coordinates substitute
$$
 X=(\tau+U(y+s),x(p,q)),\qquad
 F=\iota_{Y(y+s)}\nu_3+b\,dp\wedge dq,                            \tag{2}
$$
and transport by $g\in G$, adding $dg\,g^{-1}$ on the ambient linear vector slot. Use right $SL_2$ basic forms with the usual planar linear connection and take right normal torus **invariants**, retaining its two frame forms. A torus change $g\mapsto gk$ acts also by $s,\tau\mapsto k^{-1}s,k^{-1}\tau$. The determinant-one diagonal action fixes the $c_r,\xi_r$. Use support $s=b=0$. The support pulls back correctly since $Y(s)$ has invertible linear part.

On frame forms use $d_g+b\iota_M$, where $\iota_M$ is contraction for $g\mapsto g\exp(uM)$ in the normal block. In addition to the ordinary planar differential take
$$
 Ds=-\tau,\qquad D\tau=bMs,\qquad Dc_r=b\xi_r,\qquad
 D\xi_r=Db=DM=0 .                                                  \tag{3}
$$
The square is $b$ times the simultaneous infinitesimal torus action, zero on the invariant elements. Indeed for the Maurer–Cartan form $\theta=g^{-1}dg$ one has $D\theta+\theta^2=bM$ in the normal block. In the vector equation this gives $bMy$, the translation gives $bMs$ and the $c_r$ give $b(Y(y+s)-M(y+s))$. Their sum is precisely the cross term of the two forms. The normal fields commute and kill $t$. This verifies the [jet differential](puncture.md#a-global-moving-frame-calculation), including the form equation and the planar and frame terms.

## Comparison with all jets

Here are the local and descent details of the comparison. Use excess equal to principal weight minus ordinary degree including the shift of support. In the ten-variable Laurent row the simple pole with its support shift contributes ten, each further pole contributes two. At most five translations and twenty-four linear vector letters contribute negative excess, bounded below by $-15-24$. Letters of orders $j\ge2$ have positive excess $2j-3$ on vectors and $2j-2$ on forms. Thus at excess $4T-12$ and its two neighbors the total positive excess is at most $4T+18$. The first form jets have zero excess. In particular the modules in each degree are finite over the ring of $A$. The target has four support variables, giving four instead of ten from the simple poles, and at most twenty-four group forms plus three planar linear letters. Its bound is $4T+27$. At $T=11$ both bounds are below the cost of any jet past order fifty. The stated larger cutoff suffices for arbitrary $T$.

First one may complete **along the entire smooth integrable locus inside the chosen open**. To verify this, on the $f$ Laurent row use the [pencil filtration](../../curvature-coupling/fourth-order/pencils/#the-filtration) by extra poles plus missing translations, then count linear vector fields. After the first step the terms replacing a linear vector by $fA$ or by a translation acting on a quadratic vector have dropped the filtration. The linear action raises the linear count. At the remaining step the differential is linear over functions of $A$, with the positive jet equations and translation transport. Its cohomology is supported on the integrable locus, since a quadratic vector maps to each component of $(A\wedge A)^\sharp/2$. These are finite modules at the prescribed excesses. Their completion is unchanged, since a power of the ideal annihilates each such module locally, and completion is exact on finite modules. The two filtrations are bounded, so the same comparison holds for the actual complex. On localization charts the differential extends continuously to the completion even when differentiating a coefficient. All statements apply to the sheaves on the open and hence to derived sections.

Work first over a split chart of the ordered base. Choose the complementary plane by a section of the six affine coordinates, depending only on the normal covector space. The section can be taken in block upper triangular frames on a Grassmannian chart, with subsequent block diagonal changes. Pull (2) back to this section. In addition to the base functions, the frame then has the thirteen independent differentials along the orbit, the two torus forms and the three planar linear ghosts. The parameter on $\mathcal M$ has no differential. The six other frame directions are exactly the omitted shears.

Filter the completed source by count one on deviations normal to the integrable locus in $A$ and on every other jet, with signed powers for the constant-form Laurent variables. Base functions of the pencil have count zero. In (2) use count one on all velocities, supported variables, ghosts, $\xi_r$ and frame forms. The map is filtered since the leading $A$ in (2) is the base pencil and the shift corrections have positive count. Both filtrations are complete and bounded below at the required excesses, by the bounds above. Only powers of the completed first-jet deviations can have unbounded count in the source. At the leading step derivatives of base functions have positive count, so one can calculate over each matrix. The source differential is the linear adjoint at $A$, omitting directions tangent to the base from the counted variables.

* The twenty-six transverse first-jet coordinates pair with quadratic vector letters by the independent differentials of the pencil equations. Removing these pairs leaves the quotient by $[A,F_1]$ in order two.
* The three normal constants pair by translation transport with the three normal translations. The six mixed constants pair with the six shear ghosts by $(f\wedge A)^\sharp$, an invertible pairing since $M$ is invertible. The plane-area constant pairs with the linear ghost in the direction of $M$. The other linear ghosts and the planar translations are free. This lists exactly the surviving linear slots in the section of (2), with $s$ replacing the three normal constants by the linear change $s\mapsto Ms$ and $D\theta=bM$ at this step.
* In higher orders apply the [adjoint calculation](../../curvature-coupling/fourth-order/pencils/#adjoint-calculation). The planar Hamiltonian vectors survive. In the normal even part the equation modulo multiples of $My$ is commutation with $My$. In the odd part the representatives are divergence-free normal fields modulo $[V,My]+(\operatorname{div} V)My$ with $V$ an arbitrary normal field, lifted by the planar Euler correction. A nonzero weight for the diagonal commutator gives zero homology: in the even part it is invertible on the quotient, and in the odd part any divergence-free vector of nonzero weight is already a commutator with a divergence-free vector. By (1) the remaining fields have form $t^r C y$ with $C$ diagonal. On the even side the equation imposes trace zero. On the odd side divergence imposes trace zero. The even quotient removes $t^r My$ and the odd quotient removes exactly the same line, since the divergence of $t^r C y$ is $(r+1)t^r\operatorname{tr} C$. Thus $t^r B y$ represents both surviving lines, exactly the $c_r,\xi_r$ of (2).

For clarity on the supported map, in the chosen chart split $f$ into normal, plane and mixed entries by the adapted frame, extending this coordinate choice to the formal neighborhood. The six mixed entries vanish identically after (2) on the section: the shift only replaces the normal matrix by the derivative of $Y$ at $s$, still using the same three-space. First forget their support by the [finite Čech lift](../zero-first/origin.md#the-connecting-map-on-representatives), then restrict the four remaining support variables by the formal invertible change. The lift preserves the count filtration since separating Laurent monomials by the set of their negative exponents preserves signed count. In particular its leading map is the lift for the linear adjoint. On an individual removed pair $\theta'\mapsto v'$ the supported generator $\theta'/v'$ maps to the unit up to sign: its augmented localization representative has the unit on the empty chart. This proves comparison for the six removed pairs. On retained pairs the maps are invertible and on ordinary pairs the regular contraction applies. The linear comparison therefore gives a quasi-isomorphism on the section, by completeness and the lower count bound. In the two degrees needed to test a boundary one corrects successive counts in the completed source. No inversion of a normal first-jet deviation is involved.

The comparison without choosing a section uses (2) over all complementary planes. Locally write $g=g_0 n k$, with $n\in N$ and $k\in K$. In these coordinates the right group and contraction in (3) act only on $k$ and the indicated field variables. Thus the six coordinates of $n$ give an ordinary affine de Rham factor. Restriction to a section is a comparison by polynomial contraction in those six variables. This proves the local comparison for the actual moving map. It is the same map on overlaps, so one may take derived sections. On the enlarged base these are computed by global basic and invariant forms: $G/K\times\mathcal M$ is affine by reductivity, and the bounded terms at fixed excess are quasi-coherent there. This proves the all-jet comparison after the finite ordered pullback.

## Forgetting the plane support in positive index

Integrate the three $s,\tau$ pairs by their top residue, including their shifts. As for [the supported linear family](planar-low.md#a-supported-test-with-the-full-planar-algebra), the substitution $D\tau=bMs$ does not change the calculation. The homotopy sending $Ds$ to $s$ and $s$ to zero has anticommutator the signed pair count. Count zero is just the top residue and is torus invariant. The remaining complex has support in $b$ alone. Its differential on the ordinary polynomial module in $b$ is
$$
             D=d_g+D_{\rm planar}+b(\iota_M+\delta),
       \qquad \delta c_r=\xi_r,\quad\delta\xi_r=0 .
$$
Let $R$ be the total of the indices $r$ on all $c_r,\xi_r$. For $R>0$ take the graded derivation $H$ with
$$
           H\xi_r=r c_r,\quad Hc_r=0,\qquad [D,H]=bR
$$
on the indicated index. It respects the torus and planar conditions. The localization at $b$ is contractible by $H/(bR)$. Thus forgetting the $b$ support is an isomorphism onto ordinary cohomology at positive $R$. Moreover multiplication by $b$ on the ordinary complex induces zero by the same identity. The exact sequence for reduction modulo $b$ proves **injectivity on cohomology after setting $b=0$**.

At $b=0$ forgetting the normal torus invariance does not change cohomology by connectedness, the Cartan identity and reductivity. Forgetting the planar basic condition is injective on cohomology. Indeed use the [frame transgressions](planar-low.md#a-supported-test-with-the-full-planar-algebra) with block connection $\operatorname{diag}(0,-x_1)$. The basic model has the relative planar complex, exterior generators of degrees $3,5,7,9$ and only $D\eta_3=p_2$ nonzero, where $p_2$ is the second planar curvature polynomial. After dropping basicity the triangle formula identifies the last three generators with the pure frame primitives up to common orientation signs, since the degree-three and higher polynomials vanish on the planar block. The first generator maps to the planar transgression plus a pure frame primitive of degree three. Projecting the exterior frame factor modulo its degree-three generator thus leaves exactly the model for absolute planar cohomology tensored with the exterior generators in degrees five, seven and nine. This is an inverse on the image.

The resulting map on global classes agrees with the test (1) of [the commuting family](toric.md), restricted to $C_r=c_rB$, $B_r=\xi_rB$. Indeed the inclusions of supports and changes of parameters commute on the augmented localization complexes. Forgetting $b$ and then setting it to zero uses the empty $b$ chart. Thus at $T=11$ the entire positive-index image vanishes.

## Index zero

For $R=0$ the supported calculation reduces to the [linear family bound](planar-low.md#a-supported-test-with-the-full-planar-algebra). Here is the transgression check in the diagonal normalization. In the scalar invariant curvature polynomials use
$$
 \mathcal F(\zeta)=D\zeta+\zeta^2-b\,\operatorname{diag}(M,0)
$$
on interpolating connections from $\theta$ to $\operatorname{diag}(0,-x_1)$. The Bianchi identity follows because their second derivatives are $b[\zeta,\operatorname{diag}(M,0)]$. Thus the initial equivariant curvature is zero and the final normal curvature is $-bM$. The four transgressions have exactly the differentials in the linear calculation. They compute this complex by filtering first by extra poles of $b$, then using the usual scalar frame argument at $b=0$ above. Pole order is bounded at fixed excess and the normal torus invariants are exact. As there, the last two generators can be made closed and the cubic determinant differential retains only the first three poles together with the generator of degree five.

The coordinate scaling of weights $(2,2,2,3,3)$ fixes $M,b$ and acts on the frame by constant block conjugation, so the required scaling weight is $6T$ on a global invariant class. The same excess count gives relative planar weight $2T$ and degree at most six. This vanishes by [the low planar theorem](planar-low.md). Combining the two indices proves the stated support reduction.

[Arithmetic checks](generic.py) list the exceptional spectra and verify the linear count and positive homotopy signs. Run `python3 -IB generic.py | cmp - generic.log`. The proof does not discard exceptional spectra on the basis of density. Classes supported there still require a calculation.
