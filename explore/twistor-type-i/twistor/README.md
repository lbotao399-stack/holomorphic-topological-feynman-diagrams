# Twistor type I with both divisors

**Result.** For the type-I system with the regular two-form boundary condition there is an explicit recursion for the integrated local anomaly equation in both twistor charts, at all string orders. Its coefficients are polynomial across the two divisors. On the propagating fields the interactions agree on the overlap as local functionals modulo total derivatives and the closed-field divergence constraint. They have a single global holomorphic density in each order. The first moving-coefficient correction to the mixed vertex, in the defining-trace $\mathfrak{so}(8)$ heat convention, is
$$
 \boxed{\displaystyle
 \frac{\lambda N}{4}z^2\det(dz,k,p)\,u(dz)\,\kappa(X,Y) .}
$$
Here $u$ is the regular closed vector at momentum $k$, and $X,Y$ the regular open labels at momenta $p,q$. The momenta denote holomorphic derivatives on the indicated fields. The coefficient $N=1/(8\pi^3)$ is the Gaussian loop unit. In the integral the expression alternates in the two gauge labels, since the sum of the three momenta can be moved onto the coefficient and $dz$ occurs in the determinant. The [mixed calculation](#the-first-moving-mixed-correction) below computes this number including the terms from differentiating the local couplings.

We use the flat [primary](../../physics/anomalies/ks-exchange/transverse.md) and [minimal](../../physics/anomalies/ks-exchange/minimal.md) heat prescription. The proof works for the ordinary simple algebras with factorized adjoint quartic and calibrated pairings there. The explicit numerical formulas below are for $\mathfrak{so}(8)$. This is a calculation of holomorphic local contacts with the prescribed flat kernels on each chart and a gluing theorem for the primary interaction classes. For the compactification boundary condition, the [global heat kernels](heat/README.md) and [forward solution](heat/forward.md) supply positive-length propagation and match these leading sphere and disk vertices at zero length. The curvature correction to the higher contact equations is separate. For the auxiliary descendant, the [mixed overlap calculation](auxiliary/README.md) proves that strict gluing with both fixed flat contact prescriptions is impossible. The [regular affine transition](auxiliary/transport.md) extends to every scalar multiplicity. For the separate existence theorem for $SO(8)$ see [Costello, Appendix C](https://arxiv.org/pdf/2111.08879#page=79).

## The fields at a divisor

Use $z$ on the base and $v_1,v_2$ on the fibres of $\mathcal O(1)\oplus\mathcal O(1)$. Put $dy=dz\,dv_1\,dv_2$ and $\Omega=z^{-2}dy$. The other chart uses
$$
 P(z,v)=(-1/z,v/z),\qquad \det DP=z^{-4}.
$$
The minus sign arranges for the same formula for $\Omega$. The divisor at infinity is the zero divisor of the other base coordinate.

As in [§2.2 and (C.1.3)](https://arxiv.org/pdf/2111.08879#page=11), write the original gauge field as $zX$, the regular two-form $\eta$ as $\iota_u dy$, and the original Beltrami field as $z^2u$. Then $\partial\eta=0$ is $\operatorname{div}u=0$. These conditions apply also to the ghosts. The two kinetic terms are the ordinary open one on $X$ and the closed one on $\eta$, with no pole. The leading polarized interactions in the regular variables are
$$
 \lambda^{-1}z\,\kappa(X,[Y,Z]),\qquad
 Hz^2 u(q-p)\kappa(X,Y),\qquad
 \lambda B z^2\det(u,v,w).
$$
The final $v,w$ denote vector polarizations. The derivative of the common $z$ in the two open slots of the disk disappears by alternation. The sphere contains two copies of $\Omega$ and three copies of $z^2$. We use open pairing $\lambda\kappa^{-1}$ and the closed pairing $\rho\det(\cdot,\cdot,y_{\rm edge})$ on an oriented current $y_{\rm edge}$. As in the [flat calibration](../../physics/anomalies/ks-exchange/README.md#derivatives-signs-and-calibration), $H=1/2$, $\rho=N/2$, $B=1/\rho$ in the defining trace. These are polarized action and heat-kernel conventions with $\rho H^2=N/8$. We do not identify an individual coefficient with the unpolarized disk of (2.2.5) in the paper.

## A homogeneous choice in the flat scalar recursion

Write $I_{r,s,m}$ for the polarized flat action coefficient of $\lambda^r$ with $s$ scalar descendants $\phi$, $m$ primary vectors and $3-m$ open labels. All scalar slots are even, the others odd. Inserting a scalar at zero momentum is denoted by $\partial_0$. It lowers scalar multiplicity by one with no multiplier on polarized tensors. We can choose the flat action so that
$$
 \partial_0 I_{r+1,s+1,m}=\big(r+(3-m)/2\big)I_{r,s,m}. \tag{1}
$$

Here are the details of the choice. The [minimal recursion](../../physics/anomalies/ks-exchange/minimal.md#recursion-with-the-full-momentum-polynomial) solves $dI+F(I)=0$, where $d\phi=\operatorname{div}u$, and $F$ is the sum over connected tight contacts. Constant insertion commutes with $d$. In a graph contributing to $\lambda^r$ with $m$ external vectors, $o$ open lines and $c$ closed lines, the sum of the weights on its $V$ vertices is
$$
 r-o+(3V-m-2c)/2=r+(4-m)/2.
$$
This uses $3V=2o+2c+4$. A zero-momentum scalar changes no current, and all positions of the constant insertion are counted once. The same weight occurs for the action term whose differential has those four odd labels.

Suppose (1) has been imposed through the action with $s$ scalars, and solve for $s+1$ by the flat recursion. The difference in (1) is a $d$-cycle. Indeed the two differentiated terms cancel by the preceding weight computation on $F$ with $s-1$ scalars. At $s=0$ the cycle condition is automatic. For $s>0$ the difference is $d$-exact by [polynomial exactness after momentum conservation](../../physics/anomalies/ks-exchange/koszul.md). For $s=0$ one needs its restriction to transverse waves to vanish.

For this last check, insert one constant scalar in the entire solution and work to first order in its value times $\lambda$. That solution exists by completing any chosen first step of the flat recursion. On transverse waves at constant background the $d$-term vanishes. Among three active legs there are only two independent momenta. The invariant tensors that remain are the gauge cubic, the disk, the primary sphere and the corrected sphere. Indeed the gauge tensors are fixed by the metric and the automorphism-invariant bracket as in the [flat proof](../../physics/anomalies/ks-exchange/transverse.md#consequences-by-number-of-external-vectors). Every triple determinant of momenta vanishes. At most $m$ derivatives can pair with the $m$ vectors, and $3(r+1)-2m$ must be the derivative degree after absorbing the constant scalar. In the three-vector case this leaves the determinant of vectors and the product $u(l)v(r')w(k)$ at balanced momenta $k,l,r'$, unique by transversality.

Denote the four coefficients in this constant background by $f,g,b,t$, suppressing the original powers of $\lambda$. The [leading scalar solution](../../physics/anomalies/ks-exchange/minimal.md) gives $f(0)=1$, $f'(0)=1/2$, $g(0)=H$, $g'(0)=H$, $b(0)=B$, $b'(0)=B$. Retain those terms in the recursion. The mixed two-vector contact one order higher requires
$$
 -\frac{N C_A}{6} f^2g^2-2\rho t g=0,
$$
where $C_A=6$ for the defining trace. Indeed the box has two gauge and two mixed vertices, and the tree joins one corrected sphere to a disk. Thus $t(0)=T=-N H C_A/(12\rho)$ and $t'(0)=2T$. These four derivatives are exactly (1) at $s=0$ on the transverse locus. The difference is therefore $d$-exact here as well.

Finally any such exact difference $dQ$ can be subtracted by altering the new primitive by $-d\widetilde Q$, with $\partial_0\widetilde Q=Q$. To lift, eliminate the momentum of one of the two odd labels in $Q$. Group the symmetric monomials in its $s+1$ scalar momenta by the number $j$ of distinct scalar momenta bearing derivatives. Append one independent undifferentiated scalar, average over all scalar permutations and multiply by $(s+2)/(s+2-j)$. At zero in the new slot this returns exactly the given monomials. Average the choice of odd anchor with the physical signs. This preserves derivative degrees, linear invariance, and all permutations. The change leaves $dI$ at this step unchanged. In the displayed leading scalar solution (1) already holds by the binomial coefficients, so no adjustment to those coefficients is needed. This proves (1) by induction.

## The moving background and the pole bound

Use one active momentum as the dependent one in every local action tensor. The resulting density represents the integrated action with that field undifferentiated. Inserting constant scalar slots commutes with this convention. For an undifferentiated background $C=\lambda\phi_{\rm bg}$, (1) sums the zero-momentum insertions on a term of original order $r$ to
$$
 (1-C)^{-r-(3-m)/2}.
$$
Now use the moving background
$$
 C=1-z^{-2}.
$$
More precisely substitute $\phi\mapsto\phi+C/\lambda$ in the local equation, retaining all differentiated background slots. A differentiated slot with $j\ge1$ derivatives contributes
$$
 (-1)^{j+1}(j+1)!\,z^{-2-j}(dz)^{\otimes j}/\lambda .
$$
The binomial series is used first in the formal variable $C$, then as a rational expression in $(1-C)^{-1/2}$, taking this variable to be $z$. If the final power of $\lambda$ is $R$, there are $s$ remaining field scalars and the total number of derivatives hitting backgrounds is $d$, the resulting power of $z$ is
$$
 2R+3-m-d. \tag{2}
$$
In fact each differentiated slot reduces $r$ by one and contributes the extra factor $z^{-2}$ before counting its derivatives.

There are $D=3(R+1)-3s-2m$ total derivatives including those on the background. In a linear special-volume invariant monomial the difference between covector and vector counts in each of the three directions is $(D-m)/3$. This follows from the determinant-one diagonal torus. All $d$ background derivatives are in a single direction, so
$$
 d\le (D-m)/3+m=R+1-s,\qquad
 2R+3-m-d\ge R+2-m+s\ge0.
$$
For the last inequality use $D\ge0$ and $0\le m\le3$. Only finitely many differentiated slots can occur. In particular the two divisors require no Laurent coefficients. At zero scalar multiplicity and lowest order in each sector one recovers precisely the three regular classical vertices above. For the disk the only possible additional normal derivative would give $u(dz)\kappa(X,Y)$, killed by alternation.

The substitution preserves the equation. The background is holomorphic and inert under $d$, with no scalar propagator. Each Taylor coefficient of the new contact is obtained by distributing background labels among vertices, including their momenta in each source. Taking a derivative on a summed undifferentiated coupling gives precisely the next scalar insertion times the derivative of $C$ by (1). Consequently the ordinary chain and product rules also hold when moving derivatives off the dependent field. Equivalently, impose the integrated relation by eliminating one odd momentum in the full contact before summing the Taylor series. At fixed $R$, field-scalar count and differentiated-jet degree all identities are formal near $C=0$ and rational in $(1-C)^{-1/2}$ and the jets of $C$. The graph sums are finite after this resummation, since the lowest powers on the regular vertices are unchanged and positive loop number increases the contact order as in the flat count. Substitution thus gives identities on $z\ne0$. Their anchored coefficients are polynomial by (2) and the product rule, proving the identities through $z=0$. The same construction applies in the other chart. This argument shifts a formal coupling, without using a singular physical scalar field at either pole.

### Local extension to an arbitrary divisor equation

The same local proof works with $z$ replaced by any holomorphic function $F_0(y)$ in the coupling, so the holomorphic volume is $dy/F_0^2$. This requires the original gauge field to be divisible by $F_0$ and the two-form to be regular. The field variables and the kinetic pairings are defined in the regular frame. No smoothness of the zero set enters the following estimate.

For $C=1-F_0^{-2}$, repeatedly differentiating a single nonconstant slot produces terms with $b$ factors of positive derivatives of $F_0$ and power $F_0^{-2-b}$. Across all slots let $B_0$ count these derivative factors and let $b_1$ count the first derivatives among them. The net power in place of (2) is $2R+3-m-B_0$. At any point with nonzero first derivative choose a special-volume frame in which $dF_0$ uses only the first coordinate. The torus bound applies to those $b_1$ factors, even if the other derivative tensors are unrestricted. At a critical point terms with $b_1>0$ vanish before including their power of $F_0$. Thus in the jet polynomial all nonzero coefficients satisfy
$$
 b_1\le R+1-s,\qquad
 2B_0-b_1\le D,\qquad
 B_0\le 2R+2-2s-m.
$$
Equivalently, the vanishing of forbidden homogeneous jet polynomials can be tested with the first derivative nonzero and then continued polynomially. Every action interaction is divisible by $F_0^{1+2s}$, with no denominator at a singular point. The chart equation follows by the same polynomial continuation. This extension is local. The gluing proof below uses the specific twistor transition.

## Gluing on the propagating fields

Set the field scalar to zero and impose $\operatorname{div}u=0$. In this section equality of integrated actions is modulo holomorphic total derivatives and terms containing this divergence or its derivatives. This quotient is appropriate also for sewn vertices because every closed internal slot is transverse. The coordinate change on the overlap is
$$
 X'= -z^2 X,\qquad u'=z^4 DP\,u.
$$
It preserves the constraint by the two-form description.

Fix $R,m$. Filter the integrated cubic by the total number of derivatives on the three active fields. In order $M$ its principal symbol is the momentum polynomial of degree $M$ at a point, evaluated on three balanced momenta and transverse vector labels. This test detects the associated graded quotient exactly.

* If the symbol vanishes, first use integration by parts to impose the momentum relation. Any derivative on a coefficient has lower active order. The remaining polynomial in the ideal of the divergences is removed by the [radicality and division proof](../../physics/anomalies/ks-exchange/koszul.md#leading-monomials-regularity-and-radicality), applied coefficientwise. Thus the order drops.
* This symbol is well defined even if an equality in the quotient used primitives of higher order. Test the cubic against compactly supported waves with phase $L(k\cdot y-\overline{k\cdot y})$ at each label, taking the three phases to sum to zero. At a vector label with $k\ne0$ and $k(u)=0$, take an antisymmetric constant tensor $W$ with $k_i W^{ij}=u^j$ and use $L^{-1}\partial_i(W^{ij}h\exp(L(k\cdot y-\overline{k\cdot y})))$ for arbitrary smooth bump $h$. This is exactly divergence-free with leading polarization $hu$. Gauge waves need no adjustment. The phases cancel and the coefficient of $L^M$ tests the principal symbol against arbitrary products of bumps. Total derivatives integrate to zero. Density of nonzero momenta and polynomiality finish the check. One can use constant Dolbeault factors of complementary degrees to carry out this test on the superfields.

Consequently the filtration and its symbols are intrinsic for coordinate changes. Lowering the degree of a representative does not require a covariant choice of the primitive.

Let $J$ be the action class from the first chart in this sector. It is invariant under the fibre maps
$$
 v\longmapsto M_2 v+a z+b,\qquad M_2\in SL_2,
$$
acting on tensor fields, by translation and linear special-volume invariance before substitution. For dilations $(z,v)\mapsto(\alpha z,\beta v)$ use
$$
 X'=\alpha^{-1}X,\qquad
 u'=(\alpha\beta^2)^{-1}\operatorname{diag}(\alpha,\beta,\beta)u.
$$
The action then has character $(\alpha/\beta^2)^R$. To see this, the $d$ normal covectors contribute $\alpha^d$ relative to ordinary transformed covectors. With $t=R+1-m$ the invariant momentum and vector contractions contribute $(\alpha\beta^2)^{-t}$ by their excess covector count. Including the measure, fields and (2) gives
$$
 \alpha^{2R+3-m-d+d-(3-m)}(\alpha\beta^2)^{1-m-t}
 =(\alpha/\beta^2)^R.
$$
Inversion $P$ normalizes these fibre maps and sends the pair $(\alpha,\beta)$ to $(1/\alpha,\beta/\alpha)$, leaving the character unchanged. These statements include the transformations of $X,u$, which are induced by the original gauge field and two-form. Also $P^2$ acts by $v\mapsto-v$, a symmetry. The discrepancy $P^*J-J$ therefore has these same symmetries and dilation character, and is odd under $P$.

We show that every possible nonzero highest symbol of the discrepancy is **even** under $P$. It is independent of the fibre point by translations. Put $e=dz$ and take an independent frame $e,k,l$ with $k,l$ two of the three active covectors and the third $-k-l$. The linear stabilizer of $e$ in $SL_3$ consists of the fibre shears and the $SL_2$ above. It acts transitively on these frames at fixed determinant. Thus the scalar coefficient of each monomial in vector-frame pairings depends only on $z$ and $\Pi=\det(e,k,l)$. For each vector one can use either its pairing with $e$ or its pairing with the next active momentum in cyclic order. Its own momentum pairs to zero. If $j$ vectors use $e$, the dilation character fixes the coefficient to be a constant times
$$
 z^{R+2-j}\Pi^{t},\qquad t=R+1-m. \tag{3}
$$
Indeed the fibre dilation supplies $\beta^{2(1-m)}$ from the measure and vector densities, and $\Pi$ scales as $\beta^{-2}$. Under base dilation those same factors give $\alpha^{1-m}$, the gauge labels $\alpha^{m-3}$ and the normal pairings $\alpha^j$. The determinant $\Pi$ uses only the two fibre components and is unchanged. Formula (3) also describes the determinant of three vectors in a generic frame at $R=1,m=3$, when $t=-1$. No inverse momentum is required in the action.

Alternation forces $t+j$ even. For three gauge legs, the unique invariant gauge cubic is alternating, so $t$ is even. For one vector interchange the two gauge slots. Their metric is symmetric, the determinant changes sign and the non-normal vector pairing, if present, also changes sign. For three vectors choose a transposition preserving the subset of slots using $e$. Such a transposition exists for every subset. It reverses cyclic order and negates each of the $3-j$ non-normal pairings by transversality. Comparing the coefficient of that monomial gives $(-1)^{t+3-j}=-1$. There is no invariant with one gauge slot.

Finally at the symbol level $DP$ is a fibre shear times the dilation with $\alpha=z^{-2}$ and $\beta=z^{-1}$. The character on this dilation is one. Its base image would be $1/z$ whereas $P$ uses $-1/z$, and each regular gauge label has an extra minus sign. By (3) the total change is
$$
 (-1)^{R+2-j+3-m}=(-1)^{t+j}=1.
$$
This contradicts oddness of a nonzero highest symbol. Descending the finite filtration proves $P^*J=J$ on the overlap. The argument uses the full filtered quotient, so changes of representative by integration by parts cannot spoil the symmetries at a later step.

### A single regular density

There is no residual gluing issue for the choice of density. The [independent overlap check](../../../notes/reviews/2026-12-13-twistor-type-i.md) gives the following useful stronger bound. In the original coordinates $X'=-z^2X$ and $u'=(z^2u_z,z^3u_v-z^2v u_z)$ are divisible by $z^2$. Each derivative in the other chart,
$$
 \partial_{z'}=z^2\partial_z+z v\cdot\partial_v,
 \qquad \partial_{v'_i}=z\partial_{v_i},
$$
raises the lower bound on vanishing order by one. Including the volume factor and (2), the pullback of an individual monomial therefore has order at least
$$
 -4-(2R+3-m-d)+6+3(R+1)-2m-d=R+2-m\ge0 .
$$
Take a density from the polynomial recursion with linear fibre invariance. Its average with its pullback by $P$ is regular on both charts and fixed by $P$ itself, since the second pullback just applies the fibre symmetry $-I$. The difference from the original density represents zero on the overlap. This remains true through each divisor. Its top symbol vanishes there by polynomial continuation, the same polynomial division lowers order, and the remaining class still vanishes on the overlap. Induction finishes the extension. Thus the averaged density preserves the chart contact calculations on transverse fields. At a vertex a total derivative vanishes by conservation with all coefficient momenta included, and a divergence vanishes both on external vector inputs and on internal closed lines.

## The first moving mixed correction

We compute the full mixed contact at order $\lambda^2$ with two vector and two gauge labels. At the action orders needed there are very few available coefficients. In (3) the degree on fields is $2t+m-j$. In the disk at $R=1$ only $j=1$ occurs. For the sphere at $R=2$, $j=0,2$ occur. At $j=0$ the coefficient is fixed by the constant-background value of $T$. For vectors $u,v,w$ at momenta $k,l,r'$ let $S_d$ denote half the difference
$$
 u(l)v(r')w(k)-u(r')v(k)w(l)
$$
with exactly $d$ of the three pairings replaced by their pairings with $e=dz$, summed over the subsets. These are alternating tensors. The cyclic symmetry fixes a common coefficient within each orbit of subsets. Thus the unknown interactions, after factoring the gauge metric in the first line, are
$$
 \lambda\frac N2 A\,z^2 \det(e,k,p)u(e),\qquad
 -\frac{\lambda^2}{2}\left(z^4 S_0+D z^2 S_2\right).
$$
These representatives have the required principal symbols. Any discrepancy of lower order is tested by the same filtration. The script additionally permits $C z^3 S_1$ in the parentheses. Its leading term vanishes on the balanced transverse locus, so this is a redundant representation.

Use units with the overall $N/2$ of the anomaly suppressed. Write $p,q$ for the gauge momenta. There are precisely the following contributions, by the [mixed flat count](../../physics/anomalies/ks-exchange/transverse.md#initial-values-and-direct-checks).

* The box has two ordinary disks and two gauge cubics. The full off-shell disk factor at a vector vertex of shifted total momentum $K$ is $-H u(2y_{\rm in}+K)$. The [unrestricted box identity](../../physics/anomalies/ks-exchange/minimal.py) gives $-\det(K,L,P)u(L)v(K)/2$ in these units, where $K,L,P$ are the first three shifted vertex momenta.
* One tree uses a corrected sphere with two exterior vectors, sewn to a disk. Two further types of tree use the corrected disk, either sewn to a primary sphere or to an ordinary disk by the open line. Each of the latter two-disk trees includes both assignments of the correction.

Here is the derivative rule used to evaluate them. Give a coefficient $z^a$ the source $he$. Replace each $h^r$ by the falling factorial $a(a-1)\cdots(a-r+1)$ times $z^{a-r}$, zero if $r>a$. Distinct coefficients use independent variables. Eliminate $q$ by total conservation **including** all these sources. This is just integration by parts in the anchor with gauge momentum $q$. At each combined degree $d$ in $e$ all terms have the common power $z^{6-d}$, including explicit normal factors in corrections. Hence one may compare the homogeneous polynomials at $z=1$ without losing any coefficients.

For the trees use $K=k+he$, $L=l+je$, $q=-K-L-p$, and flow $Y=k+l+he$ from sphere to disk. The corrected sphere term before differentiating its coefficient is $-S_d(u,v,(q-p)\times Y;k,l,-Y)/4$. The cross product here denotes the vector dual of the wedge of two covectors in the chart volume. The primary sphere with corrected disk contributes
$$
 A\det(u,v,e\times Y)\det(e,Y,p).
$$
The two-disk terms, with signs $-1,+1$ at $(x,y)=(p,q),(q,p)$ respectively, contribute the signed sum of
$$
 \tfrac A2\big[\det(e,k,x)u(e)v(-L-2y)
             +\det(e,l,y)v(e)u(-K-2x)\big].
$$
These are the same tail-head contractions as in the [flat mixed calculation](../../physics/anomalies/ks-exchange/mixed-check.md), retaining all coefficient momenta.

The [symbolic replay](twistor.py) uses $k,l,p$ as the free frame, arbitrary $e$, both vector bases of the two transverse planes, and every coefficient in the three entries of $e$. Each term has one determinant after reducing the pair of volume contractions in the sphere tree, so the frame change removes a common determinant only. The full system gives
$$
 A=1/2,\qquad 3C-D=2 .
$$
For instance $u$ dual to $l$, $v$ dual to $k$, $e=a k+b l+c p$ gives coefficients $-1+(3C-D)/2$ at $a^2$ and $-2+(3C-D)/2+2A$ at $a^2b$. With $C=0$ the result is $D=-2$. Thus both the displayed disk and the corrected sphere $-\lambda^2(z^4S_0-2z^2S_2)/2$ are required in these representatives. Using the constant-background vertices alone leaves a nonzero answer.

The globally symmetric representative is also explicit here. Put $M_u=\partial u$ with the vector index on the left. By the projective coordinate formula,
$$
 (DP)^{-1}M'_{u'}DP=z^4\left(M_u+
 \frac{3u\otimes e-u(e)I}{z}\right),\qquad
 (DP)^{-1}(u'\otimes dz') DP=z^2 u\otimes e .
$$
The tensor $S_0$ is $\operatorname{Tr}(M_u[M_w,M_v])/2$ on polarized jets, and $S_d$ replaces $d$ of these matrices by their normal tensors. The identity terms drop out of the commutator trace. For $Z_d=z^{4-d}S_d\,dy$ one obtains
$$
 P^*Z_0=Z_0+3Z_1+9Z_2,\qquad
 P^*Z_1=-Z_1-6Z_2,\qquad P^*Z_2=Z_2 .
$$
Averaging $Z_0-2Z_2$ with its transform gives $Z_0+3Z_1/2+5Z_2/2$, which satisfies the same mixed equations. The corrected disk already glues pointwise. Its determinant differentiates $u(e)$ and one gauge field only in the fibre directions. Each of these derivatives picks up one extra factor $z$ besides the field factors $z^2,-z^2$, and the other gauge field contributes $-z^2$. The transformed coefficient $z^{-2}$ and Jacobian $z^{-4}$ restore precisely the factor $z^2$. The replay verifies the Jacobian derivatives, the full commutator transformation polynomial and all 20 mixed coefficient equations for both representatives.

Run `python3 twistor.py` with SymPy to compare to the [exact receipt](twistor.json).
