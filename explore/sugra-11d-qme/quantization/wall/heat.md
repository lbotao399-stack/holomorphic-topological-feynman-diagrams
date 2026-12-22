# One wall and the local consistency identity

Work on the lower half-space $x\ge0$ in the [slab convention](../../walls/slab.md), with five complex directions. Write $t=\rho$ for the coefficient of the wall gauge action. Use $B=\operatorname{Tr}_{\rm ad}/30$ on a single $E_8$. The leading wall interaction is $t W_0$ with the usual gauge cubic and
$$
 \int_{x=0}X^a\left[j_a-\tfrac16\operatorname{tr}(JX\,\partial_a JX)\right]\Omega,
 \qquad
 j=\tfrac12 B(A,\partial A),\qquad (JX)^a{}_b=\partial_b X^a.
$$
Here $A$ is the odd gauge field, $X$ the odd vector, $Y=\gamma$ the even bulk potential, $F=\partial Y$, and $a,b$ are tangent slots. The bulk and wall integrations use the full exterior product in the antiholomorphic and available real directions. The scalar pairing on the gauge field has inverse $t^{-1}B^{-1}$. Keep $\hbar/t^3$ fixed. Temporarily one may use nonzero scalar parameters.

For a bulk interaction $I$ and a wall interaction $W$ including their powers of $t$, there are two local defects. The interior defect $R$ is the [flat bulk contact](../scales.md). The wall defect $H$ uses the reflected heat kernel and has only $X,A$ inputs. Denote the pair by $\mathcal F(I,W)=(R,H)$. The two facts needed below are
$$
 \mathcal F'_{(I,W)}\mathcal F(I,W)=0,\qquad
 H_{\rm tree}(I,W)=
 \left.I\right|_{Y=\delta W/\delta X}
       +\tfrac12\{W,W\}_{\rm op}.                                      \tag{1}
$$
In the first term the substitution is in the holomorphic density, integrated at the wall. The open bracket uses the displayed inverse pairing and the [left derivative](../../walls/ward.md#an-endpoint-identity). Thus the initial substitution is
$$
 Y=t\left(j-\tfrac12\operatorname{tr}(JX\,\partial JX)\right),\qquad
 F=t\left(D-\tfrac12\operatorname{tr}(\partial JX\wedge\partial JX)\right),
 \qquad D=\tfrac12 B(\partial A\wedge\partial A).
$$
The factor three in the vector Euler derivative is the [cyclic identity](../../../type-i/gravity/wick.md#type-i-comparison). In particular all inserted $Y$'s have the same sign. The star with $w$ such insertions evaluates the polynomial itself, with no additional factor $w$.

## The contraction before strict restriction

For this proof take the free differential $d'=d_x+\bar\partial$ in the bulk and $\bar\partial$ on the wall. First use an unconstrained vector and its canonical potential, with absolute and relative normal boundary conditions respectively. In real degree zero these are Neumann and Dirichlet, and in degree one the two are exchanged. Include the holomorphic linear term among interaction vertices if using the full fields. For the strict calculation the vector and potential alone suffice, as proved below. No classical equation is required in defining the operations.

Use the product heat kernel, with heat time $u$. Include its time differential, so the kernel is $K_u-du\wedge P_u$ as in the [flat comparison](../scales.md#a-closed-family-of-heat-forms). In the complex directions, on a difference $z$, the form is a constant times
$$
 \exp(-z^{\mathsf T}\bar z/(4u))\,d^5(\bar z/u) .
$$
It has unit heat mass in the prescribed volume. The bulk edge has also a real factor. Write $x$ for its potential position and $x'$ for the vector position. With $k_u(r)=(4\pi u)^{-1/2}e^{-r^2/(4u)}$ this factor in the orientation with $dx$ first is
$$
 \sum_{\sigma=\pm1\,\text{ images}}
     k_u(x-\sigma x')\sqrt{u}\,d\left((x-\sigma x')/\sqrt u\right).
$$
Indeed the spatial form is $N_u(x,x')\,dx-D_u(x,x')\,dx'$ for the Neumann and Dirichlet kernels $N_u,D_u$. It vanishes on pullback at $x=0$ and gives the doubled kernel at $x'=0$. A wall gauge edge has just the complex factor. The signs in the Wick operators include the internal pairings, so the spatial top forms give the canonical contractions. The heat equations follow by direct differentiation. Equivalently the time part inserts the product gauge adjoint, with the sign fixed by $[d',\partial_{P_{\epsilon,L}}]=\Delta_\epsilon-\Delta_L$ for $P_{\epsilon,L}=\int_\epsilon^L P_u\,du$. Here $\Delta_u$ is the odd heat contraction, and $\partial_{P_{\epsilon,L}}$ the even contraction. In each operator an unordered pair is counted once. Integration by parts in the real direction gives no extra term in the kernel identity because one of the paired arguments is relative. For $d'$ on the *input action* the integrated bulk exterior derivative does give its tangential restriction to the wall. In the functional convention $d' f=-(-1)^{|f|} f\circ d'$ on linear functions, an even action gives the positive restriction at the lower end.

Define the connected operation at scale $L$ by
$$
 U_{\epsilon,L}(I,W)=\hbar\log
 \left(e^{\hbar\partial_{P_{\epsilon,L}}}e^{(I+W)/\hbar}\right).
$$
All limits will be coefficientwise on smooth compactly supported tests, including arbitrary form degrees in those tests. Use a formal count of vertices if necessary. A self-edge vanishes even on the reflected part. Its complex differential rows all pull back to zero on the diagonal, including after any holomorphic differentiation. The same holds for the heat mark. A vacuum contraction has no supply for the five common antiholomorphic differentials. One can discard constants.

## Bounds for ordered heat times on the half-space

Take a connected graph with $b$ interior and $a$ wall vertices, $c$ bulk and $o$ gauge edges, $e=c+o$ and loop count $l=e-b-a+1$. Write $u_1\le\cdots\le u_e\le L$ in one sector. Use
$$
 s_i=\sqrt{u_i/u_{i+1}}\quad(1\le i<e),
 \qquad r=\sqrt{u_e}.
$$
The time direction $r$ can equivalently be divided by $\sqrt L$. We prove bounded coefficients of the resulting forms, with almost everywhere limits at an isolated collapsing face. Smoothness of a moving integration cone is unnecessary.

In the complex block the [cycle-row calculation](../scales.md#smooth-sector-forms-with-arbitrary-exterior-fields) applies to **all** edges. For detail, ground a vertex and write $M$ for the edge-by-vertex incidence matrix with that column deleted, $C$ for a fundamental cycle matrix and $u$ for the diagonal matrix of heat times. The left inverse
$$
 T=(M^{\mathsf T}u^{-1}M)^{-1} M^{\mathsf T}u^{-1}
$$
is smooth on the closed sector in the ratios $s_i$. Indeed each term in the spanning-tree formula contains the product of the chord times. Divide by that product for the tree chosen greedily in increasing time. Each prefix has at least its nullity many omitted edges, so all ratios are monomials with nonnegative exponents, and the denominator includes one. In particular $(M^{\mathsf T}u^{-1}M)^{-1}=TuT^{\mathsf T}$ vanishes at $r=0$.

Fourier transform compact tests in the complex coordinates. For a holomorphic source column $\lambda$, the mean of $u^{-1}\bar z$ on the edges is $4y$, $y=T^{\mathsf T}\lambda$. There are no centered moments among antiholomorphic coordinates. The Gaussian has modulus at most one after normalization. Holomorphic derivatives on a kernel consequently multiply by the signed currents. For each complex coordinate the differential rows before the Gaussian integral are
$$
 u^{-1}(M\,d\bar z_{\rm vert}-du\,u^{-1}\bar z).
$$
Eliminate the relative vertex rows with $T$ and the cycle rows with $C$. The relative test substitution is $4T\,du\,y$. In the cycle rows use
$$
 y=y_0+C^{\mathsf T}J,\quad Cuy=0,\quad
 (CuC^{\mathsf T})^{-1} C\,du\, y=-dJ
$$
with a time-independent $y_0$. The cycle change absorbs precisely the remaining scalar determinant $\det(CuC^{\mathsf T})^{-5}$ from the five directions. The result uses five wedges of $l$ current differentials, smooth on the sector and independent of $r$. At $r=0$ all relative test substitutions vanish tangentially. The remaining bounds are polynomial in the Fourier variables.

For the real block expand the two image choices of each bulk edge. Let $G$ be the matrix of signed differences, with rows $x_i-\sigma x_j$ or $x_i$ at a wall end, on the $b$ bulk variables. Use $u_i$ for the time of that edge. The entire real product, up to its orientation and constant, is
$$
 e^{-|\chi|^2/4}\bigwedge_{i\ \mathrm{bulk\ edges}}d\chi_i,
 \qquad \chi_i=(Gx)_i/\sqrt{u_i}.
$$
The rank is $b$ if there is a wall vertex. Indeed every real component is then attached to the wall. Without one it is $b$ if there is a cycle with inconsistent signs and $b-1$ otherwise. In the latter case the kernel is spanned by a column of signs, determined from the value at any chosen vertex. These statements follow by solving the edge equations successively on trees.

Select independent real rows greedily in increasing time. Use their $\chi_i$ as integration variables $\xi_i$, retaining one unscaled vertex coordinate $y_*$ in the rank-$b-1$ case. Solving for the original coordinates gives
$$
 x=x_*+\sum_{i\ \mathrm{pivot\ edges}} v_i\sqrt{u_i}\,\xi_i
$$
for fixed columns $v_i$. Here $x_*=0$ at full rank and otherwise is $y_*$ times the kernel column. Every nonpivot $\chi_j$ is a linear combination of earlier $\xi_i$ with coefficients constant times $\sqrt{u_i/u_j}$. These ratios are smooth monomials on the closed sector. Use this as a change of variables of **differential forms**, retaining the orientation sign. The pivot differentials are $d\xi_i$, with no scalar Jacobian left over. All surviving nonpivot rows thus use derivatives of the smooth ratios. Test differentials use derivatives of the displayed formula for $x$. All coefficients are bounded by polynomials in $\xi$ times $e^{-|\xi|^2/4}$. If present, choose $y_*$ at a compact test vertex. More generally the range needed for $y_*$ is bounded by a constant times $1+\sqrt L\,|\xi|$ from any compact test in that component.

The half-space conditions are indicators of the linear inequalities $x_i\ge0$. At full rank divide each row by its largest participating $\sqrt{u_j}$. Its coefficients have limits with at least one nonzero coefficient. The indicators have limits except on a finite union of hyperplanes. At rank $b-1$, as $r\to0$ the limiting indicators allow $y_*>0$ only if all signs are positive. Mixed signs contribute zero by dominated convergence. For a positive-rank face with other times still positive, apply this argument to each shrinking component separately, keeping the other kernels smooth. Coordinates involving a center use the unscaled center in their inequalities. This proves the face limits without differentiating any indicator.

Consequently the unmarked integrals converge as $\epsilon\downarrow0$. With $r$ as the final time coordinate their top degree requires a $dr$, so every connected term with an edge tends to zero as $L\downarrow0$. This holds with a distinguished local insertion as well. To include additional kernels of positive time, regard them as smooth tests on the collapsing components. One can first localize all vertices in bounded sets. In the complex variables Fourier integration of each extra edge has a Schwartz factor, and the momentum constraints of the components are eliminated along a tree of extra edges, with one external test for the last constraint. In the real variables every extra kernel has a polynomial times Gaussian bound in the distance $|x_i-x_j|$, since $x_i+x_j\ge |x_i-x_j|$ on the half-line. Along a tree to a compact test or the wall this bounds all otherwise free center integrals by polynomials in the internal $\xi$'s. These estimates prove the same limits for fixed-scale contractions and products. No extension of the fields by a nonsmooth reflection is used.

## The common lower face

A term with one heat mark summed over edge choices is the restriction of time degree $e-1$ to $\prod_{i=1}^e s_i=\sqrt{\epsilon/L}$, with $s_e=r/\sqrt L$. The orientation is inward. For the component omitting $ds_j$, eliminate $s_j$ on this surface. The other coordinates range over the unit cube with product at least $\sqrt{\epsilon/L}$, and the orientation sign is $(-1)^{j-1}$. Thus bounded convergence gives the sum on the separate faces $s_j=0$. No codimension-two term is present. To see the sign independently of dimension, place each spatial form immediately before its letter contraction. The total degree of a time-dependent kernel together with that contraction is odd, and the propagator together with its contraction is even. The sign can be computed by keeping each spatial form with its letter contraction. For the term marked at $j$, moving the $du_i$'s past the earlier propagators costs no sign, and moving them past the marked block costs $(-1)^{e-j}$. The $e-1$ factors $-du_i$ give the resulting sign $(-1)^{j-1}$. It cancels the inward sign, giving the positive heat-mark sum. In a convention with the spatial forms separated from the contractions, reordering the latter supplies the same result.

In the interior of $s_j=0$, precisely the prefix of $j$ earliest edges collapses. Apply the preceding row calculation to each of its connected components, keeping all other edges smooth. The limiting inner time forms in each component are horizontal for its simultaneous dilation. For complex rows this follows from $Cuy=0$, and for real rows from their dependence on time ratios alone. At collapse no relative test differential contributes. Thus two or more components cannot fill $j-1$ time directions. One connected component remains. For it there are two cases.

* In the interior there is no wall vertex and all the real signs are direct. The common center is free. The real rows supply $c-b+1=l$ time differentials after the $b-1$ position integrations. The equation $e-1=6l$ gives the ordinary flat contact with all its center differentials and the original normalization. Odd $l$ gives zero by real reflection.
* At the wall the real rank is full, either by a wall vertex or inconsistent signs. The real rows supply $c-b$ time differentials. The degree equation and its equivalent form are
$$
 e-1=5l+c-b,\qquad b+o=5l+1 .                                      \tag{2}
$$
Every bulk test uses only its tangential value at zero, so every free relative potential vanishes. A component with no bulk vertex uses just the five complex blocks. A mixed-sign component with one real center has already been excluded by the shrinking of its allowed interval.

At a face, all momentum dependence of the contracted expression is polynomial in the complex holomorphic sources and incidence derivatives. This follows from the current substitution and the limiting scalar Gaussian equal to one. In particular the contact adds $5l$ holomorphic derivatives beyond the sum at the inputs, and has no external normal derivatives. A derivative acting on an exterior kernel is just the same current as for a test on that flag. Equivalently one may first expand each factor at the common point, using the ordinary product rule. This proves that the inner polynomial is inserted into the outer graph with every holomorphic derivative of that polynomial. A contracted edge with both ends at the same resulting vertex is zero. An outer edge incident to the collapsed wall vertex uses its pullback there. In particular if its inner flag is a relative potential, the contribution is zero.

The time sectors for an inner component cover all its projective ratios. Choosing its $b$ bulk and $a$ wall labels in a labelled expansion gives the factors $1/(b!a!)$ for it and exactly one distinguished insertion among the remaining labels. All unordered edge contractions are already counted once. For signs one may order the prefix first before taking this face. Reordering unmarked contracted edges is even in total, and the unique odd mark retains its parity on passage to the outer graph. This argument also applies to the separate term from $d'$ on a vertex, which is the wall contact of an uncontracted bulk density.

## The two identities

Let $U_L$ denote the limit of the connected expansion and write
$$
 \mathcal D_L(S)=d'S+\hbar\Delta_L S+\tfrac12\{S,S\}_L ,
$$
where $\{-,-\}_L$ is the bracket generated by $\Delta_L$. Commuting $d'$ through the Wick exponential at positive cutoff gives
$$
 (d'+\hbar\Delta_L)e^{\hbar\partial_{P_{\epsilon,L}}}
     = e^{\hbar\partial_{P_{\epsilon,L}}}(d'+\hbar\Delta_\epsilon).
$$
The product formula for $\Delta_\epsilon$ produces exactly the single heat mark. The preceding limit and the $d'$ term therefore give
$$
 \mathcal D_L(U_L)=U'_L\mathcal F.                                   \tag{3}
$$
The prime inserts one local bulk or wall density. These are identities for arbitrary inputs, including an odd insertion with an auxiliary odd scalar. Since $d'+\hbar\Delta_L$ squares to zero, $\mathcal D'_L(S)\mathcal D_L(S)=0$. Differentiate (3) in the odd direction $\mathcal F$. The second derivative $U''_L(\mathcal F,\mathcal F)$ vanishes by graded symmetry. Hence $U'_L(\mathcal F'\mathcal F)=0$. As $L\downarrow0$ the unmarked edges vanish and $U'_L$ tends to the identity. The bulk and wall densities are independently detected by tests away from and on the wall. This proves the Bianchi identity of (1), including mixed contacts that need not vanish individually.

At loop number zero, (2) gives either one gauge edge between two wall vertices, or a single bulk vertex joined to wall vertices by bulk edges. In the latter graph every wall vertex is a leaf because a bulk edge uses a potential end. At $x'=0$ the normal heat kernel is $2k_u(x)dx$. The scalar real part of an unmarked edge integrated in time is
$$
 f_\epsilon(x)-f_L(x),\qquad f_u(x)=\int_0^x 2 k_u(y)\,dy .
$$
This follows from the real time component of the kernel above. At the simultaneous lower collision the marked edge contributes $f'_\epsilon(x)dx$ and the others contribute $f_\epsilon(x)$. The upper subtractions vanish at that face. The complex integrations on the tree are unit heat masses and transfer all derivatives to the indicated wall sources. There is no complex time row on this tree. The scalar factor for each fixed mark at $w\ge1$ is
$$
 \int_0^\infty f'_\epsilon(x) f_\epsilon(x)^{w-1}dx=1/w .
$$
The sum over the $w$ possible marks gives one. Each unmarked edge replaces the even $Y$ by the even Euler derivative of $W$ in the odd $X$ on the wall. The heat mark carries the normal differential on the potential end, with the same positive orientation as $d'$ on the bulk density. More explicitly, on tangential test superfields put the boundary sources in increasing order after the bulk polynomial. Taking a wall Euler derivative supplies the left derivative in $X$ and the wall integral removes one odd exterior degree. Its output has the parity of the wall functional. Thus for even sources the outputs pass all preceding factors without a sign. The real part of a propagator has positive scalar sign in the above formula and the marked part inserts $dx$ on its left. This gives the positive substitution in (1). As a check the $X^2 F/2$ vertex supplies $+tD(X,X)/2$ on two gauge inputs, cancelling the open half-bracket $-tD(X,X)/2$. The $w=0$ substitution is precisely the boundary derivative of the bulk action. Terms with distinguished odd inputs follow by polarization with an auxiliary odd scalar.

## Strict restriction

All operations descend to divergence-free $X$ and bulk potentials modulo gradients. For the latter, choose integrated representatives invariant under exact shifts also with unconstrained $X$. Polynomials in $F$ suffice, besides the classical $YFF$ whose variation is a total derivative. Invariance of each vertex survives its polarized derivatives in other slots. A remaining gradient on an external or internal flag therefore vanishes after holomorphic integration by parts. Thus a vector divergence at any vertex is zero on an external transverse vector or transfers to a gradient on the other end of the closed edge. The difference and reflected kernels both have opposite holomorphic derivatives at their two ends. This proves independence of the representative modulo divergence and total derivatives. The same argument applies to inserting a strict-zero defect in the consistency identity.

For more detail, before integration an identity on the transverse jets is in the ideal of the vector divergences by quotienting the individual slots. After integration it is still a sum of those terms and total derivatives by right exactness of coinvariants for translations. This applies whether the other letters are potentials or field strengths. The graph outputs are invariant under the exact shifts by the same external-flag argument. For their next insertion one can keep them in potentials. For the field-strength representative at high weights use the [gradient comparison](current.md). For the actual density formulation, set the density variation and divergence to zero after calculation. No scalar-free interaction supplies a scalar potential flag. Every scalar-free density flag is thus external. An included $\beta\,\mathrm{div}\,\mu$ with its scalar flag internal could join a density, but its divergence either vanishes on the strict inputs or transfers onto a gauge-invariant vertex. This also applies with the wall term depending only on the vector and gauge field. In particular the interior operation on strict inputs agrees with the bulk operation used for the calibrated branch.

## Relative tests in the wall operation

Assume all new bulk interactions are killed by insertion of a constant $X$ and all new wall interactions by insertion of a constant $X$ or $A$, in the strict integrated sense. The exceptions are the initial cubics. We use positive jet representatives whenever this is required, by the [simultaneous comparison](current.md). Every graph with a higher marked vertex whose insertion is a total derivative or a divergence vanishes after summing the polarized flags, by the preceding argument. It remains to treat the initial cubics.

For gauge insertions into $\int X^a j_a$, integration by parts gives a divergence. Inserting a constant vector into the gravitational wall cubic is zero as well. On the two remaining opposite momenta $p,-p$, the trace of the two rank-one Jacobians contains both transverse factors $p(u),p(v)$. This is zero before any other tests, modulo divergence. A constant gauge insertion into the gauge cubic leaves the adjoint action. In the open tree bracket the sum of insertions gives the constant gauge variation of the opposite interaction and vanishes.

For the constant vector in $\tfrac12 X^a X^b F_{ab}$, let $v$ be its polarization. The resulting bilinear operation is transport by $v$ on the other vector, since the second term
$$
 v^a X^b\partial_aY_b-v^a X^b\partial_bY_a
$$
has a divergence after integration by parts. For $\int X^a j_a$ the same insertion is transport on the gauge field. In the tree wall operation, the gauge derivative of this last transport acts on all gauge inputs of the other wall interaction. The bulk transport acts on all its vector inputs with the same sign. Their sum is the total translation and vanishes. Equivalently, in the convention of the [two gauge inputs](../../walls/ward.md#an-endpoint-identity), the open left derivative sends $A$ to $-X^a\partial_a A$, while the bulk substitution sends $X$ to $-X^a\partial_a X$. Replacing the first $X$ in each expression by $v$ gives the same infinitesimal translation. In this tree check the Euler derivative of the initial wall interaction is also killed by a constant vector insertion, since $j$ has no $X$ and $\operatorname{tr}(JX\,\partial JX)$ differentiates both vector slots. The same test in the bulk tree bracket is the ordinary translation identity. Inserting a constant gauge field into the initial wall source changes $j$ by an exact gradient, which its bulk vertex kills.

Here is the positive-loop check. It applies separately to wall and interior contacts.

1. If the inserted bilinear vertex has one internal open edge, it is a bridge. That edge has time-independent current, is absent from all cycle rows and has no real row. If the inserted bulk bilinear has just one internal closed edge, the same holds for the complex rows. In the real block the real coordinate of that leaf appears only in its single row. Eliminate this coordinate first by that row. Its time differential cannot appear, since its position differential is required for the real integration and no other row involves that coordinate. Indicators can change the scalar integrand but supply no time differential. In the interior use a different vertex for the real center.
2. If the inserted bilinear vertex has two internal edges, both are open or both closed. In the latter case it is precisely the pairing of the absolute and relative fields with an intervening holomorphic transport. Integrate its position first in the leading contact, where the external inserted field is constant. A bulk vertex at a wall contact ranges over the full half-line in the rescaled position. An open one has no real coordinate. The composition of the two extended heat kernels has time $u_i+u_j$ including the time differential. Indeed the heat semigroup gives the spatial term, either single adjoint gives the same adjoint on the composed kernel, and the double adjoint vanishes by its square. For the half-line this is the absolute or relative de Rham heat semigroup with complementary dual kernel. The identity follows equally by the cosine and sine mode decomposition and the interchange of sine and cosine by the normal derivative. The holomorphic derivative commutes with the semigroup. For an adjoint gauge insertion its constant matrix commutes with the gauge-paired kernel. Thus the result has no dependence on the split between the two adjacent times.
3. In either case one time direction is absent, in addition to the common dilation direction of the leading form. Hence time degree $e-1$ is impossible. For the second test, the direction varying the split is independent of dilation even if these are the only two edges. For the first test there is at least one other edge in a nonzero positive-loop graph. At a wall contact with only bulk vertices one can perform the composition before expanding images. The tangential test fields have no real differentials, so a rank-$b-1$ term is already zero on its $b$ position differentials. At full rank the real integral at each fixed positive time is Gaussian. These observations justify use of the entire half-line in that test.

This proves the constant insertion conditions, including the possible appearance of an unmarked bivalent bulk vertex between an interior and a wall vertex. It does not require vanishing upon inserting a linear vector. That extra equation is not used in the wall calculation.

## Solving the equations in the order detected at the wall

Count $h$ vectors, $w$ bulk potentials and $q$ gauge fields. Let $n$ be the exponent of the inverse determinant. Holomorphic derivative counts include the derivative extracting each field strength. The following gradings make the first equation in (1) triangular.

| Input or defect | Length equation | Holomorphic derivatives | Power of $t$ |
|---|---|---|---|
| Bulk input | $h+2w=2n+4$ | $5n+h-w$ | $h+w-3$ |
| Wall input | $h+q=2n+3$ | $5n+h$ | $h+q-2$ |
| Bulk defect | $h+2w=2n+5$ | $5n+h-w$ | $h+w-4$ |
| Wall defect | $h+q=2n+4$ | $5n+h$ | $h+q-3$ |

The initial wall and the vector bulk cubic have $n=0$. The form cubic has $n=1$. This filtration differs from perturbative degree in $t$. In particular a bulk term with $w$ field strengths and exponent $n$ enters the wall equation at $n$ regardless of its individual power $2n+1-w$ of $t$.

In an interior contact $b=5l+2$, $c=6l+1$ and $a=o=0$. Each edge removes one vector and one potential. The output has
$$
 h+2w=2\sum_{i\ \mathrm{vertices}} n_i+4b-3c
      =2\left(l+\sum_{i\ \mathrm{vertices}} n_i\right)+5 .
$$
For a wall contact all potentials are used by bulk edges, so $c$ equals the sum of input potential counts. Thus
$$
 h+q=2\sum_{i\ \mathrm{vertices}}n_i+4b+3a-3c-2o
     =2\left(l+\sum_{i\ \mathrm{vertices}}n_i\right)+4 ,
$$
using $c+o=b+a+l-1$ and (2). Derivatives add with $5l$ extra, while the power of $t$ acquires $3l-o$ from loops and inverse open pairings. These give exactly the last two rows. In either operation
$$
 n=l+\sum_{i\ \mathrm{vertices}} n_i .                               \tag{4}
$$
For a distinguished defect insertion the same rule holds, increasing the output length equation by one. In particular a fixed $n$ has finitely many contact graphs. All interaction valences are at least three, so their number is bounded by the external arity plus twice the loop count minus two.

Fix solutions through $n=1$, where the Chern–Simons density $YFF$ requires the separate wall calculation. For $n\ge2$ add inputs polynomial in $F$ and positive in $X$, or wall inputs positive in $X,A$. This is compatible with all insertions by the preceding test. Suppose all lower $R,H$ vanish. At order $n$, (4) leaves in (1) only a single defect in a tree, with all other inputs of order zero. The boundary equation is the sum of

* the evaluation of $R_n$ at $Y=t(j-\operatorname{tr}(JX\,\partial JX)/2)$,
* the gauge variation $d_g H_n$ from the leading open cubic, with $d_g A=A^2$,
* the vector variation of $H_n$ from the wall gauge transport and the bulk vector cubic.

The last term raises the number of vectors by one. The gravitational shift in the first term raises it by two or more whenever used. This assertion needs only the relative coefficients in the tree formula. One can always fix the common sign on an odd insertion by putting its auxiliary odd scalar first.

Proceed in increasing vector count $h$. Assume both defects at $n$ have been removed at all lower counts. The current term at count $h$ in the wall Bianchi equation is exactly $R_{n,h}$ with $F$ replaced by $tD$, where $R_{n,h}$ denotes the component with $h$ vectors. It equals a gauge boundary, up to sign. The [current injection](current.md#independent-injectivity) therefore implies $R_{n,h}=0$ on arbitrary five-dimensional inputs. For this test $w=(2n+5-h)/2$ and $h$ must be odd. The largest $w$ is $n+2$. At empty wall slots a missing gauge term is zero, so the same argument applies.

It follows that $H_{n,h}$ is $d_g$-closed. Use the [colour comparison](current.md) at $q=2n+4-h$ gauge slots. At the indicated weights it gives a primitive on the wall plus a polynomial in freely varying closed two-form currents $D$. The latter case requires $q=2w$, hence $h$ even. Subtract its lift $D\mapsto F$ by adding a bulk vertex with the corresponding negative coefficient. Indeed
$$
 t^{h+w-3}\,t^w=t^{2n+1}
$$
is exactly the wall defect power. Subtract the gauge boundary by the wall primitive with its required sign. The resulting $H_{n,h}$ is zero. The extra terms from these changes at $n$ have strictly higher vector count. In particular the only bulk variation of the new bulk vertex at this order is its bracket with the vector cubic, increasing $h$ by one. The lower orders and the counts through $h$ in $R_n$ consequently remain zero. In the last step $h=2n+5$ only the bulk test is needed.

This constructs both equations through $n=5$ from the stated initial solution. For example the bulk component with eleven vectors and one potential is tested at $n=4$. The conclusion uses the auxiliary bulk coefficients, including those with an even number of potentials, which the wall recursion is free to choose. Comparing this series to a prescribed branch in powers of $t$ is a separate step. To continue at larger $n$ one needs the corresponding gauge comparison for the actual higher wall anomalies. Neither the heat identity nor the triangular rule assumes a stable colour decomposition beyond the indicated range.

## Checks

Run `python3 -IB heat.py | cmp - heat.log` here. The [replay](heat.py) checks the inward orientation at each ordered heat mark through fifty edges, the normal-mode adjoints, the radial product rule under independent changes of edge scale, and the signed row elimination on 4,485 sectors. It also checks both degree equations with one distinguished insertion through twelve loops. The face estimates and the identities for arbitrary graphs are the arguments above.
