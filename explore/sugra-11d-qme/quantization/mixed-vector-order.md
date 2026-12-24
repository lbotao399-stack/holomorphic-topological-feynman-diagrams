# Vector count in the rooted equations at a three-square pencil

Let the calibrated strict interaction solve the bulk equations through order $m$. Consider its [grounded linearization](grounded-contact.md) on cochains, with the base interaction unshifted by frame forms. After any global frame operations on the input, use the [fixed three-square frame](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient), retaining the torus ghost and support in the last constant $f=Y_{0,1}$. There is a regular transfer through order $m$ in which **every term increases the number of scalar vector letters by at least one**. The assertion includes the order-three two-loop contact and its higher iterates. It applies also near the mixed representative $l=Y_{1,1}=1$, with $t=Y_{0,2}$ regular.

Here the two vector families $A,D$ are exterior and the form coefficients $Y$ commute. The square of the transferred operator vanishes through the solved order. At order zero the comparison is the ordinary fixed-frame projection. Consequently a first omitted defect of a positive-order input can be tested with this transfer. There is no assertion that the undeformed projection itself intertwines the higher terms.

## A one-direction estimate on the ambient jets

Split off $z$ and write $d_\perp,E_\perp$ for the differential and Euler field in the four horizontal variables $x^1,x^2,x^3,y$. Use independent coordinates for the divergence-free vectors $X$ and closed two-forms $F$. The following costs are assigned to coordinate letters, independently of Taylor order.
$$
\begin{array}{c|c|r|r}
 \text{independent field}&\text{lift}&q_z&\text{cost}\\\hline
 R& dz\wedge d_\perp R&1&0\\
 U&U,\quad \operatorname{div}_\perp U=0&0&1\\
 G&d\beta,\quad d_\perp G=0,\quad\beta=\iota_{E_\perp}G/(k+2)&0&2\\
 a&a\partial_z-(\partial_z a)E_\perp/(k+4)&-1&3
\end{array}                                                     \tag{1}
$$
In the last two rows $k$ is horizontal polynomial degree in $G$ or $a$, and $d$ is the full exterior derivative. The scalar $R$ has zero term of horizontal degree zero. To recover the independent variables, read $a=X^z$ and $G=F_{\perp\perp}$, then subtract the indicated lifts. The remaining mixed form determines $R$ by horizontal radial integration, since $\iota_{E_\perp}\beta=0$. The cost is $1+\mathbf 1_F-2q_z$. Under coordinate scaling of $z$ alone the geometric weight before the half-volume correction is $q_z$ plus Taylor degree in $z$, including on the compensating terms of the lifts.

Write an operator with coefficients on the left. For one coefficient subtract the labels differentiated at the root from the external labels supplied by the coefficient. Write $\Delta$ for this difference, $w$ for form count and $D_z$ for the sum of Taylor degrees in $z$ on the independent labels. At perturbation order $j$ the [ordinary degree and principal weight increments](grounded-contact.md#grounding-at-the-insertion) are $2j+1,10j$. On a monomial of $N$ fields with total derivative order $p$ counted on vectors and potentials, the principal weight and total geometric weight before volume correction are
$$
                    2p-2N-w,\qquad p+2w-N .
$$
Their difference after halving the first is $5w/2$. Special-linear equivariance therefore gives
$$
                  \Delta q_z+\Delta D_z=j+\Delta w/2.
$$
The splittings in (1) respect all the diagonal weights used here.

For an original rooted contribution of loop number $2s$ one has
$$
                  \Delta D_z\ge 2s .                            \tag{2}
$$
Indeed the [cycle formula](scales.md#smooth-sector-forms-with-arbitrary-exterior-fields) uses $2s$ rows of $dJ$ in direction $z$ on the collision face. Each contributes one factor linear in the ungrounded $z$ momenta. Every derivative of order $v$ in $z$ on a contracted root label requires at least $v$ further powers of these momenta. The currents are linear combinations of the sources at the other vertices, and uncontracted root factors do not enter. In detail, root $R$ uses the mixed form, whose potential expression has either a horizontal derivative or an extra $z$ derivative. Root $G$ is read horizontally, and extracting $U$ may add a derivative of $X^z$. None subtracts a $z$ derivative. On the external side use potentials $-R\,dz$ and $\beta$ for the form lifts and the displayed vector lifts. The radial operations are horizontal and the compensating vector term only adds a $z$ derivative. Thus no external $z$ momentum is used up in passing to the independent labels. This proves (2) term by term after expansion in Taylor jets. For trees it follows by the same root test or by prolongation. The current substitution here concerns the local contact, where the scalar Gaussian is one.

The change of total cost is consequently
$$
     \Delta C=2j+1+\Delta w-2\Delta q_z=1+2\Delta D_z
                                        \ge 1+4s .                 \tag{3}
$$
Translate the origin to $F=dz\wedge dq$, where $q$ is half the sum of the three $x$ squares. The translated coefficient has cost zero, so (3) still holds. Only the inequality in (3) will be used after nonlinear coordinate changes.

## Linear comparison at minimum cost

For a filtered pair contraction to lose only one unit of cost, the part of the linearized differential of cost increase one must already have the right homology. On tests the arrows decrease cost by one. At every fixed $z$ power they are, up to orientation,
$$
 a\longmapsto d_\perp a\wedge dq,\qquad
 G\longmapsto (dq\wedge G)^\sharp,\qquad
 U\longmapsto Uq\pmod{\mathbb C}.
                                                               \tag{4}
$$
Here $\sharp$ inverts contraction into the horizontal volume. These are the linearized transport and square-of-form equations at the translated point. In particular the $z$ derivative of the vertical action contributes to higher cost only. All functions in (4) are horizontal Taylor series. The homology consists of $a(q)$, zero, $D(q)\partial_y$, and functions of $y$ modulo constants, in that order.

For the first and last terms use the rotations of the $x$ variables. The first kernel is independent of $y$ and rotation invariant. The last image is exactly the ideal of $x^1,x^2,x^3$, since any expression in this ideal is $Uq$ after choosing the three $x$ components and correcting the divergence by integrating the fourth component in $y$.

For the second term, exterior multiplication by $dq$ has exact Koszul complex in degrees below three, by the three regular coordinates and the additional zero component. Write $G=dq\wedge\alpha$. Then $dq\wedge d_\perp\alpha=0$, so $d_\perp\alpha=dq\wedge\beta$. By downward reduction of homogeneous degree, $\beta=d_\perp v+b\,dq$. In fact the same equation holds for $\beta$ with the next one-form of degree two lower, and a closed one-form is exact. Thus $\alpha+v\,dq$ is closed, giving the required primitive for $G$.

For the third term write the closed three-form of $U$ as $dy\wedge\eta_2+\eta_3$ with the $\eta_i$ in the $x$ variables. The kernel condition gives $dq\wedge\eta_2=0$, hence $\eta_2=dq\wedge\alpha$ in the three-variable Koszul complex. Subtract $dq\wedge d_\perp\beta$ with $\partial_y\beta=-\alpha$ to remove this component. The remaining $\eta_3$ is independent of $y$. Its quotient is by the three-variable forms $dq\wedge d_x\beta$ since one may restrict any further relation to $y=0$. Their coefficients span the rotation derivatives, leaving the rotation invariants.

These three homology families are exactly the linear terms of the [nonlinear scalar lift](odd/regular.md#the-scalar-differential) with the torus letter retained. Give $A,D,Y$ costs $3,1,0$. Restriction to this lift preserves the filtration. The vertical vector contains only $A$ times functions of $Y$, the horizontal vector is linear in $A,D$, and the horizontal two-form vanishes. Scalar sections of the same costs are obtained by reading $X^z,X^y$ at $y=0$ and projecting to radial invariants, and reading the deviation of $R$ at $x=0$. In particular the higher-cost linear arrows do not kill any family in (4).

## Splitting the pairs before taking residues

Choose linear pairs for (4) on coordinates. Take first members vanishing on the nonlinear lift, subtracting their restrictions pulled back by the scalar sections when needed. The kernel of the leading linear projection is already the sum of the linear pairs, so the leading basis remains invertible. Use the actual classical differential $Q$ for the second members. Their cost at the leading linear step exceeds the first cost by one. The substitution and inverse preserve the filtration by (3) at $j=0$, first by the triangular linear changes and then by formal inversion.

For the supports use the [three-square choices](quadratic/regular/frame.md#eliminating-pairs-with-rotation-curvature) at zero auxiliary argument. The three constant $dz\wedge dx^i$ coordinates of cost zero pair with translations of cost one. The six horizontal constant forms of cost two are partners of rotations and shears of cost one. In the first jet there are fourteen mixed scalar-potential coefficients and twenty-six horizontal closed-form coefficients in (1). The former leave two independent $Y$ coefficients. Of the latter four occur as $d_\perp a\wedge dq$ from horizontal linear $a$. The other twenty-two pair with horizontal quadratic vector ghosts of cost one. Their first members can be chosen without a rotation scalar, since rotation-invariant closed two-forms use only $dz,dy,dq$ and wedge to zero. The six linear ghosts also vanish on the scalar lift. Thus the supported choices agree with (4). The remaining pairs are ordinary. The even supported partners together with the remaining original $dz\wedge dy$ coefficient generate the original support up to radical by the [invertible blocks](mixed-support.md#the-supported-pairs-at-the-fixed-representative). This keeps the term $F_0\wedge F_2$ in the normal equations.

Split $Q$ as the tensor sum of the pair differential and the scalar differential, fixing the pairs. As in the [regular splitting](mixed-uniform.md#3-localization-after-eliminating-every-jet-pair), correct the scalar sections by increasing pair count. The error at its first positive pair count is a closed derivation with values in the pair ideal. Its coefficients gain at least one unit of cost and sending $Qp$ to $p$ divided by total pair count loses one. The resulting change and its inverse thus preserve cost. The correction fixes the quotient by the pairs. These constructions preserve both compensated gradings $S,P$ and excess with the usual differential shift. On each fixed Taylor block the linear bases are finite, and at fixed deviation degree the excess bounds the Taylor orders in every substitution.

Apply the [regular operator contraction](origin/plane-transfer.md#transfer-by-regular-operators) to all pairs, still before taking Laurent rows. Count pair variables and their derivative symbols together in a normally ordered operator. The homotopy reverses the pair arrow on variables and the dual arrow on derivatives with the graded signs, divided by positive pair count. It preserves differential order and loses exactly one unit of cost on each nonzero reversal. At order $j$ the sum $E_j$ of terms involving the pairs is closed under commutator with $Q$, since the lower coefficients are already independent of those pairs and the grounded square vanishes. Conjugation by the exponential of $\lambda^j$ times its homotopy removes $E_j$.

Track the sum $s$ of the half loop numbers of the original rooted factors in each expanded term. This is a bound on the expansion only. Closedness was used on the full $E_j$, with no separate identity required for each $s$. An operator of tag $s$ obeys (3) and has differential order at most $2s+1$ initially. Its homotopy gains at least $4s$ and has the same order bound. A commutator of orders $u,v$ has order at most $u+v-1$. Thus conjugation preserves both inequalities for the remaining differential with tags added. The argument is coefficientwise through the solved prefix, using the finite number of jets at each fixed precision and root tuple.

## Scalar count and the support maps

In a transferred term let $r$ count the scalar vector derivatives and $v$ the scalar vector letters in its coefficient. All form coordinates cost zero and a vector costs between one and three. Hence
$$
             1+4s\le3v-r,\qquad r\le 2s+1,
       \qquad 3(v-r)\ge1+4s-2r\ge-1 .
$$
The difference is integral and odd. Therefore $v-r\ge1$. In particular the bound holds even when the root uses its maximal number of contracted flags. Differentiating a scalar pole preserves the same estimate.

For clarity, the corrected scalar coordinate $f$ need not equal the last original support coordinate away from the pair quotient. Extend the regular conjugations to denominators in the original support by the finite-order quotient rule. Use the equivalent support sequence consisting of the even supported pair members followed by that last original coordinate. First take the all-negative Laurent row in the even pair members, leaving the last localization complex in place. This order is valid by exactness of localization and the independent regular pair coordinates. Project the ordinary pairs to zero. The image of the last coordinate is now $f$ plus a term in the supported pair ideal. That ideal acts locally nilpotently on the Laurent row, since the even variables kill every term to sufficiently high power and the odd variables are finite in number. Inverting the last coordinate is therefore canonically the same as inverting $f$, by finite expansion on each Laurent word. These maps intertwine the split operators. In particular the identity on the row extends to localization by the differential-operator rule on either presentation. Now projecting each supported pair onto its odd-over-even residue leaves the scalar complex with support in $f$. The order-zero map is precisely the classical comparison. This argument uses finite pole orders at each perturbative order.

At given weights the scalar coefficients are polynomial in $l$ by [the finiteness of the scalar weights](mixed-three-square.md#an-absolute-scalar-complex-with-one-supported-coefficient), also for each fixed derivative tuple. Thus one may continue the scalar equations to the completion at $l=1$. At order zero this computes the [same restriction](mixed-three-square.md#returning-to-the-mixed-representative) as the mixed chart. One can test the perturbed equations here before removing any further pairs. The supported pair $f,\delta f$ adds one vector letter relative to the mixed chart. The pair $l-1,\delta l$ and all remaining ordinary scalar pairs have no count shift. The classical differential raises vector count by one, so primitives of a homogeneous boundary can be taken one count lower. Equivalently a further transfer to mixed coordinates preserves the bound, since each pair homotopy lowers count by one between insertions that raise it by at least one.

For instance take the [unary input](mixed-uniform.md#2-a-supported-unary-lift-and-the-second-frame) of degree $a=5$ or $9$. At order $i$ put $T_i=2i-3$. In mixed coordinates its counts are zero modulo four and its excess is $4T_i-3+a$. The count-zero kernel is empty at this positive scaling by [localization](mixed-physical.md#the-three-tests). To remove count five of its first defect at order $k$, it now suffices to remove count four of its successive closed inputs through $k-1$. Subtract each primitive by the full differential, retaining all induced later terms. Its square vanishes through $k$ on these positive-order primitives. The input then starts at count eight and cannot give count five. This criterion alone does not assert that the required count-four groups vanish.

Run `python3 -IB mixed-vector-order.py | cmp - mixed-vector-order.log` for the linear and filtration checks.
