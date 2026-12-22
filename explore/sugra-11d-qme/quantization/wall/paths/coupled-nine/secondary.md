# The sourced doubleton in two successive contacts

Work at determinant nine with the [single triple](../oriented.md#the-two-tangent-operators) at five vectors and six metric currents. We prove a statement about its **joint insertion** at eleven. We assume the four-spinor source has the undifferentiated doubleton representative below, with its metric completion. The proof does not require a point primitive of the triple itself.

## The sourced coefficient

Write $F=\partial A$ for the skew first jet, $Q=[\Psi,\Psi]/2$ for the spinor bracket, and use $c=1$ as in the tangent calculation. In this note $[\dots]_{4}$ means the symmetric fourth vector trace with the displayed coefficient order and exterior products. The original coefficients $\alpha,\omega,\eta$ are respectively spatial forms of degrees one, two and three with six, five and four vectors. They are differential polynomials on six free two-forms $D$. The coefficient equations are
$$
              \nabla\omega=\partial\alpha,\qquad
              \nabla\eta=\partial\omega .                             \tag{1}
$$
The second equality is the additional hypothesis. With $P=\int\alpha\wedge[F,F,F,F]_4$ the triple and the doubleton are
$$
    Z=-4\int\omega\wedge[Q,F,F,F]_4,\qquad
    C_\eta=6\int\eta\wedge[Q,Q,F,F]_4 .
$$
Indeed the even gradient $F_\omega$ of the tangent calculation gives
$\langle\Psi,\rho(F_\omega)\Psi\rangle=-\langle[\Psi,\Psi],F_\omega\rangle$.
The odd gradient for $\partial\alpha$ gives the opposite sign. When $\beta$ substitutes $Q$ in the explicit letters of $Z$, passing the odd $\omega$ contributes a minus. Thus
$$
 \beta_F Z=12\int\omega\wedge[Q,\partial Q,F,F]_4
           =-6\int\partial\omega\wedge[Q,Q,F,F]_4.
$$
The two $Q$ entries have equal derivative contributions and $\partial F=0$. This cancels $d_S C_\eta$ by (1), with the abelian-spinor differential now on four spinors. Complete every $D$ in $Z$ to the skew plus spinor metric current. Denote its additional four-spinor coefficient by $C_D$. Metric covariance gives $d_S C_D=-\beta_D Z$. Set $C=C_\eta+C_D$. In particular a loop can cut a differentiated metric slot in this calculation.

Let $V$ be the pure output of the first hexagon on $Z$, and $S$ the two-spinor output of the first hexagon on $Z+C$. Denote the pure hexagon on a two-spinor input by $B$. We use the formal scalar spin trace of dimension $128$, the same normalization on each loop and all placements of the marked flags. In the [two-spinor filtration](../spin-reduction.md#the-two-filtrations), $L=2a+m+l$ for $a$ cycles, Clifford degree $2m$ and symbol order $l$. There is a formal two-spinor cochain $J_*$ such that through five vectors
$$
       S=d_S J_*+Q_*\pmod{L<17},\qquad
       [\pi_j B J_*]=0,\quad j=11,12,13,                             \tag{2}
$$
Here and below the first equation also takes the quotient by terms with an intact cyclic degree-four factor. Such a factor persists under $d_S$ and the second spinor contact. The remainder $Q_*$ is an undifferentiated exterior triple with eight free two-form currents at four vectors. In particular $\pi_j B Q_*=0$. Here $\pi_j$ selects exactly $j$ cyclic Lie-degree-two factors. Changing the overall source sign changes both terms on the right of (2).

The actual first tree on $Z$ simply changes $Q_*$ in this quotient. Its insertion on a vector of $\omega$ gives the same triple with the two added currents. A gravitational substitution reaches at most seven currents. The first tree on $P$ retains the fourth trace. Through five vectors all other marks from $P$ and its quadratic metric completion have too many vector inputs for a first loop. In the first pure output the only contribution of $Z$ is $V$. Below we also give the bound for the direct second contact.

## Independent differential operators

First use the auxiliary version of (1) with two independent fields $K_2,K_3$. The field $K_i$ is a multilinear differential operator in six closed two-forms with values in spatial $i$-forms, of the parity and vector count $7-i$ of the coefficient it replaces. Its coefficient jets are free. Give it the natural transport of an operator, differentiating both output and arguments. In addition prescribe
$$
                \nabla K_2=0,\qquad \nabla K_3=\partial\circ K_2.       \tag{3}
$$
The exterior derivative on the right differentiates the entire value, including the input jets. Take a finite order bound on $K_2$ covering the given operator and allow one order higher on $K_3$, enlarging the latter bound if necessary. The transport respects these bounds because Lie differentiation commutes with its principal transport term on each input. The extra term in (3) squares to zero and is natural under transport. Write $d$ and $d_S$ also for the differentials with these spectators.

In the formulas for $Z$ and $C$ use $\omega=K_2(D,\ldots,D)$, $\eta=K_3(D,\ldots,D)$. All six metric currents inside these expressions are dynamical. The coefficients $K_i$ have no gauge or spinor slots. The resulting insertion has zero differential through four spinors, by the preceding calculation and (3). Use $h=7-i$ for its assigned vector count and $v$ for the number of explicit vectors. We make the auxiliary calculations for **all** $v$. Substitution of the actual operators in a cochain linear in $K$ intertwines these differentials through five total vectors. Indeed the only discrepancy is $\partial\alpha$ on $K_2$, already of degree six. This includes terms with spatial derivatives of the operators.

## The differential of the first loop

For the auxiliary source, modulo $L<17$ and terms retaining a fourth trace, the entire $d_S S$ lies in the subcomplex of single triples with eight currents.

To check this, first hold the coefficients $K_i$ fixed in the heat identity. In the [first derivative equation](../spin-contact.md#why-the-identity-is-formal) take two external spinors. The Hessian against the order-one defect uses the pure and two-spinor parts of that defect, which vanish in the scalar formal calculation as in the [second derivative proof](../second-contact.md#the-hessian-terms). The Hessian against the order-zero spinor Jacobi tensor can use only $Z$. The Jacobi vertex and $Z$ must both have two spinor flags on the cycle. Between them there are at most four ordinary spin actions and the single spin action at $Z$. After skew projection the Clifford degrees are $2,6,10$. In these degrees the [Jacobi contraction](../four-spin/jacobi.py) gives
$$
          128\mathbf1_{k=2}+16-(16-2k)^2=0,\qquad k=2,6,10 .
$$
This calculation uses the scalar and crossed terms before any relation on external skew matrices. Clifford multiplication of basis indices gives the same contraction on formal exterior words by antisymmetry. A tree cannot consume the requisite spinors. This removes the Hessian terms.

All first-loop contractions agree with the actual chiral ones on evaluation. A closed spinor loop at the four-spinor mark can contain one internal spin action there and at most five more. A crossed contraction leaves an open Clifford word on the remaining pair, so it needs no chiral trace substitution. These observations also apply to the differentiated pair in $C_D$.

Restoring the differential on $K$ commutes in the graded sense with the first loop because the mark is differentiated only in the gauge and spinor arguments. The trees on the auxiliary input itself are zero because there are no explicit vector arguments. The only change in the two-spinor identity, besides $\beta V$, can therefore come from a tree acting on the differential of $K_2$. This replaces the transport vector in the Lie derivative of the operator by the tree vector. In the piece with two added metric currents that vector $R$ is the prescribed multiple of the volume dual of $D\wedge D$. Hence $\iota_R D=0$ by the alternating six-index identity in five dimensions, and $\mathcal L_R D=0$ by closedness. The resulting operator variation is $\mathcal L_R\omega$ on the coefficient of the original triple. It has eight metric currents. With fewer added currents, the triple has $L\le15$. The extra differential from $K_3$ in (3) has four spinors and gives no such tree. This argument only uses membership in the indicated subcomplex for the tree correction.

For $V$ the spin trace of the triple and at most five skew actions gives at most three cycles besides the six untouched currents. With eight or fewer total cycles its spinor bracket variation has $L\le15$ after integration off the bracket. At nine cycles all five skew actions are necessary. By the [circle formula](../four-spin/README.md#the-first-spinor-loop) the trace pairs the path with one first jet and the other four letters into two pairs. The first pairing is symmetric on all four colours by cyclicity. The odd first jets therefore alternate on all four spatial positions and give an actual $C_4$. The other pairs give $D$'s. Thus $V$ at nine cycles is a one-form times $C_4$ with eight two-forms. Varying that fourth trace and integrating off the bracket gives a single exterior triple with eight currents. Varying one of the metric pairs retains the fourth trace. This proves the assertion on $d_S S$.

## The second pure contact

In the same auxiliary complex one has
$$
                    \pi_j B S=0,\qquad j\ge11 .                     \tag{4}
$$
The four-spinor part contributes zero by interchanging the two disjoint marked spin pairs. The integrations of the two oriented simplices are independent, even when their variables enter the differentiated metric pair. The exchange interchanges two odd operations on the antisymmetrized four-spinor vertex. For closed Clifford index cycles use the same scalar trace on both sides of this interchange. Equivalently polarize the four slots first and then exchange the pairs, an even permutation of those slots. This step includes every Hessian placement.

For $Z$ use the [second derivative identity](../second-contact.md) with $K_2$ held fixed. The direct second derivative on a pure output could consume the two spinors only in a theta. Its scalar projection has at most ten cycles. In the [two-arm bound](../theta-contact.md#the-two-spinor-arms), the bivalent spinor mark has at most six spectator currents and one path together with at most seven other actions, giving at most four further cycles. At a trivalent mark the skew cut on the triple can split one spin-trace cycle, giving at most $6+3+1=10$. A cut on a two-form leaves only five spectators. This reasoning also holds on the differential of $Z$ with coefficients fixed. That differential acts by transport on the coefficient, keeping the single triple and the same six current arguments. No derivative of the spinor pair remains after using covariance.

In the composition of first derivatives the other contribution is the pure contact on $V$. Its skew loop gives at most $9+1=10$ traces. Its tree adds at most two traces, and at nine input traces it retains the fourth trace just proved. This proves (4) by the second derivative identity. Holding $K_2$ fixed permits arbitrary coefficient momentum in the two-loop calculation. There is no need to differentiate a projected identity after substitution of the actual $\omega$.

For the original $P$ at six vectors the direct second contact has zero projection through five vectors. Trees and one-loop open forests retain a fourth trace, and the theta cannot reduce the number of vectors. The same vector bound excludes the quadratic metric completion of $P$ in the theta. The estimate just given for $Z$ allows its actual vector arguments as spectators. A four-spinor mark cannot enter the direct second pure output.

## The primitive of the first source

Use the quotient by $L<17$ and by an intact cyclic degree-four factor. The subspace of undifferentiated spinor pairs with exterior triples or quintuples and metric currents, without singleton paths, is a subcomplex. Its differential is transport, including (3). By the [singleton comparison](../spin-reduction.md#removing-the-spinor-derivatives) its inclusion computes cohomology. Indeed after taking the symbol order, positive gauge splitting computes the exterior paths and cycles. The extra leading first-jet operation is contracted by replacing a singleton by a spinor momentum. This leaves the cutoff and all independent coefficient operators untouched. The additional differential (3) is triangular in the two kinds of operators. Thus the same comparison holds with those coefficient jets by filtration. We have used the full formal two-spinor module here.

Since $d_S S$ lies in the subcomplex, acyclicity of the quotient by the subcomplex gives the first equation of (2). To identify the remainder, let $q$ count skew letters, $s$ metric cycles, $b$ triples and $c$ quintuples. At zero symbol order $b+c$ is odd, and
$$
      q=23-h-v=2s+3b+5c,\qquad
      2\le 2b+4c=q-L\le6-h-v .
$$
For $h=5$ this is impossible. At $h=4$ it requires $v=0$, $b=1$, $c=0$ and $s=8$. The contact on this last term could reach eleven cycles only by pairing its triple with a single additional skew matrix, giving a symmetric fourth trace. Consequently $\pi_j B Q_*=0$ for $j\ge11$. The cycle bound on the two-spinor contact gives zero at $L<17$ since
$$
          a+\lfloor (m+5)/2\rfloor\le\lfloor(L+5)/2\rfloor .
$$
Together with (4) this shows
$$
                      d\,\pi_j B J_*=0 .
$$
Indeed $dB+B d_S=0$ for this component of the first derivative identity. The transported coefficient differential commutes with contraction with the graded signs, because the spinor loop never cuts a coefficient jet.

## A determinant-three point calculation

Take the pure gauge differential first on the last closed expression. In the component with $j$ cyclic degree-two factors its cohomology is represented by $j$ closed two-form currents at gauge degree $2j$. There is one free coefficient jet in each term. Integrate off that jet, leaving the point calculation on the undifferentiated operator, the currents and the positive vector arguments, as in the [cyclic comparison](../../current.md#relative-colour-calculation). First filter by the two operator labels, taking just ordinary operator transport on the graded pieces. Within each, take the associated graded of the finite jet orders in the six arguments of the operator. The nonlinear terms in the transport of an input jet decrease its order and on the dual operator coefficients move in the reverse direction. Thus these graded pieces have only the Jacobian action on the undifferentiated operator.

The additional vector count is
$$
                  v=27-h-2j.
$$
For $j\ge12$ it is negative. For $j=11$ it is one for $K_3$ and zero for $K_2$. A component of $K_i$ of total input Taylor order $e$ has $i$ covariant exterior indices and $12+e$ upper indices. The six input two-forms and their derivatives cancel these upper indices in the original insertion. The explicit first jets supply $5-i$ further lower indices. Thus the original net weight is five. Two loops supply ten further derivatives, giving weight $15+v$ before contracting the vector outputs. This is determinant three, independently of $e$.

Apply the [rank-four contraction](../marked-scaling.md#point-assertion). In the stabilizer frame the number $b_{\rm vert}$ of vertical lower indices of the operator is at most one. A vertical upper index has the opposite weight. With $u_{\rm vert}$ such upper indices and $v_{\rm vert}$ vertical ghosts the weight left on the base is
$$
            30+10v_{\rm vert}-10 b_{\rm vert}+10u_{\rm vert}\ge20.
$$
Euler contraction applies on the rank-four open. The complement has codimension three, so both required point groups vanish on the polynomial complex. This also covers each linear summand selected by closedness or permutation symmetry of the operator inputs. The filtered comparison gives a primitive of $\pi_j B J_*$ with the auxiliary differential.

Finally substitute the actual coefficient operators of $\omega$ and $\eta$. A discrepancy in a primitive identity contains at least six actual vector arguments by (1) and (3). Thus both statements of (2) hold through five vectors. The residual single triple must still be retained as a source in any simultaneous two-spinor equation. The argument gives neither a primitive of $\omega$ nor the finite-rank comparison needed to obtain (1).
