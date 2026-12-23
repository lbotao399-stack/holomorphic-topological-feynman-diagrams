# From finite strict equations to a single formal bulk interaction

Use the calibrated branch
$$
 u=\hbar^2,\qquad \lambda^3=\frac{gu}{14\,155\,776\pi^{10}}
$$
with the flat vacuum, vanishing odd-loop terms and the first three corrections of the [class comparison](../curvature-coupling/third-order/comparison.md). Give $\lambda,u$ orders one and three. On strict variables $X$ is the divergence-free vector and $F=\partial\gamma$ is a closed two-form, including its constant term. Use invariant integrated polynomial symbols at $g=1$. Write $A'$ for the complex with every vector differentiated and $B'$ for the subcomplex satisfying all ten constant two-form equations.

**Criterion.** At every finite cutoff $K\ge4$ seek a simultaneous solution of the strict bulk equations in $A'$ through order $K$, imposing the full equations below $K$ and, at $k=K$, requiring only the odd form counts
$$
                        1\le w\le 2k-1.                         \tag{1}
$$
Equivalently retain determinant orders $n\le 2K-1$ simultaneously with curvature orders $k\le K$. Indeed the last count of the order-$k$ equation has $n=2k+1$, at most $2K-1$ for $k<K$. With complex coefficients, existence at every finite cutoff is sufficient for a single formal local solution on all fields. The choices at different cutoffs need **not** agree in advance. One can fix any chosen finite initial segment of Ward representatives if every cutoff uses those values. The criterion does not establish feasibility of every cutoff.

## One more strict order

Let $R_k$ denote the order-$k$ residual of a full lower solution with no insertion at $k$. In formulas comparing coefficients, strip off the common $\lambda^a u^b$ with $0\le a\le2$, $k=a+3b$. For an input with $w$ forms the vector count is $h=2k+3-w$ and for the residual it is $h+1$. The determinant order on either is $n=k+(w-1)/2$. The holomorphic derivative count on the input, including extraction from the potentials, is
$$
             5n+h-w=7k+(w+1)/2.                                 \tag{2}
$$
The residual has one additional derivative. Indeed at $2r$ loops there are $N=10r+2$ vertices, $E=12r+1$ edges and $10r$ extra holomorphic derivatives. At total input order $k-3r$ the residual arity and principal weight are
$$
 3N+2(k-3r)-2E=2k+4,\qquad
 -5N+10(k-3r)+5E+20r=10k-5.
$$
The same formulas include the bracket at $r=0$. Each vertex has odd form count and each edge uses one potential, giving odd positive $w$. The [interior identity](scales.md) gives $Q_g R_k=0$ at the first omitted order on the full fields. It gives the same closure directly in the strict algebra.

Use $Q_1=d_0+d_2$, with $d_0$ transport by $X$ and $d_2$ the substitution $X\mapsto (F\wedge F)^\sharp/2$ using the fixed volume. At the next count the right side of
$$
 d_0(I_k)_w=-(R_k)_w-d_2(I_k)_{w-2}
$$
is closed for $d_0$ by the preceding equations, $Q_1 R_k=0$, $d_0d_2+d_2d_0=d_2^2=0$. Take $(I_k)_{-1}=0$. The [translation comparison at fixed count](wall/branch.md#translation-comparison-at-fixed-count) applies since $n\ge4$. The ordinary vector degree in the residual is $2k+9-w$, at principal weight $5p$ with $p=2k-3$. At $w=2k+1,2k+3$ the degrees are eight and six. In degree eight $w=p+4$ has the required parity and satisfies $0<w\le p+6$. Thus [the extension theorem](wall/extension.md) supplies both primitives successively. At the last count the input has no vector for the quadratic substitution. This proves exactness in $A'$.

## A common tower of representatives

First suppose the strict equations hold in $A'$ to a **finite** order $K$. The same is then possible in $B'$ to that order. To prove it, assume all earlier inputs have already been matched in $B'$. For each constant two-form $f$ the action is
$$
 D_fX=g(f\wedge F)^\sharp,\qquad D_f\gamma=-\iota_X f,
 \qquad D_f F=-\partial\iota_X f .
$$
Both orientations of a Wick edge commute with the action by the [edge identity](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions). The classical cubic variation leaves a divergence. On a free vector slot it is zero and on an edge it transfers to an exact potential shift, zero also after the other variations. A classical bare vector can survive only at a bivalent site. There is a root of higher valence at positive loop number since $2E-2N=4r-2>0$. At zero source on the bivalent site the two unmarked edges compose to zero. If one edge is marked, their composition leaves $5(E-1)=6(N-2)$ differentials horizontal for the common dilation, so their product vanishes. The [source argument](../curvature-coupling/fourth-order/#strict-reduction-and-translations) applies simultaneously to all such sites. A higher vertex keeps its differentiated vectors. Consequently the residual belongs to $B'$. This uses neither constant-$F$ insertion zero nor two derivatives on every vector of the higher corrections.

At integrated arities $2k+3,2k+4$ and weight $10k-5$ the [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md) gives
$$
 H^j(B')_{10k-5}\xrightarrow{\cong} H^j(A')_{10k-5}
                \xleftarrow{\cong}H^{j+5}(E(5|10))_{10k-15}.
$$
Here $j\ge8$ and $2k-1\ge2$. Injectivity at the second arity gives a primitive in $B'$. By surjectivity at the first arity, add a closed Ward representative of the difference class to this primitive. Its remaining difference from the chosen strict input is now $Q_1$-exact. Make this change by the [bulk generator flow](wall/branch.md#changing-the-representative), keeping all induced changes up to $K$. Its generator at order $k$ has one fewer vector and derivative and the same form counts as the input it changes. Thus all new terms remain in $A'$ with the prescribed grading. Lower orders are unchanged. Induction matches every coefficient without assuming uniqueness. The same induction on an infinite strict solution stabilizes coefficientwise.

The obstruction and the freedom of choice at the next step are therefore measured, respectively, by
$$
 H^{2k+9}(E(5|10))_{10k-15},\qquad H^{2k+8}(E(5|10))_{10k-15}.
$$
This statement does not require the first group to vanish on classes not produced by the bulk equation.

## Compatibility across cutoffs

Every strict input space at fixed $k,w$ is finite dimensional by (2) and finite arity. Fix bases including total momentum relations and take one unknown scalar per coefficient. Each residual is polynomial in finitely many earlier scalars. Indeed $3r\le k$, the number of vertices at each loop order is fixed, and each vertex has finite arity and derivative count. The numerical coefficients needed in all equations together form a countable set, even with the heat integrals included.

Let $L\subset\mathbb C$ be the field generated over the rationals by these numbers, the basis and projection entries and any prescribed earlier coefficients. It is countable. Form the polynomial ring over $L$ in the countably many unknowns. If every finite cutoff can be solved then the ideal of all coefficient equations is proper. Otherwise an expression for 1 uses only finitely many equations, all contradicted by a common solution at some finite cutoff. Choose a maximal ideal containing it. Its residue field is countable and contains $L$. Embed that field over $L$ in $\mathbb C$ by sending a transcendence basis to an algebraically independent set and extending over the algebraic part. Such a set exists since the algebraic closure in $\mathbb C$ of any countable field is countable. The resulting complex numbers solve **all** the equations simultaneously. No compactness of analytic norms, convergence in the curvature coupling or stabilization of constructible images is assumed.

This argument applies after the two omitted top counts at the final cutoff have been extended as above. Conversely any all-order strict solution restricts to every cutoff. It follows in particular that failure of this strict construction has a finite witness over $\mathbb C$.

## Regular coupling, density and potential

Restore on each component the power
$$
                          g^{b+(w-1)/2}.
$$
A contact with input powers $(a_i,b_i)$ and $2r$ loops produces $b=\sum_i b_i+r+(\sum_i a_i-a)/3$ and $w=\sum_i w_i-E$. The last term in $b$ comes from reducing $\lambda^3$ and introduces that same number of factors of $g$. Since $E-N=2r-1$, the power is exactly the displayed one. The quadratic differential raises $w$ by two and contributes one $g$. For the two Ward terms going to the same even count the term raising the count by one carries one extra $g$ and the term lowering it by one carries none. All exponents are nonnegative. Thus the equations hold also at $g=0$ without division by $g$.

Write $\rho=1-\nu$, $X=\mu/\rho$, with $D_a$ total differentiation and $a,b$ tangent slots in the following formulas. The scalar-free differential is
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_gX^a=-X^bD_bX^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_gF=-\mathcal L_X F .
$$
At positive loop count the classical $\beta\,\mathrm{div}\,\mu$ vertex would have both flags internal. Its divergence gives the same gradient zero as in the strict test. All surviving density fields are external. Two variations of the three-potential vertex leave a field strength. At a higher vertex variation in $\mu$ acts by the variation in $X$ times $1/\rho$, so the uncontracted vectors keep their derivatives. Tree brackets between the corrections use only the vector-potential pairing. A bare $X$ in the variation of the lifted input occurs only in common transport, replaced by its divergence after integration by parts. These arguments identify the projection of the full residual with the strict one at every step.

Extend the strict coefficient to the unrestricted variables. The error in the full equation is closed and lies in the kernel of $\nu=D_a X^a=0$ with all jets. Its first possible arity is $2k+4$, counting $\nu$. At the least arity the differential sends $\nu$ to $D_a X^a$ and kills the other generators. Its kernel of strict restriction is acyclic by the [integrated density resolution](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential). Indeed one density-to-vector slot is resolved by the injective multiplication by its momentum into the positive vector module. The five total momenta remain regular both before and after taking slot cohomology, since all polarized modules, including the closed forms, have depth at least one at their own origin and there are at least five slots. Thus taking slot cohomology commutes with integration. Subtract a kernel primitive at the least arity and repeat. Every nonlinear term increases arity. The leading primitive removes one derivative and exchanges one vector for a density. Transport adds one vector and derivative. Quadratic insertion exchanges a vector for two potentials and adds two derivatives. Hence (2) continues to hold with vector count excluding densities and derivative count including their derivatives. The resulting formal coefficients are local at every arity, independent of $\beta$, invariant under exact potential shifts and contain no tadpole.

For $k=6$ the two extensions have $w=13,15$, the two comparison arities are $15,16$ at integrated weight 55, and the density error starts at arity sixteen. Run the [grading check](uniform.py) with `python3 -IB uniform.py | cmp - uniform.log`. The finite check supplements the identities at arbitrary order.
