# Fourth order at the eleven-dimensional origin

Independent Ward replay against [the source checkout](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/a1dc46a2f5eaa455c510a14ff6879061e005c84d). The calculations use the flat holomorphic full-wedge heat contacts, no one-loop vertex, the scalar-free density lifts, and the volume and signs of the [third-order comparison](../third-order/comparison.md). The heat contact identity and translation cohomology comparison are inputs. The [degree-fourteen vanishing](../third-order/uniqueness/ambiguity.md) makes the class independent of the third primitive in the given grading. The [subdivision identity](subdivision.md) kills every linear vector insertion in the complete positive-loop contact. The [relative comparison](STRONG.md) allows the third primitive to obey the same derivative bounds as the second. This puts the fourth-order residual directly in a relative group of dimension at most $4\,175\,046$ by the [ten-operator calculation](endpoint.md). The [degree-thirteen vanishing](eight/) makes the passage to absolute cohomology injective on this group. The [first-jet filtration](pencils/) reduces the associated degree-seventeen calculation to common-factor pencils whose transverse quadratic has rank at most two. In the polynomial complex the [fixed-count calculation](affine/) proves that solving the equations with one, three, five and seven form letters is sufficient. The [origin comparison](affine/origin.md) gives a separate bound on the form counts of punctured primitives that lift. For a candidate with all derivative and Ward conditions it suffices to test the [single five-form equation](rank-four/#a-single-equation-in-the-full-ward-complex) on unrestricted momenta.

On momentum lists spanning a four-plane, the [fourth residual is nonzero](rank-four/) and the [projected correction](rank-four/separate.md) is unique. A [Hodge integral](rank-four/hodge/) solves the restricted scalar equations at every order. Every such eleven-input scalar has a [strict Ward lift](rank-four/lift.md). Subtracting the lifted correction and matching the remaining puncture class leaves a [rank-five equation](rank-four/kernel.md) on a source of dimension $1\,071\,199$. The [rank-five calculation](rank-four/fullrank.md) proves cancellation for four complementary momenta and eight planar momenta with the stated polarizations. For [separate balance](rank-four/planar.md) and any placement of seven vectors with the four complementary polarizations allowed to vary tangentially, six corrections solve the projected equation. They also cover the [shifted family](rank-four/imbalance.md). Allowing arbitrary first-plane shifts together with arbitrary high tangent vectors gives a projection of [rank eleven](rank-four/tangent.md), exhausted by the eleven explicit corrections. Full five-dimensional cancellation remains open.

On a linear normal two-form background the [planar Hamiltonians](planar-bracket/) give a Moyal bracket when the normal matrix is singular. For a nonsingular matrix the [theta integrals](planar-bracket/#the-two-loop-correction-to-jacobi) cancel its Jacobiator. The [marked calculation](planar-bracket/marked.md) gives the fourth coefficient even off the singular locus. The [fifth coefficient](planar-bracket/fifth.md) and the [all-loop reduction](planar-bracket/reduction.md) lead to a [unique reduced solution](planar-bracket/all-orders.md) with [rank-one triality](planar-bracket/triality.md). The [strict quotient](planar-bracket/quotient.md) confines the residual to tenfold products at every order.

## Full-space and origin calculations

The fourth-order question is whether $R_4=QC$ for an eleven-input strict Ward symbol $C$. The following reductions preserve this question without assuming exactness.

* **Full space.** The [four polynomial identities](spinor/) use only five forms and seven vectors at arbitrary rank. The [insertion argument](soft/) freezes four minimum jets, leaving eight hard waves. One prescribed polarization per family suffices by four independent rank-$8192$ certificates. There is a [second Ward calculation](ward/) and an [evaluator of the 66 fusions](spinor/rows.py).
* **Origin at each order.** The [simple residue criterion](support/) computes the absolute zero test from a closed supported lift, with the one possible punctured ambiguity at order five. In the relative problem the [positive quotient comparison](support/refinement.md) at order four removes the kernel ambiguity for a closed seed. The [higher-order calculation](kernel/) gives isomorphisms through order nine starting at five and injections through sixteen. These compare cohomologies and do not force either side to vanish.
* **Degenerate pencils.** The [mixed discriminant detector](pencils/discriminant/) and its [rank-one extension](pencils/discriminant/CROSSING.md) identify a specific component at $h=2,M=9$ on the action page. Higher arrows and the value of the physical class on this component remain open.

What remains at order four is to evaluate the combined marked heat and tree terms on the unrestricted tests and determine membership in the boundary image, or equivalently compute the corresponding closed seed class. The ranks of the detecting maps alone do not decide this. Run `bash origin-checks.sh` here for the new certificates, with Python 3.10 or later, NumPy with CPU OpenBLAS, SymPy and GCC with C++17 and OpenMP. This leaves the existing eight-input replay unchanged.

## The fourth coefficient

Let $u=\hbar^2$, $I$ be the tree action, $Q_g=\{I,-\}$, and $\mathcal O_g=\mathcal O_2(I)$ the unrooted two-loop contact. For the unit curvature vertex $J$, second correction $K$ and third primitive $B$, the input equations are
$$
 Q_g J=0,\qquad Q_gK=-\tfrac12\{J,J\},\qquad
 Q_g B=\mathcal O_g+\frac{g}{1024\cdot24^3\pi^{10}}\{J,K\}.
$$
Use the calibrated relation $\lambda^3=g u/(1024\cdot24^3\pi^{10})$. In the residual of $I+\lambda J+\lambda^2K-uB$, the coefficient of $\lambda u$ is
$$
 R_4=\mathcal O'_2(I)J-\{J,B\}
          +\frac{g}{2048\cdot24^3\pi^{10}}\{K,K\}.
$$
The vertex insertion has factor $12/12!=1/11!$. Polarizing the contact identity in $J$ gives
$$
 Q_g(\mathcal O'_2(I)J)=-\{J,\mathcal O_g\}.
$$
Odd Jacobi with even $J,K,B$ gives
$$
 Q_g\{J,B\}=-\{J,Q_gB\},\qquad
 Q_g(\tfrac12\{K,K\})=-\tfrac12\{\{J,J\},K\}=-\{J,\{J,K\}\}.
$$
Thus $Q_gR_4=0$ without separately claiming closure of any of the three summands.

## Strict reduction and translations

In canonical variables $\rho=1-\nu$, $X=\mu/\rho$, $F=\partial\gamma$, all corrections may use scalar-free densities in $\nu,F$ and differentiated vectors $X$. The order-one choice follows from the positive-vector horizontal calculation in the [coherence calculation](../../further-twist/coherence/), and the order-two and order-three lifts from the [third-order construction](../third-order/comparison.md).

A positive-loop contact with $2r$ loops has $N=10r+2$ vertices and $E=12r+1$ internal edges. There is no self-edge or univalent vertex contribution. Hence the classical vertex $\beta\,\mathrm{div}\,\mu$ has both flags internal. The derivative on $\mu$ can be transferred to the other end, giving the divergence of a potential Euler derivative. This vanishes by exact-shift invariance also after every further variation. Equivalently the vertex has no external source and vanishes by convolution. Hence every density letter is external. After setting $\nu=0$, any divergence factor on an $X$ is zero on a remaining external slot or gives the same longitudinal zero on an edge. This argument uses the full variation of the potential at its vertex. It removes all lifts in the density and divergence ideal before computing the strict contact. At tree level the bracket of corrections has the same property because only the $\mu,\gamma$ contraction remains.

At the classical cubic $\gamma F F$ the polarized second variation on one-form tests $\eta,\zeta$ is $g\int\eta\wedge\partial\zeta\wedge F$, so all external potentials can be kept as field strengths. Only the classical vertex $\mu^a\mu^b F_{ab}/(2\rho)$ can leave a bare vector, and then only at a bivalent vertex as a single $X$. Here $a,b$ are holomorphic tangent slots. Fix a root of valence at least three, which exists since $2E-2N=4r-2>0$. With the source at any such bivalent vertex set to zero, unmarked propagation through it vanishes by $P_s*P_t=0$ at positive heat times $s,t$. With the heat mark there, composition is $K_s*P_t=P_s*K_t=P_{s+t}$. There remain $5(E-1)=6(N-2)$ differentials all horizontal for the common relative field $H$ of the link computation. Their top product vanishes. Holomorphic edge derivatives transfer to the outside ends first. Thus the contact polynomial is in each bivalent source ideal and hence in their product, since the ungrounded source blocks are independent. In the bracket and at higher vertices differentiation of a contracted letter never removes a derivative of a remaining $X$. This proves the constant-vector insertion condition for all the contacts. For an inserted traceless linear vector the [edge sum](subdivision.md#the-tensor-contraction-and-the-sum) instead vanishes by the circuit equations, with the Schwinger time of the split edge included.

## The ten constant two-form actions

In the strict integrated algebra, write $\iota_f$ for variation $F\mapsto F+s f$ at $s=0$ by a constant two-form $f$. Its commutator with $Q_g$ is the odd linear action $D_f$. On the strict variables, using the inverse volume $\sharp$ from the source, it is implemented by
$$
 D_f X=g(f\wedge F)^\sharp,\qquad D_f\gamma=-\iota_X f,\qquad
 D_f F=-\partial\iota_X f .
$$
The first variation is divergence-free for closed $F$. This preserves the divergence ideal and acts on field strengths without use of a potential for the constant background.

It is important to pass this variation through both orientations of every Wick pairing. In the volume frame use indices $i,j=1,\ldots,5$ and the coordinate covectors $e^i$. For an edge with covector momentum $p$ set the polarization of $\gamma$ to $e^j$. The matrix entry taking this input to the $i$th vector component is $g[e^i\wedge f\wedge p\wedge e^j]$, with brackets denoting the coefficient of the volume. For two odd vector inputs the required difference is
$$
 g[e^i\wedge f\wedge p\wedge e^j]
 -g[e^j\wedge f\wedge(-p)\wedge e^i]=0.
$$
For two even potential inputs it is $-f_{ji}-f_{ij}=0$. The mixed input gives zero by type. These checks determine the commutator of the linear derivation with the second-order Wick contraction since the commutator is a double derivative. Edge derivatives at opposite ends have opposite sign, and all other derivative labels commute with the variation. At odd edge number the global graded sign is minus. In particular if the inputs are invariant then so is the output.

It remains to justify invariance of the cubic vertex. At $\nu=\beta=0$ the strict classical terms before imposing the divergence relation are
$$
 \tfrac12\int X^aX^bF_{ab}+\tfrac g6\int\gamma\wedge F\wedge F .
$$
The mixed variation is $-g\,\iota_X F\wedge f\wedge F-g\,\iota_X f\wedge F\wedge F/2$, zero by contracting the six-form $f\wedge F\wedge F$. With $D_a$ the total derivative, the other variation is
$$
 -X^a X^b (D_aX^c)f_{cb}
 = X^a D_a\!\left(\tfrac12 X^bX^c f_{bc}\right)
 \equiv -\tfrac12(D_aX^a) X^bX^c f_{bc}.
$$
This last term vanishes in the strict contact by the divergence argument. Keeping the off-shell term is essential. Every other insertion remains on a gauge-invariant vertex, so the edge argument applies to the varied graph as well.

For the initial five-field $J$, the Euler derivatives have at least two powers of each remaining potential momentum before using one to extract $F$. Therefore $\iota_f$ kills each Euler derivative. It commutes with variational differentiation in field strengths and with the total derivatives giving the potential Euler derivative. Consequently $\iota_f J=0$ in the integrated quotient. For the last implication use the unconstrained five-field representative, before imposing vector divergence. Its shift has ordinary arity four and raw cost ten. The integration injections in [local rigidity](../../further-twist/rigidity.md) and [coherent cohomology](../../further-twist/coherence/cohomology.md) apply at cost greater than six and at least ten, respectively. Equivalently use their Euler homogeneity proof. Thus $D_f J=0$ follows from $Q_gJ=0$. The explicit $K$ and the strict choice of $B$ have $D_f=0$ by construction. The contact calculation proves $D_f R_4=0$ and extends to every order when the earlier corrections satisfy the same equations.

## What constant insertion actually tests

The strict two-loop graph on classical vertices has only differentiated field strengths by the bivalent argument. The same is true for the external classical slots in $\mathcal O'_2(I)J$, and the shift of the higher vertex vanishes as just shown. The strict $K$ has only differentiated forms. The shift is an even derivation of the strict bracket. Hence
$$
 \iota_f Q_gB=0,\qquad Q_g\iota_f B=0,\qquad
 \iota_f R_4=-\{J,\iota_f B\}.
$$
For a general Ward primitive, the last term need not vanish as a cochain. The [simultaneous representative](STRONG.md#application-to-the-primitive) can be chosen with $\iota_f B=0$ and with two derivatives on every vector. For that choice $\iota_f R_4=0$ as well.

There is a direct primitive of this last insertion in the translation-relative complex before requiring the ten Ward equations on that primitive. For $f=e^i\wedge e^j$ take an axis $l$ distinct from $i,j$ and the linear divergence-free field $L=z_i\partial_i-z_l\partial_l$ in the same coordinate frame. Let $\iota_L$ insert it on one vector slot. Since the vector letters are differentiated, no position dependence enters the insertion. Its commutator with a total derivative is insertion of a constant vector and vanishes here. The anticommutator $[Q_g,\iota_L]$ is the infinitesimal negative Lie action on inputs, including transport, whose integrated total derivative drops by trace zero. Its commutator with $\iota_f$ is $\iota_{\mathcal L_L f}=\iota_f$. Invariance of $B$ then gives
$$
 Q_g\iota_L\iota_f B=\iota_f B,\qquad
 Q_g\{J,\iota_L\iota_f B\}=-\{J,\iota_f B\}=\iota_f R_4 .
$$
This argument applies linearly to all $f$ and does not prove that $R_4$ itself is a boundary.

## Orders and the remaining group

In the calibrated quotient write an order-$k$ term uniquely using $\lambda^a u^b$, $0\le a\le2$, $k=a+3b$. A correction of order $j$ has ordinary arity $3+2j$ and principal weight $10j-5$. For a contact with total input order $k-3r$, including the tree bracket at $r=0$, the output degrees are
$$
 3N+2(k-3r)-2E=4+2k,\qquad
 -5N+10(k-3r)+5E+20r=10k-5 .
$$
Each input with form count $w_i$ carries the coupling power $b_i+(w_i-1)/2$. The form count of the output is $w=\sum_{\mathrm{vertices}\ i} w_i-E$. Reducing the powers of $\lambda$ contributes one factor of $g$ per triple. Since $E-N=2r-1$, the resulting exponent is exactly $b+(w-1)/2$. Every output has odd $w\ge1$. The same power restores the primitive componentwise from unit coupling, since the $g$ part of $Q_g$ raises form count by two and the two pieces of $D_f$ shift it by opposite units. The density-divergence lifting preserves this count and the minimum vector derivative. Thus solving in the strict Ward complex allows regular coefficients including at zero coupling.

By the [translation comparison](../third-order/constant-forms/tower/translation.md), the strict integrated obstruction group for $k\ge 2$ is
$$
 H^{4+2k}(B')_{10k-5}
 \cong H^{4+2k}(A')_{10k-5}
 \cong H^{9+2k}(E(5|10))_{10k-15}
$$
at unit coupling. Here $A'$ imposes vanishing on constant vectors and $B'$ adds the ten $D_f$ equations. Thus the fourth order requires a test in $H^{17}(E(5|10))_{25}$. The insertion primitives alone and the existence of a punctured solution do not resolve this test.

## Relative and absolute obstructions

At unit coupling denote by $\mathfrak h$ the special-linear fields and put $E=E(5|10)$. For the [relative primitive](STRONG.md) the two tree terms of $R_4$ retain the derivative conditions on every remaining field. For the loop term the [linear insertion](subdivision.md) and constant-form calculations give the same conditions, imposed simultaneously by the depth argument in [the relative comparison](STRONG.md#application-to-the-primitive). Thus $R_4$ is in the integrated complex $S$ of that comparison. In particular its class lifts to $H^{17}(E,\mathfrak h)_{25}$, the last row of the [initial bound](../third-order/uniqueness/weight25/#bounds). The [balanced planar complex](endpoint.md#the-induced-differential-on-the-quotient) reduces its test to the tenfold product on one positive seed.

The following transgression test uses the independent linear-field calculation by Codex `bulk_four`. Write $\omega:E\to\mathfrak h$ for projection to the linear part and $\Omega=Q\omega+\omega^2$ for its curvature, where $Q$ is the ordinary Chevalley–Eilenberg differential. Use the matrix representation $\omega(X)=-A$ for linear fields $X(z)=Az$, since the field bracket of matrices $A,B$ has matrix $BA-AB$. Then $Q\omega|_{\mathfrak h}=-\omega^2$. Equivariance and Cartan's identity make the curvature horizontal. For $j=2,3$,
$$
 Q\left(j\int_0^1\operatorname{tr}\big(\omega(tQ\omega+t^2\omega^2)^{j-1}\big)\,dt\right)
   =\operatorname{tr}\Omega^j.
$$
Indeed differentiation in $t$ of the trace of the $j$th curvature power at $t\omega$ gives this integrand after applying $Q$, by the Bianchi identity and cyclicity. On $\mathfrak h$ the primitives restrict to $-\operatorname{tr}(\omega^3)/3$ and $\operatorname{tr}(\omega^5)/10$, generating the scalar classes of degrees three and five.

Filter by slots outside $\mathfrak h$. The second page consists of $H^p(E,\mathfrak h)_{25}\otimes H^q(\mathfrak h)$. The relative degrees below eleven vanish by the [momentum calculation](../third-order/uniqueness/weight25/#reduction-to-a-finite-laurent-complex). [Degree eleven](STRONG.md#degree-eleven-at-weight-twenty-five), [degree twelve](SEVEN.md) and [degree thirteen](eight/) vanish as well. In particular the page-four source $(13,3)$ for the quadratic curvature transgression to $(17,0)$ is zero. All later sources vanish, and the earlier ones have scalar degree one or two. No differential leaves $(17,0)$. At total degree seventeen the only other possible contribution is $(14,3)$. It has no incoming differentials and only the indicated page-four transgression out. Thus there is an exact sequence
$$
 0\longrightarrow H^{17}(E,\mathfrak h)_{25}
 \longrightarrow H^{17}(E)_{25}
 \longrightarrow \ker\!\left(
 H^{14}(E,\mathfrak h)_{25}
 \xrightarrow{\ [\operatorname{tr}\Omega^2]\ }
 H^{18}(E,\mathfrak h)_{25}
 \right)\longrightarrow0 .
$$
In particular $\dim H^{17}(E)_{25}\le4\,175\,046+18\,096=4\,193\,142$. For the relative representative of $R_4$ cancellation in the original strict Ward problem is equivalent to the existence of an eleven-input primitive in $S$. This removes the curvature ambiguity without deciding whether $R_4$ is exact.

## Replay

Run here with Python 3.10 or newer, NumPy, `python-flint`, SymPy and GMP with C++ headers, Clang with C++17 support and a SHA-256 checksum utility.

```sh
python3 -I -B check.py | cmp - check.log
python3 -I -B strong.py | cmp - strong.log
python3 -IB endpoint.py | cmp - endpoint.log
bash affine/replay.sh
bash rank-four/replay.sh
bash planar-bracket/replay.sh
c++ -O3 -std=c++17 seven.cpp -o /tmp/strict-seven
/tmp/strict-seven < seven.txt | cmp - seven.log
bash eight/replay.sh | cmp - eight/verify.log
PYTHONPATH=../../../../code python3 -B subdivision.py | cmp - subdivision.log
(cd ../.. && shasum -a 256 -c curvature-coupling/fourth-order/inputs.sha256)
```

The independent script checks both Wick orientations, all five-dimensional polarized mixed cubic coefficients, the three-vector variation including its off-shell divergence, and the arity and coupling identities through order eighteen. The integer tests are separate from the argument at general order.

The original contact and Ward calculation was independently derived by Codex `eleven_ward`. The [subdivision](subdivision.log) and [relative calculation](strong.log) have separate replays.
