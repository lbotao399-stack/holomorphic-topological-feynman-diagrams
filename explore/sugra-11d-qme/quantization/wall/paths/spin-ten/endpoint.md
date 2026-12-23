# Correcting the six-vector contact

Use the [degree-twenty-five comparison](comparison.md) through five vectors. Let $K_S$ be the two-spinor evaluation kernel modulo $f\ge7$, where $f=m-l$, $2m$ is Clifford degree and $l$ the relative momentum order. Count only skew letters in its gauge degree. Let $K$ be the [pure trace kernel](../) and write $B$ for the part of the two-to-zero spinor contact with five skew actions and no new vector, including reflection averaging.

Suppose $R$ is an integrated degree-twenty-seven cochain in $K$ through six vectors with $55+h$ derivatives at $h$ vectors. Write $d=d_g+d_X$ for gauge splitting and transport. Assume
$$
                (dR)_{h<6}=0,\qquad (dR)_6=B(U),
$$
where $U$ is gauge closed in $K_S$ at six vectors, seventeen skew letters and $56$ derivatives. Then there are corrections in $K$ at five and six vectors making $R$ closed through six. The five-vector correction has **zero** projection to eleven metric currents. This only requires the stated differential of $R$. It does not assume that every gauge class $[B(U)]$ vanishes.

For the [order-eleven equation](../../eleven.md#reduction-through-six-vectors) include the differential of a lift of the even pure part of $H_{11}$ and the substitution $\Phi_D(R_{11,5})$ in $R$. Their sum with the lifted joint insertion is in $K$ through six by the actual identity. Neither addition changes the differential there. Thus the hypothesis on $dR$ concerns the formal differential of the joint insertion alone.

## The image at a point

Keep both spinor momenta unrestricted. Use the oriented simplex for the [marked hexagon](../oriented.md#the-simplex-identity) with the distinguished slot at position zero. The other five momenta determine $p_0$ by conservation. For incoming edge momentum $y$, evaluate the two spinor momenta on the mark at
$$
                            -y-p_0,\quad y.
$$
Indeed derivatives on the first spinor moved off that slot see the total coefficient momentum $p_0$ and the incoming derivative $y$. Thus the sum of the two spinor momenta is the total of the five new momenta. Old spectator derivatives are unchanged. This gives a **point** map, commuting with all total translations. Multiplying the old coefficient by any test function $u$ before integrating the marked insertion gives the integral of $u$ times this point map. The same argument works for the term $B_1$ with one vector action and four skew actions.

Use the [orthogonal Clifford decomposition](../clifford.md#the-colour-modules) on the spinor coefficient. At dimension sixteen a kernel coefficient vanishes on both chiralities by reflection. The scalar Clifford term times $128$ is the reflection-even chiral trace. In particular $B,B_1$ map the kernel into $K$, and both ignore $f\ge7$ since $m>5$. The five additional skew jets have positive orders by the simplex determinant. The map $B$ has degree five on skew letters and adds one determinant on spatial tensors. It respects multiplication by old closed traces with the graded sign, since these factors are spectators.

For the coordinates $z^i$ the auxiliary projective fields have components $z^i z^j$ in direction $j$, for each fixed label $i$. We need the image on gauge cohomology to be stable under these fields, including their nonzero divergence. For this calculation alone allow arbitrary vector fields $X$, giving each spinor the half-density action
$$
     R_S=\rho(A)-X^a\partial_a-\tfrac12\partial_aX^a .
$$
This agrees with the prescribed action for zero divergence. It is skew for the integrated spin pairing and satisfies $dR_S=R_S^2$ by the Lie action on half-densities and the ordinary scalar action on $A$. The simplex face identity applies to this operator. In detail, for a mark with matrix differential operator $M$, polarize $\mathcal W'_R(R^2)=0$ in $M$. The two terms composing $M$ with its neighbours give the graded commutator with $R_S$. Subtracting these terms from the differential of $M$ gives the Hessian in the two spinor slots of the coefficient differential, by the product rule on the two flags and formal adjointness. With the [contact signs](../spin-contact.md), the resulting integrated identity on a two-spinor input is
$$
                 d\mathcal B+\mathcal B d_S=0
$$
for the spinor hexagon $\mathcal B$ with vector actions allowed. This uses just the representation identity. It holds on formal Clifford words by taking sufficiently large orthogonal dimension and retaining the scalar Clifford coefficient, as in the formal contact proof.

Localize with $u$ an arbitrary even scalar test field with $du=-X^a\partial_a u$. Moving this derivative off $u$ adds $X^a\partial_a$ and multiplication by $\partial_aX^a$ to the point coefficient differentials on both sides. The first term removes the constant transport. The second cancels between the two sides at one vector, since the mark acts linearly on spectator products with the graded sign. The zero-vector identity gives a gauge chain map of odd degree. In the one-vector identity the difference of the two positive vector actions on $B$ is a gauge homotopy given by $B_1$. For the projective fields divergence vanishes at the origin. Their action on the pure side is exactly the [projective action on positive scalar jets](../#why-integration-costs-no-additional-gauge-degrees). The spinor action preserves the filtration by $f$. Indeed the Taylor action never raises the relative order, since it acts diagonally on the two flags, and each new derivative of $X$ or of the density term acts by the chain rule. In momentum variables the possible term raising relative order would multiply by the relative momentum while differentiating only in the sum, and the two flags cancel that term.

Consequently the point image
$$
                  I=\operatorname{im}\big(
       B:H^{17}(K_S)\longrightarrow H^{22}(K)\big)
$$
is stable under transport, translations and the projective operators. Cohomology here is for the gauge differential. On the target the projective operators are adjoints of translations. The orthogonal complement of $I$ is therefore translation invariant. The same applies to invariant subquotients in the cycle calculation below. The positive translation Koszul estimate on $K$ applies to $I$, giving freeness over translations. In particular the integrated module of $I$ with vector spectators injects into the integrated gauge cohomology of $K$. It is exactly the image of $B$ there. For surjectivity, lift point classes and pass to coinvariants. On the spin side, in total momentum and relative momentum coordinates the gauge complex is a free polynomial extension in the total momentum. Indeed the [cancellation on total momentum](comparison.md#a-lift-on-all-gauge-orders) makes the differential translation-linear, and on a polynomial independent of total momentum it only splits gauge letters and shifts the relative momentum. The exchange projector and the cutoff involve only relative order and Clifford grade. Hence gauge cohomology commutes with integration with any vector spectators also on the spin side.

## Translation generators of the image

Use the [two-copy cycle resolution](../higher/cycles.md#a-resolution-with-two-copies-of-the-cycles) on the pure side. Let $G$ use just the exterior copy, with multiplication differential into $K$, and let $V$ be the single-cycle complex. At gauge degree twenty-two the kernel of
$$
                       H^{22}(K)\longrightarrow H^{22}(G)
$$
is a subquotient of $H^{20}(G)\otimes H^2(V)$. In fact the displayed map is the projection onto second-copy count zero, using the inverse of augmentation. On a cocycle of $K$ this is simply inclusion into $G$, since exterior and second-copy degree zero already give a cochain section of augmentation. Filter by the second-copy count and take gauge cohomology. Only the single two-form term is possible at positive count, since $H^q(G)=0$ for $q<19$. All these maps and filtrations respect translations and the projective operators, which act by derivations on cycle products. In particular the same bound applies modulo translations. At each page the image and kernel are invariant under a pair of adjoint operators, so the corresponding orthogonal splittings are translation invariant.

Intersect $I$ with this kernel and take the quotient by the intersection. The two sets of generator types are bounded as follows. A generator means a homogeneous class modulo the five total translations.

* For the intersection use the [degree-twenty generators](../eleven-cycle/#the-translation-generators-of-gauge-degree-twenty) of $H^{20}(G)$. Move their translations to the single current. Before that current, the generator has first row at most five and fifth row at least three. Represent the current by one potential covector and a symmetric momentum strip. Combining the potential covector first gives width at most six and fifth row at least three at determinant exponent eleven.
* The quotient injects into $H^{22}(G)$ also modulo translations by the projective splitting. Since $B$ respects cycles it extends to the exterior-copy complexes, with the Koszul sign, by acting on the coefficient alone. The projection of $I$ therefore factors through the spinor version of $G$ with translations removed. On the target $H^{22}(G)$ modulo translations equals the cohomology after removing translations by [freeness](../higher/cycles.md). On the source it suffices to pass representatives to that quotient complex. This argument needs no projective splitting on the spin side.

To compute the latter bound, resolve the spin kernels by the [comparison](comparison.md) with the same exterior copy of the cycles adjoined, and set total momentum to zero. Filtering by exterior-copy degree gives the comparison with the spinor version of $G$ after this substitution, since the unrestricted spinor sum momentum eliminates the total translation on each term. The resolution is free over the ordinary cycles. In relative momentum coordinates the multiplication of a cycle leaves the relative momentum unchanged, even at total momentum zero. The lifted maps respect multiplication by old cycles by Gram linearity, and positive splitting acts by derivation. Koszul augmentation therefore gives precisely the resolved no-cycle quotient with relative momentum. Equivalently, take the cycle multiplication differential first. All these filtrations are finite at fixed derivative weight.

At $q=17$ the [second family](second.md#three-lowering-calculations) has negative budget even at $q+1$. In the [first family](first.md#the-seven-dimensional-skew-matrix) put $h=6$ and $s=R=0$ in the gauge count. For $m<0$ at the added end, the path excess is $e=1+m+i$ for $i=0,1$. There must be at least $16-m-e>15$ even-even singletons if $e\ge0$, which is impossible. At the odd end $m'=6,7$ one would need $m'\ge7+(15-2m')$, also impossible.

Use the notation of the first-family calculation for the remaining terms. The omission count $M$ satisfies
$$
 M\le 2f-2j+p-7\le4.
$$
Equality to four forces $f=5,p=1$ without marks, giving $L=-1$. Thus $M\le3$. In the five selected positions of the seven-row shuffle the first pair is retained, and at least one row of the second pair is retained. Consequently $z_1\le d_0$. For $f=5,p=1$ the lower bound $L\ge0$ would require $i_1\ge |W|+1$. The required difference of column weights satisfies
$$
    2L-\beta_1-\beta_2+i_2-i_1\le L+i_2-i_1=i_2-|W|-1<0,
$$
excluding this case. Hence $e_0=f-j+p\le5$ and the width after the marks obeys
$$
              w_1\le2+z_1+|W|\le 2+e_0-e_W+|W|\le7 .
$$
The [enumeration](endpoint.log) gives three types at $f=3$ and 104 at $f=5$. In the free high grades one needs $x+3b+5c=17$, $x+b+c>8$, $x\le5$, where $x,b,c$ count singleton, triple and quintuple paths. Thus $(x,b,c)=(5,4,0)$. Before the relative momentum strip these tensors have width at most five and fifth row at least one. In both bounds for this quotient one determinant is supplied by $B$, so use exponent ten on the source types.

## Transport on the image

Move translations from $I$ to the vector slots and [filter by generator degree](../eleven/#passing-from-point-rows-to-transport-coefficients). The nonlinear fields act trivially on the generator at this page. It therefore suffices to use the linear types just bounded, including arbitrary summands of a tensor with one symmetric strip. Write $N$ for the determinant exponent, $w$ for the type before that strip and $n=N-w_1$ for the determinant exponent after passing to auxiliary vector arguments. With six active vectors the alternatives are
$$
\begin{array}{c|cc}
 & n & N-w_5\\ \hline
 \text{no additional momentum} & \ge3 & \le10\\
 \text{one passive momentum} & \ge5 & \le9 .
\end{array}
$$
Here a passive momentum is the argument of the symmetric power with zero nonlinear action. Only relative cohomology is needed, since at least three linear slots leave at most four momentum strips, insufficient for positive $n$, and linear cohomology in degrees one and two vanishes.

With no additional momentum apply the [six-row proof](transport.md#six-rows). Its weight bounds remain valid at six active vectors. For the restrictions to one, two and three quadratics there are at most four, three and two other moving polarizations besides the selected row. The respective ordinary weights are therefore at most $14,13,12$.

With one passive momentum the [seven-row proof](../four-spin/seven.md#seven-momentum-rows) applies directly to these complementary weights. In that proof the only required inequalities on the tensor are $5\le n\le N-w_5\le9$. More explicitly, four quadratics leave three momenta and at most eight lower labels in two missing directions, fewer than $2n$. On the triple restriction the four remaining momenta have one missing direction. Use the [ordered leading calculation](transport.md#fewer-than-five-independent-rows) with an active row, keeping the completing row fixed. Its triple weight satisfies $5\le d\le9+2=11$. The alternating action on a two-quadratic array would supply at most four lower labels in the missing direction. Thus only the term factoring through the alternating three-field bracket sum survives. As in the [six-row bracket argument](transport.md#six-rows), subtract the bracket terms on the ordered chart. They preserve the outgoing tests on the kernel of the four-field bracket sum since the action on the remaining slots fixes the inserted fields. After descending the filtration, membership in the bracket image is a linear condition on the three fields and holds polynomially by density.

Choose a linear equivariant section to the image. Its functional on a cubic, a quadratic and the other slots has all remaining vector orders at least five. Indeed an additional order $k$ would require $5+k\ge2n$ in two missing directions. Hence the alternating primitive with those two distinguished slots removes the triple restriction with no overlap, and has zero fourfold boundary on quadratics.

On the double restriction take the passive row and four active rows as a full frame. The [ordered double test](../seven-transport/#removing-the-double-contraction) uses $5\le d\le9+3=12$. Only the selected active row moves at leading order, so the same equations apply. The primitives on a quadratic and on a cubic have other ordinary orders at least $n-2\ge3$ and $n-3\ge2$ respectively. Alternate on the four active slots. After subtracting the first primitive the bracket ranks $11200,12880$ give the alternating cubic primitive as in that test. The passive degree is unchanged.

For the single restriction freeze the passive degree. All five moving momenta are active. The [single test and pole argument](../seven-transport/#removing-the-single-contraction) apply with $2\le d\le9+4=13$. The lower bound uses order at least three on the selected row and the weight of the inserted quadratic at most one. The passive argument is an ordinary fixed tensor in the determinant-divisor test. The polynomial primitive has order at least four in the selected row. On the other slots the [constant-field test](../eight-transport/descent.md#the-last-contraction) before alternation applies unchanged, since at lowest selected order only the selected row moves. After alternation the brackets with constants, linear fields and quadratics give vanishing through cubic order. The single restriction is removed, and generation gives exactness. All tensor projections and the selection of the passive homogeneous degree commute with the transport differential.

Thus integrated transport cohomology of $I$ vanishes at degree six and determinant exponent eleven.

## The five-vector projection

For any gauge cocycle $Y$ in $K_S$ at seventeen skew letters and five vectors,
$$
                             \pi_{11} B(Y)=0
$$
as a cochain. Here $\pi_{11}$ is the projection to exactly eleven [cyclic Lie-degree-two factors](../spin-contact.md#projection-to-nine-degree-two-factors). Work in the ambient **formal** spin space. With $a$ the count of closed cycles put $L=2a+m+l$. The trace count $a+\lfloor(m+5)/2\rfloor$ discards $L<17$.

First remove the cutoff error in $f\ge7$ modulo $L<17$. At gauge degree eighteen take the spinor order filtration and then positive gauge cohomology. For $s,r$ closed two- and four-form factors the conditions are
$$
  x+3b+5c+2s+4r=18,\qquad m=x+b+c,\qquad m-l\ge7,\qquad m-l\ \text{odd}.
$$
With $x\le5$ these imply $m=8,l=1$ and $L\le13$, by the [count](endpoint.py). Thus the closed error has a primitive in the discarded grades. Its contact is zero. Now apply the [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives) in the quotient by $L<17$, using gauge cohomology alone. At seventeen letters the surviving $x=l=0$ terms have
$$
                       L=17-2b-4c-2r<17
$$
since $b+c$ is odd. The projected contact is therefore a gauge boundary by the contact identity. The primitive would have twenty-one skew letters, whereas eleven nonempty metric traces require at least twenty-two. This proves the asserted cochain equality. No cycle-count filtration on a finite-rank relation was used.

## Removing the endpoint

Extend $R$ by zero beyond six vectors inside $K$. Its square-zero equation gives
$$
                     d_X B(U)=-d_g(dR)_7 .
$$
Thus $[B(U)]$ is transport closed in the integrated gauge cohomology with coefficient $I$, using the injection at seven vectors. Take its transport primitive there at five vectors and lift it to $B(Y)$ for a gauge-closed $Y$ in $K_S$. The difference $B(U)-d_XB(Y)$ is a gauge boundary $d_g Z$ in the integrated kernel $K$ at six vectors. Hence
$$
              R'=R-B(Y)-Z,\qquad (dR')_{h\le6}=0,\qquad
                    (\pi_{11}R')_{h\le5}=(\pi_{11}R)_{h\le5}.
$$
The [degree-twenty-seven comparison](../eleven-gluing.md#closure-through-six-gives-exactness-through-five) now applies. The calculation is conditional on the stated six-vector contact equation. In particular it supplies no four-spinor source identity.

Run `python3 -IB endpoint.py | cmp - endpoint.log` here for the support and trace counts. The leading ranks are those of the [six-row](replay.log), [triple](../eight-transport/replay.log), [weight-five](../eight-transport/five.log) and [ordered](../seven-transport/replay.log) calculations.
