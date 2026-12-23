# The two interval coefficients and the high two-form counts

Consider the [difference between the two ten-dimensional theories](../comparison.md) after an order-two change on the orthogonal side. Write $h,r,q$ for the numbers of vector, two-form and gauge slots, and $N$ for the [order of the contact calculation](../../slab/order.md). Use the zero-mode fields, the common cubic and the matched [quintic](../initial.md). The difference of the order-three interactions at $q=2$ is closed modulo alternating currents for
$$
                \delta=d_{\rm Lie}-G\partial_b,\qquad
                G=\operatorname{tr}(\partial JX\wedge\partial JX).
$$
Indeed the only other term at $q=2$ in the difference equation is the substitution of the gauge current $P=B(\partial A\wedge\partial A)/2$ into a two-form slot at $q=0$. Use $A_+$ for positive gauge jets with the colour stripped and $F$ for closed two-form jets. The whole two-gauge module, its current submodule and this alternating submodule have the inclusions
$$
 \Lambda^{r+1}F\ \subset\ F\otimes\Lambda^r F\ \subset
             \Lambda^2 A_+\otimes\Lambda^r F.
$$
The distinguished form is evaluated at $P$. Tensor with the vector slots and take integrated symbols in each case. The [translation bound](../../../wall/current.md#integration-and-gradient-shifts) preserves the inclusions. Both submodules are stable under $\delta$ because $P$ transforms by transport and contraction of any two alternating slots with successive copies of $P$ vanishes.

**Claim.** Modulo the alternating submodule, the $N=3,q=2$ difference can be changed by a $\delta$-boundary to zero at $r\ge5$ and to a current at $r=4$. This uses the relative coefficient of two different orders in the interval action.

## The two chain terms

Keep $g=1$ and put $t=1$ after taking the powers of $t$. We use the [interval solution](../../../../walls/chains.md) with $Kj=(b\wedge\partial j)^\sharp$ and write $B_b X$ for its operator $X\mapsto b_{ab}X^b$ to distinguish it from the gauge metric. Let $j_P$ be the sum of the gauge currents at the two endpoints and $j_G=\operatorname{tr}(JX\,\partial JX)$. They have exterior derivatives $P,G$. The cubic Euler derivatives give $-j_G/2$ on each end. Thus the two source combinations in the interval solution are $j_P-j_G$ and the difference of the gauge currents. Only the first contributes to the cross terms. Write
$$
   U_P=Kj_P,\qquad U_{G/2}=K(j_G/2),\qquad
   \Phi_3=\int b(U_P,U_{G/2})\,\Omega,\qquad
   \Phi_5=\int (B_bU_P)\wedge b\wedge\partial(B_bU_{G/2}),
$$
with the common fivefold volume $\Omega$. The subscripts count copies of $b$. Moving the outer $K$ by parts and using odd parity of the vectors gives
$$
 \int j_P(KB_bKj_G)\,\Omega=-2\Phi_3,\qquad
 \int j_P(KB_bKB_bKj_G)\,\Omega=2\Phi_5.
$$
In the interval action the multiplier of each cross term is $-2/8$ times the corresponding coefficient in $f_P$. For powers one and two the coefficients are $-1/180$ and $1/7560$. Hence at $(N,h,r)=(2,2,3),(3,2,5)$ the slab terms are respectively
$$
                         -\frac{\Phi_3}{360},\qquad
                         -\frac{\Phi_5}{15120}.                         \tag{1}
$$

Here are the exclusions of other terms. Before division by $t$ the order is $2N-r+1$. With two external gauge inputs at least one wall vertex is present. At $l$ loops with $a$ wall vertices and $o$ open edges, $o\le a-1+l$, so the power is at least $a+3l-o\ge1+2l$. Trees of the unmarked transfer have no open edges. Every bulk vertex has one harmonic two-form. An ordinary bulk leaf vanishes by the mean-zero propagator on its vector end. Through power two all bulk vertices here have power zero because the first odd power has been removed. At power one a tree with one wall and bulk vertices must have a bulk leaf. This proves vanishing at $(N,h,r)=(2,1,4),(3,1,6)$. At power two only the pair of wall sources and a path of alternating bulk cubics remain. Both wall vertices are leaves. The two other vector flags of the gravity cubic are harmonic, giving precisely the linearized endpoint source in (1).

At $(3,3,4)$ every tree is a current. Its gauge flags must come from a single leading transport at a wall leaf, since the higher wall terms start at power five. Its vector edge pairs the gauge potential with an exact-shift invariant bulk vertex, so only $P$ occurs. Equivalently use the integrated [gradient test](../../../wall/current.md#integration-and-gradient-shifts). The only possible loop is unicyclic with $o=a$, so all wall vertices lie on one open cycle. Indeed an open bridge has no time differential. All remaining edges are bridges with constant complex currents. Five complex time rows require at least six open cycle edges by common dilation. Yet with $b_{\rm num}$ bulk vertices, the interval count gives $b_{\rm num}+o=5+r$ and $r\le b_{\rm num}$. This excludes that loop. Above $r=6$ at $N=3,q=2$ the derivative bound already excludes two positive gauge slots.

## What changes on the orthogonal side

Before the initial changes, the number of occupied traces plus $r$ is at most $N+1$. The first generator in [the quintic comparison](../initial.md) has two vectors and two forms. It has no open edge. Its closed tree bracket raises the form count by one. In a positive-loop contact every vertex has at least two internal flags, since a bridge gives zero. Each ordinary $bXX$ vertex therefore uses at least one internal vector. As many two-form flags are used internally as there are internal vectors. Hence the external count is bounded by the sum of the form counts of the other vertices. If equality holds, every $bXX$ has exactly one internal vector and its other internal flag is a two-form. This uses all internal vector and two-form slots. In particular a vertex with only closed fields among the other vertices is impossible at equality.

At $N=2$ the initial changes leave the two-gauge terms zero at $r\ge3$. Indeed the first-order input has at most one form in the two-gauge sector, and a one-loop generator insertion has at most two forms in total. The purely closed second-order input has $r\le3$. At $N=3$ the initial changes therefore leave the two-gauge terms zero at $r\ge4$. In the one-loop term with one first-order generator and one quintic, reaching four forms requires equality in the preceding count with a purely closed generator. At two loops the generator supplies at most two forms.

Combine all order-two generators into one, including the change making the order-two interaction [positive in vector jets](../positivity.md). This addition is valid through order three because two order-two insertions require order at least four. The generator has length six. At $q=2,h=0,r=4$ its space is zero by the [dimension calculation](verify.log). At $q=0,h=1,r=5$ even a generator allowing bare vectors must vanish. Its $P\partial_b$ image would be the only change at $N=2,q=2,h=1,r=4$, where both interactions are zero. Substitution is injective there by the free potential polarization of the gauge pair.

It follows that the order-two generator cannot reach $q=2,r\ge5$ at order three. At $q=2,h=3,r=4$ a closed tree uses a pure generator with four forms and the mixed quintic, hence gives a current. A loop would need equality with a purely closed generator. The only contribution modulo currents is an open tree between the generator at $q=2,h=1,r=3$ and the mixed quintic. At $t=1$ the latter equals
$$
           -\frac1{12}\int C\wedge P\wedge G
           =-\frac16\int j_P(U_{G/2})\,\Omega,\qquad b=\partial C.
$$
Since the positive transport cubic acts by $-X^a\partial_a A$, this open bracket acts on the generator by $+U_{G/2}^a\partial_a A/6$. Write $\Gamma$ for the derivation replacing the gauge field by $U_{G/2}^a\partial_a A$, including its derivatives.

## Simultaneous equations

Express the relevant order-two generator as $-Z/360$. The required equation modulo alternating currents is
$$
                             d_{\rm Lie}Z=\Phi_3.                       \tag{2}
$$
The generator with no gauge fields can only contribute an alternating current here. The two-gauge generator with one extra form is zero. Even allowing bare vectors, the domain of (2) has dimension ten. Its alternating submodule has dimension one. The [rank-nine test](waves.cpp) proves this submodule is the entire kernel. A change of $Z$ in that submodule changes $\Gamma Z$ only by a current, since on $P$ the action of $\Gamma$ is Lie transport. Thus (2) may be solved for the present purpose independently of how the other order-two equations were solved.

Use $-Y/360$ for a change at order three in the two-gauge component. Allow $(h,r)=(0,6),(1,5),(2,4)$ in $Y$. The last component is needed only modulo all currents. By (1) the remaining three equations are
$$
 \begin{aligned}
   (\delta Y)_{1,6}&=0 &&\bmod\ \Lambda^7 F,\\
   (\delta Y)_{2,5}&=\Phi_5/42 &&\bmod\ \Lambda^6 F,\\
   6(\delta Y)_{3,4}+\Gamma Z&=0 &&\bmod\ F\otimes\Lambda^4F .
 \end{aligned}                                                       \tag{3}
$$
The coefficient $42$ is fixed by the interval response. All equations admit simultaneous solutions with the vectors of $Y,Z$ differentiated at least twice. The unwanted alternating terms can be lifted by $P\partial_b$ from a generator with $q=0$. No equation at smaller $r$ is used in obtaining this result. The remaining difference modulo alternating currents has $r\le4$ and is a current at four. This subcomplex is preserved by $\delta$, which leaves the form count fixed or decreases it. The [bare vector filtration](../positivity.md#the-bare-vector-filtration) applies within it. In each associated quotient the same translation bound applies to the current and alternating submodules, so taking their quotients is exact. This permits the subsequent calculation with positive vector jets.

## Exact witness

[Dimensions](dimensions.py) use the [five-variable character calculation](../comparison.md#finite-rank-witnesses) with total derivative order $5N+h-2r$ and minimum two derivatives per vector except in the unrestricted order-two generator test. In the [output](verify.log) the first four numbers on each dimension line give the vector cutoff, $N,h,r$. The last two dimensions take the quotient by all currents and by alternating currents respectively. In particular the four targets of (2) and (3) have dimensions $3,1,29,93$.

[Integer waves](waves.cpp) use $p\wedge u$ on each form and transverse polarizations on vectors. The gauge pair with momenta $p_1,p_2$ has current $(p_1+p_2)\wedge p_2$. For the alternating quotient, add the test that swaps the first form with the pair $(p_1+p_2,p_2)$ of momentum and potential. For the quotient by all currents take the test at three times the relative gauge momentum minus three times the original test. These operations annihilate the indicated subspaces. The code selects $126$ independent tests on the full four targets before testing the equations. Independence is certified modulo $251$ and the dimensions above show that the tests detect every rational class. The same determinant and polarization construction as in the [comparison](../comparison.md#finite-rank-witnesses) gives the generator columns. Here the coefficient of the gravitational substitution is two when using $G/2$ waves. For $\Gamma$, choose vector slots $i<j$ among $0,1,2$ and one form slot $l$ among $3,4,5,6$. The exterior sign is $(-1)^{i+j-1+6-l}$ from placing the chosen vectors last among vectors and the chosen form last among forms. Acting on the second gauge slot gives the same sign as on the first after the odd transport crosses the first gauge letter.

The [replay](replay.py) computes the integer matrix with signed overflow traps, then performs integer elimination. The generator rank is 80. Adjoining either source by itself raises it to 81. The dependence requires a ratio of $42$ between the first and the second source coefficients. The script recovers a rational solution and checks all 126 original integer rows after clearing denominators. Run `python3 -IB replay.py` with a C++20 compiler.
