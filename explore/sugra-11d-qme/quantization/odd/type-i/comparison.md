# Comparing the two gauge algebras through two open flags

Use the [slab grading and the common cubic and quintic terms](../slab/order.md). Let $N$ be the order in that grading and $q,h,r$ the numbers of gauge, vector and two-form slots. Write $V_N$ for a ten-dimensional interaction at order $N$. Compare two inputs solving the local equation through $N=2$, one with the exchange symmetry of $E_8^2$ and the other with the orthogonal algebra $\mathfrak{so}_{32}$. Use positive gauge and vector jets for $N\ge2$. All counts of the closed two-form $b$ are allowed.

After a local change of the second input at $N=2$, the **lower sources** of the $N=3$ equation coincide at $q=0,2$. There is no invariant with $q=1$. These sources include all contacts other than the linearized action on $V_3$. The statement uses the whole two-form dependence in both projections.

## Which colour tests suffice

Use the kinetic form $B=\operatorname{Tr}_{\rm ad}/30$, equal to the defining trace on the orthogonal side. For three arguments $U,V,W$ write $f(U,V,W)=B(U,[V,W])$. The unique quadratic and cubic colour tensors up to scale are $B,f$, respectively, imposing exchange symmetry on the product. Indeed the adjoint occurs once in its exterior square and neither algebra has a symmetric cubic invariant. This also follows from the [small colour modules](../../wall/current.md#relative-colour-calculation) for the exceptional algebra and the trace contractions on skew matrices. Test these tensors by closing with $B^{-1}$ and the raised $f$. Their norms are fixed by $\dim\mathfrak g=496$ and the common Killing form. At $q=4$ test only the three pairwise closings with $B^{-1}$.

The only new colour at $N=1$ is the quartic $H$. Write $B_i=B(U_i,U_i)$ on the two factors of the product. In the [quintic convention](../../../../type-i/gravity/classification.md#sufficiency-and-the-four-couplings),
$$
 H_{E}=\frac{B_1^2-B_1 B_2+B_2^2}{4},\qquad
 H_{O}=\operatorname{tr}_{32} U^4 .
$$
For the Laplacian $\Delta_B$ on colour variables defined by the inverse kinetic form, both give
$$
 \Delta_B H=126 B(U,U).
$$
On the two factors the coefficient is $(4\cdot250-2\cdot248)/4$. For the orthogonal algebra the inverse trace contraction sends a matrix $T$ between two contracted generators to $(\operatorname{tr}(T)1-T^{\mathsf T})/2$. Twice the sum from splitting $U^2$ between the two sides of this map gives $2(31+1+31)=126$.

Consider any gauge component of a graph before closing the test slots. Suppress bivalent metric vertices. With $j$ gauge loops, $a$ external gauge flags, $v$ trivalent $f$ vertices and $u$ quartic $H$ vertices one has
$$
                         v+2u=2j-2+a .
$$
A bare metric path or circle satisfies the same count. The sum of these loop numbers is bounded by the graph loop number. Each closing at $q=3$ adds one $f$.

At $N=2$ the known terms consist of two quintics on a tree, a quintic at one loop, and cubic vertices at two loops. Through $q=4$ two copies of $H$ cannot occur, since even an open tree edge between them leaves six gauge flags. With one $H$ there are at most two $f$ vertices after testing. Without $H$ there are at most six. This proves equality of the sources through $q=3$ and on the pairwise closings at $q=4$ by the following reductions.

* A symmetric $H$ with at most two trivalent vertices either has a self-contraction or has two edges to the same antisymmetric vertex. In the first case use $\Delta_B H/12$, and in the second the value is zero.
* A trivalent vacuum component with at most six vertices has a tadpole, a double edge or a triangle, unless it is $K_{3,3}$. The tadpole is zero. A double edge contracts by the Killing form. A triangle is the trace of three adjoint matrices, equal to half the trace with the last two replaced by their commutator by skew transpose. Applying Jacobi on any edge of $K_{3,3}$ gives two graphs with triangles. Bare metric circles give 496.

Suppose $V_2$ has been matched on precisely these tests. At $N=3$ the tree with $V_2,V_1$ uses $q_2\le2$ when $q\le2$, since an open contraction needs at least two gauge flags at each end. A one-loop graph with $V_2$ is a hexagon. Every vertex has exactly two internal flags by the bridge test. Thus $q_2\le4$. For $q_2=4$ both internal flags at the marked vertex must be gauge flags. The other vertices carry no external gauge field and hence are all gauge transport vertices along this cycle. The internal colour contraction and the final two-flag test are exactly the pairwise closing. For $q_2\le3$ the matching is on the full tensor.

The other sources at $N=3$ have two quintics at one loop, one quintic at two loops or only cubics at three loops. Two copies of $H$ in the hexagon would leave at least four gauge flags. With a single $H$ the vertex count gives at most two $f$ vertices. With none it gives at most six. The same reductions apply, independently of the momentum polynomial and the number of external two-forms. At $q=3$ this argument can reach eight trivalent vertices. No equality in that channel is used here.

## Matching the order-two interaction

Set the common nonzero bookkeeping parameter $t$ to one. Write $P=B(\partial A\wedge\partial A)/2$ for the gauge current, $G$ for the gravitational shift $\operatorname{tr}(\partial JX\wedge\partial JX)$ and $JX$ for the Jacobian of the vector $X$. The cubic differential is
$$
 D=d_g+d_{\rm Lie}+(P-G)\partial_b,\qquad
 \delta=d_{\rm Lie}-G\partial_b .
$$
Here $d_g A=A^2$, $d_{\rm Lie}$ is the negative Lie action on coefficients, and $\partial_b$ signifies substitution on all jets of $b$. Both $P$ and $G$ transform as closed two-forms under the transport differential, by invariance of the traces. In particular $d_g P=0$. The three parts $\delta,d_g,P\partial_b$ raise $q$ by $0,1,2$, respectively.

The projected difference of the two interactions $V_2$ is $D$-closed through the tested channels. The operator on the tests is common. In particular the only new contractions from lower $q$ into the four-gauge test use two metrics or two $f$ tensors. We may remove a boundary by the full [generator flow](../../wall/branch.md#changing-the-representative) in the second theory, retaining the induced change to $V_3$. The generator has order two and length six, so the interaction changes by its cubic differential at order two. The marked consistency identity preserves the zero equation through three if it held there initially. At order three the flow can be carried out in finite-rank colours, without requiring the generator to respect a formal trace filtration.

Use $A_+$ for the positive gauge jets stripped of colour, and $F$ for the module of closed two-form jets. Use integrated symbols throughout. The [translation calculation](../../wall/current.md#integration-and-gradient-shifts) applies also with arbitrary $b$ slots. The weight is $5(2+h)>5+5h$. The current inclusion $F\to\Lambda^2 A_+$ stays injective. In fact a pair of momenta $p_1,p_2$ supplies $(p_1+p_2)\wedge p_2$ with the relative momentum free at fixed total.

1. At $q=2$, project the difference to $\Lambda^2 A_+/F$. The term from $q=0$ is killed by this projection, so the result is $\delta$-closed. The quotient row of the rank calculation below removes it by a generator with two gauge slots. Lift an integrated representative of that generator and use its full flow.
2. The remaining difference at $q=0,2$ uses only $X,b,P$ modulo the ideal of products of two or more current jets. Denote the full free current complex by $C$ and this ideal by $I^2$. The ranks give $H^8(I^2)=0$. Moreover $H^7(C)=0$. Indeed put $P'=P-G$. On $b,P'$ the differential in addition to transport is $P'\partial_b$. The anticommutator with $b\partial_{P'}$ counts these two types of slots and commutes with translations. This reduces the cohomology to pure vector symbols. Their vanishing is proved below. The long exact sequence gives $H^7(C/I^2)=0$. Lift the resulting generator by the actual current substitution.
3. At $q=3$ the difference is now $\delta$-closed. After stripping off $f$ the three odd gauge inputs have symmetric momentum dependence. Use the cubic row and lift with $f$.
4. At $q=4$ the difference in the pairwise closing is now $\delta$-closed in $\operatorname{Sym}^2(\Lambda^2 A_+)$. Lift a primitive from the trace row. The Gram matrix of the three metric pairings has diagonal $496^2$ and off-diagonal $496$. Its inverse commutes with permutations, so this lift realizes the prescribed tests including all odd input signs.

Each step keeps the earlier projections unchanged. Restoring the homogeneous powers of $t$ gives the desired comparison.

## Finite rank witnesses

The strict vector calculation uses jets of order at least two. To pass to vector jets of order at least one, take ordinary divergence-free vector cochains of weight five, where a Taylor order $j$ contributes $j-1$. Taking the coefficient of the five translation letters gives integrated weight ten and lowers degree by five. It is a quasi-isomorphism in both the absolute and the linear-field relative complex by the [translation filtration](../../wall/branch.md#translation-comparison-at-fixed-count). In the relative case use vector truncation two, still within the weight bound above. In total ordinary degree twelve the positive linear-field cohomology of $\mathfrak{sl}_5$ starts at degree three. Its remaining relative degrees are at most nine and give at most four integrated vectors. A determinant on five conserving momentum covectors is then impossible, and the required two determinants vanish. Thus the relative vanishing in degree twelve implies absolute vanishing by the Hochschild–Serre filtration.

For the remaining rows use positive vector jets. All are at $N=2$. A current has length two. Each row displays the exact dimension in the specified length and two lower bounds on differential ranks. Their sum equals the dimension. The square-zero identity then proves exactness in characteristic zero.

| Complex | Length | Dimension | Incoming | Outgoing |
|---|---:|---:|---:|---:|
| Strict vectors | 7 | 55 | 3 | 52 |
| $I^2$ | 8 | 318 | 27 | 291 |
| $\Lambda^2 A_+/F$ with $\delta$ | 7 | 447 | 30 | 417 |
| $\operatorname{Sym}^3 A_+$ with $\delta$ | 7 | 217 | 16 | 201 |
| $\operatorname{Sym}^2(\Lambda^2 A_+)$ with $\delta$ | 7 | 83 | 1 | 82 |

[Dimensions](dimensions.py) use [the five-variable Weyl calculation](../../../curvature-coupling/third-order/uniqueness/weight25/rows.py). With $H_j$ the $j$th symmetric power of the derivative labels and excess $j\ge0$, use vector, form and gauge characters
$$
            H_{j+1}H_1^*-H_j,\qquad H_{j+1}H_1-H_{j+2},\qquad H_{j+1}.
$$
Omit excess zero on strict vectors. Alternate the translation resolution with one derivative label per resolution degree. The total excess including that degree is $10-q-2r$, using $q=2s$ for $s$ free currents. The 17th-root grid is exact since the weight is two determinant powers and the lower Laurent exponent from the vector labels and Weyl factor is at least $-8-4$. A spurious equal-modulo-17 weight of sum ten would have one entry at most $2-17$. The orbit sum divides by $16\cdot17^3$. [All counts](dimensions.log).

[Pure vector ranks](pure.cpp) and [mixed ranks](comparison.cpp) use conserving waves over $\mathbb F_{251}$ with transverse vector polarizations. Each form has momentum $p$ and value $p\wedge v$ for a free polarization $v$. The symbols have two determinants and one contraction per vector, followed by the indicated slot permutations. The action of a vector of momentum $q$ and polarization $X$ on this form has momentum $p+q$ and value
$$
                  (p+q)\wedge\big(p(X)v-v(X)p\big).
$$
On a scalar wave the multiplier is $p(X)$. The gravitational substitution on two vector waves is represented by $p_i\wedge p_j\,p_i(X_j)p_j(X_i)$. A common nonzero numerical factor here is removed in the rank calculation by scaling $b$ and $P$ together. The polarized cochains have $X,b,P$ in that order, with divided-power coefficients. For zero-based slots $i<j$ the vector bracket has sign $(-1)^{i+j}$, a transport by slot $i$ has sign $(-1)^{i+1}$, the current substitution has sign $(-1)^h$ and the gravitational substitution has sign $(-1)^{h+i+j}$. In the two-gauge quotient the wave test at three times the relative momentum minus three times the original test kills every current. Only a lower rank bound is needed. The modular tests lift to characteristic zero by preserving total momentum and solving one transverse coordinate at each vector using a nonzero pivot.

Run `python3 -IB replay.py` with a C++20 compiler. [Vector output](pure.log) · [Mixed output](comparison.log)
