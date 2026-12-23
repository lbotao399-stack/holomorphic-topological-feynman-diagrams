# Detecting a first odd coefficient through interval order nine

Consider a positive exchange-invariant ten-dimensional source of length $2N+4$ at [interval order](order.md) $3\le N\le9$. Use $D,P,G,R$ as in the [fourth-order calculation](four.md). The following assertion concerns the cubic differential. It requires no existence assumption at order $N$.

If a polynomial in the differentiated vectors and the closed difference current $R$ is $D$-exact on the actual two gauge algebras, it is already $d_0$-exact on the free $R$ jets. This holds separately at every degree in $R$.

## Lifting a primitive

Restrict each gauge algebra to $\mathfrak{so}_{16}$ and average each orthogonal reflection. Lift the primitive to formal skew vector traces using orthogonal invariant theory, including the slot permutations and total translations. Use the same metric normalization as at [one wall](../../wall/projection.md#returning-to-the-bulk). Through $N=6$ the lifted identity is exact since the formal traces are independent through length sixteen.

In general the error lies in the trace kernel, and is $D$-closed by the cubic identity. Here the tested free polynomial is $d_0$-closed. To see this, test the $d_0$ image using $R$, which is a sum of currents with sixteen mutually orthogonal Cartan colours after a scalar change on the second factor. There are at most eleven currents, so one distinct colour per pair detects the whole symbol by the [potential and gradient test](../../wall/current.md#independent-injectivity).

Let $K$ denote the [kernel for one trace algebra](../../wall/kernel/). At total length through twenty-three the kernel for the two factors is the direct sum of $K$ on one side times the other formal trace algebra. Indeed each $K$ begins at seventeen. Filter by $h-r$ as in the [current comparison](four.md#a-cohomological-test-independent-of-pure-gravity). On the gauge page compute $K$ first at a point and with the second algebra as a separate factor. The [translation freeness](../../wall/paths/README.md#why-integration-costs-no-additional-gauge-degrees) justifies this order, including the spectator forms and positive vector truncation.

Write $q$ for the gauge degree in $K$ alone and $E$ for the five first-jet directions. The [lowest point module](../../wall/paths/nineteen.md) and [degree-twenty bound](../../wall/paths/twenty.md) give
$$
 \begin{aligned}
 H^q(K)&=0 &&(q<19),\\
 H^{19}(K)&=\operatorname{Sym}E\otimes(\det E)^3\otimes
                       \operatorname{Sym}^2(\Lambda^2 E),\\
 H^{20}(K)&:\quad \mu_2\le7,\quad\mu_3\le6 .
 \end{aligned}
$$
Here $\mu_i$ are row lengths. Thus determinant seven has zero error cohomology. At determinant eight or nine the following exclusions apply.

* At $q=19$ eliminate the five free translations in favour of spectator momenta. There are at most one or three spectator slots respectively. In the other gauge factor only a single two-form current can occur, costing two slots. Each spectator adds at most one vertical and one horizontal strip, using the closed four-form description of a vector. Before the horizontal strips the width is at most $5+1$ or $5+3$. Fewer than five horizontal strips cannot create a full new column. This excludes the required determinant power $N+h$.
* At $q=20$ and determinant eight there is no spectator and $\mu_2<8$. At determinant nine there are at most two spectators. After the vertical strips the third row is at most eight. Even with both horizontal strips the fifth row is at most eight.
* At $q=21$, determinant nine, there is one vector or one form. Write it as the divergence of a skew bivector or the exterior derivative of a potential, respectively, integrating off the potential derivatives. This is injective by translation freeness. The point tests are the tenth determinant after tensoring with $\Lambda^3 E$ or the ninth after tensoring with $E$. At $q=22$ the scalar test is the ninth determinant itself.

For the last tests use the [no-cycle frame](../../wall/paths/frame.md). The [enumeration](current.py) leaves no profile in the vector case. In the form and scalar cases every profile has zero slack. The outgoing tests have [full column rank](current.log), with all three linear-strand recursion indices included. The script also checks the form test using an undifferentiated free two-form before passage to the closed quotient. In these gauge degrees the terms with cycles are supplied by one two-form times the gauge module in degree nineteen or twenty by the [cycle calculation](../../wall/paths/nine.md#the-three-largest-gauge-degrees). The degree-nineteen factor after adjoining the cycle has third row at most six. The additional marked exterior power adds at most one. The degree-twenty factor after adjoining a cycle has fourth row at most seven. Neither can reach the indicated determinants.

This proves vanishing on the gauge page at the required total lengths, hence a primitive of the error in the kernel. Subtract it. Project the exact formal identity to products of cyclic degree two in each factor. The projection commutes with $D$ by [Lie substitution and transport](../../wall/projection.md#returning-to-the-bulk), since the new gauge current multiplies by one more cyclic degree-two factor. In this formal sector free currents compute gauge cohomology in all lengths. The same $h-r$ filtration and the contraction of $b,P-G$ as in the fourth-order calculation finish the proof.

## Application with a specified lower solution

Suppose a joint bulk and lower-wall solution is given through determinant $N$ with all odd powers below this determinant removed. Delete the remaining odd terms at determinant $N$ and reflect. Write $A_w$ for the omitted coefficient with $w$ field strengths, hence power $2N+1-w$ of $t$. Each $w$ is even and $d_0 A_w=0$, since only the transport cubic can enter its odd equation at this determinant. After division by $t$ and setting $t=1$, the same wall and transfer calculation as in (1) of [order four](four.md) gives the source class represented by
$$
                   -\sum_{w\,\mathrm{even}} 2^{1-w} A_w(X,R).
$$
Indeed on the free-current complex set $P-G=0$, so the two shifted currents become $R/2,-R/2$. Their other terms are removed by the $b,P-G$ contraction.

Consequently the transferred lower solution extends by a positive order-$N$ interaction if and only if each of these fixed-count coefficients is a vector-transport boundary. For the forward implication use the injection proved above. For the converse lift each primitive by current substitution and include the contracted terms. These statements do not assume that the higher ten-dimensional equations themselves have been solved.
