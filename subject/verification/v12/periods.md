# Period reductions and the ten certificates

Independent AI check of [§6](../../foundations/text/sections/s06_locality.tex), [§7](../../foundations/text/sections/s07_moves.tex) and [§8](../../foundations/text/sections/s08_periods.tex). The only data supplied to [periods.py](periods.py) are the published graph labels, edge lists and proposed integration orders in [RING.md](../../foundations/periods/RING.md). [Exact replay](periods.log).

## 6.4, 7.3, 8.2. Scalar identities

Fix one original edge time at one. With $S$ two-terminal, trees containing the added edge correspond to trees on $S/pq$, and the remaining trees to trees on $S$. Introduce a positive Laplace variable $s$ for the denominator. The extra integral in the dressed period is

$$
\begin{aligned}
&\frac1{\Gamma(A+B)}
\int_0^\infty s^{A+B-1} e^{-sU_{S/pq}}
\left(\int_0^\infty t_*^{A-1} e^{-sU_S t_*}\,dt_*\right) ds\\
&=\frac{\Gamma(A)}{\Gamma(A+B)}U_S^{-A}
\int_0^\infty s^{B-1} e^{-sU_{S/pq}}\,ds
=\frac{\Gamma(A)\Gamma(B)}{\Gamma(A+B)}
U_S^{-A}U_{S/pq}^{-B}.
\end{aligned}
$$

With positive integrands this holds even for a divergent outer integral, interpreted as an equality in the extended nonnegative reals. A finite value needs outer convergence.

For a planar graph, a cycle on one side separates the faces on the other, so the complement of a primal tree is connected in the dual. Euler's formula makes it a dual tree. In the gauge $t_k=1$ the change $t_e\mapsto t_e^{-1}$ has absolute log-Jacobian one. Each dual cotree contributes $\prod_{e\in\mathcal T} t_e$ for a primal tree $\mathcal T$, hence the reciprocal substitution sends each logarithmic exponent $\alpha_{\pi(e)}$ to $q-\alpha_{\pi(e)}$. This proves 7.3 including convergence in both directions.

For 8.2 multiply the density by $U_G/U_G$. The cotree of any tree contains at least $h(S)$ edges of each subset $S$. Thus its shift adds exactly $h_G$ to the total degree and at least $h(S)$ on $S$. Every strict convergence inequality survives at $q+1$ separately.

## 7.9, 8.8, 8.19. Convergence before integration

Take $n\ge1$, $T=0$ or $T=1$ with $n$ even. If $T=1$ and $n$ is odd, the local form vanishes. A cut into two nonempty edge blocks meeting at one vertex contradicts $Dn=N-1$ by summing the local inequalities. Thus series and parallel moves start on a biconnected graph.

For any proper nonempty edge set $S$, substitute $rt_e$ on $S$, leaving the other times positive. A maximal forest of $S$ extends to a spanning tree, so the lowest power of $r$ in $U$ is exactly $h(S)$. The current $y$ stays bounded. Indeed a real unit dipole has directed current along decreasing electric potential and decomposes by subtracting positive path flows of total weight one. Apply this to each root dipole of the source. Also $Uy$ is polynomial by solving $B^{\mathsf T}y=\lambda$ first on a tree, then subtracting $C^{\mathsf T}M^{-1}Ct$ times that solution. Consequently every source coefficient of $Uy$ has $S$-degree at least $h(S)$. A lower-degree polynomial cannot vanish on the entire positive orthant.

At the common pole $q'=(H+T/2)(n+1)+|m|$, the signed cofactors of $U^{q'}\Omega_\Gamma\prod_m y$ are polynomial. Horizontality gives $t_l f_k=t_k f_l$ for signed cofactors $f_k,f_l$. For $N>1$ coprimality implies $f_k=t_kQ$ with the same polynomial $Q$ for every $k$. To bound the smallest $S$-degree choose $k\notin S$. For $T=0$ there are $Hn+|m|$ factors of $Uy$. For every $t^{\alpha-\mathbf 1}$ of $Q$ this gives

$$
\sum_{\substack{e\in S\\\mathrm{edges}}}\alpha_e-q'h(S)
\ \ge\ |S|+(Hn+|m|-q')h(S)
=|S|-Hh(S)\ge1 .
$$

For $T=1$ expand the real block as a minor of $C$ times a scalar Gaussian pairing of the chosen edges. Let $s$ count real slots in $S$. In each of the $H$ holomorphic directions a nonzero minor uses a cotree, giving $s\le |S|-Hh(S)$. The scalar factors are entries of $C^{\mathsf T}\operatorname{adj}(M)C$. To bound them use the orthogonal projection $t^{1/2}C^{\mathsf T}M^{-1}Ct^{1/2}$ after rescaling. A pair inside $S$ can lose at most one degree relative to $U$. A pair with just one edge inside loses at most one half by the projection bound and hence loses **zero** by polynomial integrality. No loss occurs if both edges lie outside. At most $\lfloor s/2\rfloor$ pairs lie inside. Thus

$$
\begin{aligned}
\sum_{\substack{e\in S\\\mathrm{edges}}}\alpha_e-q'h(S)
&\ge |S|+(Hn+|m|+n/2-q')h(S)-\lfloor s/2\rfloor\\
&\ge \tfrac12\big(|S|-(H+1)h(S)\big)\ge\tfrac12 .
\end{aligned}
$$

The total exponent is $nq'$ by homogeneity. In each ordered sector the ratio of successive times has exponent at least the corresponding strict margin minus one, since a greedy tree attains all prefix minima simultaneously. This proves absolute convergence of every monomial at both kinds of pole without a separate integral-convergence input. At $n=0$, $N=1$, use the single-edge kernel directly. The cofactor divisibility and the cycle-period count above require $N>1$.

## 7.24, 8.7–8.10 and 8.14. Beta factors and counts

Fix an unmerged edge time and use positive log measures on a pair. For series take $s=t_1+t_2$, $x=t_1/s$. For parallel take $s^{-1}=t_1^{-1}+t_2^{-1}$, $x=s/t_1$. The absolute measure in either case is $d\log s\,dx/(x(1-x))$. The parallel tree polynomial differs from the reduced one by $t_1+t_2=s/(x(1-x))$. The scalar products, including the measure, reduce as

$$
\begin{array}{c|cc}
 &\text{new log exponent}&\text{integrated factor}\\ \hline
\text{series}&a_1+a_2&B(a_1,a_2)\\
\text{parallel}&a_1+a_2-q&B(q-a_1,q-a_2).
\end{array}
$$

The last pair, a bigon, has $a_1+a_2=q$ and value $B(a_1,a_2)$. Positivity forces each beta argument positive and the reduced integral finite. The new parallel power is positive by the original strict inequality on the pair. The exponent of a network $N$ equals $\sum_{\substack{e\in N\\\mathrm{edges}}}\alpha_e-qh(N)$ by induction.

For integer $q$ all factors are rational. For strictly half-integral $q$, each beta factor contributes one $\pi$ precisely when both arguments are strictly half-integral. In series this requires two odd loop ranks, in parallel two even ranks. At the last parallel node the two arguments are exchanged by $a_1+a_2=q$. This proves the stated recursion, including the last beta factor. An odd total loop rank is incompatible with integral input powers at a strictly half-integral pole.

No simple core of minimum degree three has fewer than three loops. Through three loops only $K_4$ occurs, with no parallel reduction if the initial rank is three. The two-loop theta has exactly one factor $\pi$ at a strictly half-integral pole. At four loops the new cores have five or six vertices. Their complements are two disjoint edges with an isolated vertex, or a two-regular graph on six vertices. This gives $W_4$, the prism and $K_{3,3}$. The sharper zeta spans of 8.9 and 8.14 use the wheel input and, for the latter two graphs, the conditional three-point input.

Each move removes one edge. With a fixed reduction history, a core edge has half-integral shift determined solely by its network rank. Add $1/2$ to each of the $m_C$ shifted positive powers. Counting positive integer compositions before and after reduction gives the bounds

$$
\binom{nq'-1}{N-1},\qquad
\binom{q'h_C+m_C/2-1}{|E_C|-1}.
$$

These count candidate powers. They do not estimate bit complexity. The $N-2$ moves in a series–parallel graph leave only the terminal beta integral.

## 8.16–8.21. Verification from graph data

For a simple biconnected core of rank $h$ with minimum degree three, $4\le |V|\le 2h-2$ and the degree sum is $2(h+|V|-1)$. The enumeration fixes degrees in increasing order and decides all higher neighbours of each vertex at one step. Each graph in that labelling is obtained once. Deleting each vertex tests biconnectivity. The resulting sets agree exactly with all degree-sorted permutations of the proposed graphs.

| Loop rank | Sorted labellings | Classes | Certified orders |
|---|---:|---:|---:|
| 3 | 1 | 1 | 1 |
| 4 | 73 | 3 | 2 |
| 5 | 20,174 | 14 | 7 |

The code enumerates every tree by joining components and sets the last time in each order to one. At every subset of previous variables it intersects available reductions. Each accepted parent contributes the primitive nonmonomial irreducible factors of all slopes, intercepts and pair determinants. A zero slope or zero intercept adds no pair factors beyond those already present. FLINT factors over the integers, and a leading-sign choice identifies rational associates by Gauss's lemma.

An undefined, nonlinear or larger-than-50 parent is skipped in full. If no parent remains, the subset is undefined. For each defined subset, induction shows that every accepted parent includes the exact Fubini parent and is linear in the eliminated variable. Its reduced set therefore includes the exact reduction. Intersecting fewer parents only enlarges the answer. Every required prefix was defined. Intersecting on the fly may stop once every factor in the preceding intersection has occurred.

For a letter $-b/a$ with $a\ne0$, successive limits at zero in the prescribed order compare the lexicographically smallest exponent vectors of $a,b$. At the first unequal exponent the result is zero or infinity. Equal exponent vectors require the coefficient ratio, which the code checks exactly. Each of the ten orders passes every prefix and yields only $0,-1,\infty$. No other proposed reduction enters the conclusion.

For a convergent core period with integer $q$, the first edge and its complement give $0<a=\alpha_{\sigma_1}<q$. Deletion and contraction supply the slope $A$ and intercept $B$. Positive integration gives

$$
\int_0^\infty t^{a-1}(At+B)^{-q}\,dt
=\frac{(a-1)!(q-a-1)!}{(q-1)!}\,A^{-a}B^{a-q}.
$$

All denominator factors lie in the first reduction, apart from monomials. This leaves a weight-zero rational integrand in $N_C-2$ variables. **Using the imported Axiom 8.16**, each remaining integration adds at most one unit of weight. The remaining integrals are finite by positivity and Tonelli. The kernel reduction at $T=0$ has rational factors. Thus

$$
N_C-2=|V_C|+h_C-3
\le \min(2n-2,(H-1)n+2)+n-3 .
$$

The bigon has weight zero. Products obey the sum of the weight bounds by multiplying nested zeta series and sorting the summation indices, merging equal indices. This gives the ring assertion for the stated subset. The eight excluded cores, general half-integral poles and Brown's imported integration theorem receive no additional certification here.

## 8.11. Cost of a determinant and its average

**Scope correction.** The identity $\mathfrak f=c_{\mathfrak A}\det\mathfrak L$ with $n^2-1$ homogeneous linear rows holds directly for $T=0$. For $T=1$ it holds for the auxiliary $\mathfrak f^\xi$ before averaging. The degree of the final nonzero $\mathfrak f$ is $n^2-1-n/2$. On the three-edge bond with $H=0,T=1$, $n=2$, the real form is $\pm\iota_E(dt_1\wedge dt_2\wedge dt_3)/(2U^{3/2})$. Thus $\mathfrak f=\pm U/2$ has degree two, while a nonzero determinant of three homogeneous linear rows has degree three. The determinant counts in the text already allow for the average. On a zero numerator take the immediate zero route, since divisibility of zero imposes no finite maximum on $k_U$.

Here is a direct block elimination proof. First take $D$ holomorphic columns and the particular flow $y_0$ on a tree. Use $y=y_0+C^{\mathsf T}\ell$ and $\mathfrak X=\binom{M}{-\ell^{\mathsf T}M}$ of 8.11. In the vector space of $(n+D)$-by-$n$ matrices take the following columns, $n^2+N-1=(n+D)n$ in all,

$$
\mathfrak X\mathbf e_{ij}\quad(1\le i,j\le n),\qquad
\binom{C_{\cdot e}}{y_{0,e}} C_{\cdot e}^{\mathsf T}\quad(e\ne e_0).
$$

Add $\ell^{\mathsf T}$ times the upper block to the lower block in every column. The first set is now supported in the upper block with determinant $U^n$. The lower part of the second set is $y_e C_{\cdot e}^{\mathsf T}$, precisely the selected cofactor of the holomorphic wedge. Alternatively replace the last diagonal column of the first set by the sum of all diagonal columns, namely $\mathfrak X$. Subtracting multiples of the second set leaves $t_{e_0}$ times the missing edge column. Cancelling this time against the radial cofactor gives $\mathfrak f$ up to sign. If the static edge columns are dependent the determinant vanishes. Otherwise eliminating those columns leaves $\mathfrak L$ of size $n^2-1$ and the static pivot factor $c_{\mathfrak A}$.

For $T=1$ replace one holomorphic column by independent centered real variables $\xi_e$ of variance $1/(2t_e)$ in the particular flow. Projection to the stationary flow gives the covariance in [the heat check](heat.md). The determinant is homogeneous of degree $n$ in $\xi$, since exactly $n$ matrix entries form the last row of the matrix space. A monomial with $\xi_e^{\alpha_e}$ carries at least $\alpha_e-1$ factors of $t_e$ because only one static column uses that edge. Wick averaging keeps only even $\alpha_e$ and divides by $t_e^{\alpha_e/2}$, preserving polynomiality. For $n=2$ each coordinate vector extracts a pure square. For $n=4$ each pair uses the sum of the two evaluations on $e_i+e_j,e_i-e_j$ divided by two, followed by subtraction of the two pure fourth powers. This gives at most $N$ and $N+2\binom N2=N^2$ evaluations respectively. No single determinant of the stated degree represents the averaged numerator.

Under scaling on $S$, the varying columns lie in the image of right multiplication by all matrix units on $\mathfrak X_S$. This image has dimension at most $n r^*(S)$. Each matroid component of $S$ supplies an independent vector in the static span by projecting the cycle row space onto the span of that component along the others. Their images are independent since their upper blocks are sums of positive outer products on independent subspaces. Thus the quotient loses at least $\operatorname{cc}^*(S)$ dimensions. Every minor has scaling degree bounded by the remaining dimension. Averaging can only reduce this degree. A cotree maximizing its intersection with $S$ gives $\deg_S U=r^*(S)$ for the highest degree. Each $Uy$ has degree at most this by the bounded-current argument for large positive scaling. The product and exact division therefore give

$$
\deg_S\mathfrak p\le (n+|m|-k_U)r^*(S)-\operatorname{cc}^*(S).
$$

For a whole chain, rank and component count are one. A degree-$j$ minor before averaging has at most $\mathfrak M_j$ terms by distributing at most $n-1$ powers per chain. A Laplace step from size $j$ has $\binom{n^2-1}j$ column sets and $n^2-1-j$ extensions with at most $N\mathfrak M_j$ coefficient products each. A Bareiss update uses two products of $j$-minors. Exact polynomial division by the previous pivot takes at most one multiplication by that divisor per quotient term in leading-term division, giving $\mathfrak M_{j+1}\mathfrak M_{j-1}$ products. There are $(n^2-1-j)^2$ updated entries. These recover the two arithmetic counts per determinant, with nonzero pivots selected when needed.

The absolute coefficient sums of static and varying columns are at most $\mathfrak h^2$ and $N|C|_\infty\mathfrak h$ respectively. The tree-current coordinate is a cut sum of a balanced source, bounded by half the sum of the absolute source components. Multiplying column sums bounds the absolute determinant coefficient sum. The real averaging multiplier is at most $(n-1)!!/2^{n/2}$ by counting pairings within equal-edge groups among all pairings. This proves the height bound.

After exact division the degree is $nq-N=\mathfrak d$. Integration on each chain simplex gives the factor $\prod_{e\in\mathsf c}a_e!/(\bar a_{\mathsf c}+|\mathsf c|-1)!$ and log exponent $\bar a_{\mathsf c}+|\mathsf c|$. Forming the numerator and denominator products needs at most $N+|\mathsf{Ch}|$ coefficient multiplications per monomial with precomputed factorials and reciprocals. Each chain degree lies between zero and $b-1$. There are at most $3n-3$ chains by minimum degree three after suppression. Distributing each chain degree over its edges gives the binomial products in 8.11 and setting one time to one gives the printed interpolation bound. Adding the incidence vector of any fixed cotree preserves the constraints when $k_U$ decreases by one, since it adds at most $r^*(S)$ to each subset and exactly $n$ in total. The injection also works on individual monomials. These estimates bound coefficient products and candidate supports, independently of the measured running times.
