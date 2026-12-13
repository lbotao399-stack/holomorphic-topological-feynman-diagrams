# Four-loop integrals on the fourfold and fivefold

The [direct check](2026-12-13-four-periods.py) compares **21 exact bare integrals** with the [lift archive](../../explore/circuit-general/high-four/lifts/values.jsonl.gz). Every rational coefficient of $1,\zeta(3),\zeta(5)$ agrees. It also checks the signs of **all 12,403 archived triples** with independent rational bounds and gives an explicit transfer to additional sources. Here $\zeta(s)=\sum_{m\ge1}m^{-s}$.

| Complex dimension | Positive | Negative | Zero at this assignment | Absolute lower bound for the nonzero rows |
|---|---:|---:|---:|---:|
| 4 | 904 | 859 | 35 | $2^{-44}$ |
| 5 | 5,261 | 5,209 | 135 | $2^{-56}$ |

On the graphs covered by these nonzero rows, every support containing the bivalent vertices admits a nonzero bare value. At every supported vertex and for every ordered component list there is a nonzero integrated word with all edges incident to that vertex. For an insertion this restricts all marks to its spokes. The proof below uses one explicit assignment for all lists simultaneously. The 170 zeros refer to the specified source frames alone.

## Direct integration on the original graphs

The [receipt](2026-12-13-four-periods.json) uses the zero-based [census](../../explore/circuit-general/high-four/census/README.md) indices and the original balanced [source rows](../../explore/circuit-general/high-four/lifts/frames.jsonl.gz). The dimensions before lifting identify which samples to compare. The calculation uses no split-edge map, lift multiplier or parent numerator. The scalar-period backend [assembly/periods.py](../../explore/circuit-general/assembly/periods.py) is shared. The comparison tests the reduction to those periods and their complete sum.

| Seed to target dimension | Prism | Complete bipartite $K_{3,3}$ | Other checked graphs |
|---|---:|---:|---|
| 3 to 4 | 56 | 390 | 527, 998, 1450 |
| 4 to 4 | 136 | 483 | 505, 539, 1106 |
| 3 to 5 | 137 | 2828 | 3794, 6857 |
| 4 to 5 | 553 | 3289 | |
| 5 to 5 | 728 | 3348 | 3600, 4077, 4767 |

Here is the determinant calculation with its sign. Let $D$ be the **target** complex dimension, $C$ the positively oriented four-row cycle matrix and $B$ the reduced edge-by-vertex incidence. Write $t_e>0$ for the original edge times. Solve $B^{\mathsf T} y^0=\lambda$ with zero cotree currents, for the given source rows $\lambda$ with the grounded row removed. View $y^0_e$ as a column vector when isolating one edge. With $C_e$ the cycle column on that edge put
$$
 M=\sum_e t_e C_e C_e^{\mathsf T},\qquad
 F=\sum_e t_e C_e (y^0_e)^{\mathsf T},\qquad U=\det M.
$$
The electrical currents are $y=y^0-C^{\mathsf T}M^{-1}F$. The current matrix has columns obtained by stacking the columns of $C_e y_e^{\mathsf T}$. Denote it by $\Psi$. The [density convention](../../code/htk/CONVENTIONS.md) gives the density as the cofactor omitting the last edge, divided by $t_{\rm last}U^D$. Its sign from omission is positive since the last index is $4D$.

Use stacked columns of the two matrices in each pair, first the left member, then the right. Define
$$
 b_e=(C_e(y^0_e)^{\mathsf T},C_e C_e^{\mathsf T}),
 \qquad L(K)=(KF,KM)
$$
for $4\times4$ matrices $K$. In the square determinant with columns $b_e$ **except the last** followed by all sixteen columns $L(E_{ij})$ for the matrix units in row-major order, subtract $C_e C_e^{\mathsf T}M^{-1}$ times the second block through the linear map $L$ from each $b_e$. The resulting column pair is $(C_e y_e^{\mathsf T},0)$. The lower determinant is $U^4$ since the permutation from row-major to column-major order has sign $(-1)^{6\cdot6}=1$. Thus this large determinant equals the cofactor times $U^4$.

Replace $L(E_{44})$ with $L(I)=\sum_e t_e b_e$ by adding three earlier columns, using one-based matrix indices. Expansion of this last column supplies only $t_{\rm last}b_{\rm last}$. Moving it back across fifteen columns gives the polynomial numerator and density
$$
 P(t)=-\det\big[b_0,\ldots,b_{4D},L(E_{11}),\ldots,L(E_{43})\big],
 \qquad \frac{P(t)}{U^{D+4}} .
$$
The program completes the constant columns to a square basis by adjoining coordinate vectors in reverse order whenever they increase rank. Applying the inverse basis matrix leaves a fifteen-row determinant of linear forms. Multiplication by the signed basis determinant restores the normalization. The determinant is expanded by successive exterior products.

Two more checks per graph differentiate the original equations directly. For the stacked matrix $A=\begin{pmatrix}B^{\mathsf T}\\C\operatorname{diag}(t)\end{pmatrix}$,
$$
 \partial_{t_j}y=-A^{-1}
 \begin{pmatrix}0\\C_j y_j^{\mathsf T}\end{pmatrix}.
$$
Take the cotree rows in component-first order and omit $t_0$. Restoring the fundamental-cycle sign to power $D$ gives the same numerator after multiplying by $U^{D+4}/t_0$. All **42** of these evaluations were nonzero and agreed, including the four rows whose integrated triples vanish.

For each maximal chain of length $\ell$, use suffix variables $u_j=t_j+\cdots+t_\ell$ in chain order. Expand each $u_j^{b_j}$ back into monomials by assigning its $b_j$ individual factors among the summands. If the resulting exponents are $h_i$ and $a=\ell+\sum h_i$, the elementary simplex moment at fixed chain time $T$ is
$$
 \int_{t_i>0}\delta(T-\textstyle\sum_i t_i)
 \prod_i t_i^{h_i}\,dt_i
 =T^{a-1}\frac{\prod_i h_i!}{(a-1)!}.
$$
The signs of cycle columns on one chain disappear in $M$, so $U$ depends only on the chain times. The program sums these moments and evaluates the scalar periods on the suppressed multigraph at level $D+4$. It checks $\sum a=4(D+4)$ and $0<a<D+4$ before the scalar reduction. In total the original determinants give **1,333,868** monomials and **9,383** weighted scalar terms after collecting. The two unreduced primitive examples on the fivefold give
$$
\begin{aligned}
 K_{728}
 &=-\frac{17277905837}{2628159921192960000}
 -\frac{875140271}{48669628170240000}\zeta(3)
 +\frac{10501}{386266890240}\zeta(5),\\
 K_{3348}
 &=-\frac{8162726797}{21901332676608000000}
 +\frac{11260063}{50697529344000000}\zeta(3)
 +\frac{41}{402361344000}\zeta(5).
\end{aligned}
$$

## Signs of the full archive

For $s=3,5$, set $r=24$ and $m=64$. Choose rational coefficients $a_j$ successively for $s-1\le j\le r$ so that the polynomial
$$
 H(z)=z^s(1+z)^r-
 \sum_{j=s-1}^{r}a_jz^j\big((1+z)^r-(1+z)^{r-j}\big)
$$
vanishes through degree $r+1$. At step $j$ divide the residual coefficient of $z^{j+1}$ by $j$ to obtain $a_j$. Writing $H_i$ for its final coefficients and $R(n)=\sum_j a_j/n^j$ gives
$$
 n^{-s}-R(n)+R(n+1)=\frac{H(1/n)}{(1+1/n)^r}.
$$
For $n\ge m$ the absolute value is bounded by $(m/n)^{r+2}\sum_i |H_i|m^{-i}$. Summing and using the integral bound on the positive decreasing power gives
$$
\left|\zeta(s)-\sum_{n=1}^{m-1}\frac1{n^s}-R(m)\right|
\le\left(1+\frac{m}{r+1}\right)\sum_i |H_i|m^{-i}.
$$
All arithmetic is rational. The resulting intervals certify the bounds above for every archived nonzero triple. Each archived zero has all three coefficients zero. This argument requires no independence between the two zeta values.

## Exact transfer to arbitrary supports and spoke insertions

Choose any subset of branch vertices to add to the minimum support. At each add $x(1,\ldots,1)$ and subtract their total at one bivalent vertex carrying a nonzero weakly negative row. Such a vertex exists because every archived bivalent row is nonzero, has entries all of one weak sign and the rows balance. Let $p(x)$ be the resulting bare integral. A fixed invertible change of source coordinates sends the added direction to one coordinate. Only the four cycle rows in that component vary and they vary linearly. The change of coordinates contributes a constant determinant to the fourth power. It follows that $\deg p\le4$.

For each $j=0,\ldots,4$ all original current coordinates have absolute value at most
$$
 A=\sum_v\max_i|\lambda_v^i|+8s\le64,
$$
where $\lambda$ denotes the initial sources and $s$ counts the branch vertices. Indeed, in a tree the current is the sum on one side of a cut, and the electrical solution is a convex combination of tree flows. The added vertices and the balancing vertex account for at most $8s$. The last inequality is checked on every row of the archive.

On the positive time simplex the original density is the signed cotree-current Jacobian. Wherever the Jacobian is nonzero the cotree currents determine all currents by the incidence equation, and $\Psi(y)t=0$ then determines the unique normalized ray since $\Psi$ has rank $4D$. The map is therefore injective on its regular locus. The zero-Jacobian locus contributes zero to the absolute integral. Change of variables bounds that integral by the volume of the box containing the cotree currents, giving $|p(j)|\le(2A)^{4D}$.

The sum of the absolute coefficients of the Lagrange basis polynomial at $j$ on $0,1,\ldots,4$ is
$$
 \frac{\prod_{0\le h\le4,\ h\ne j}(1+h)}{j!(4-j)!}
 =\binom{5}{j+1}.
$$
Summing gives $31$. Thus the **same rational assignment** $x=2^{-256}$ works for all additional supports, since
$$
 |p(2^{-256})-p(0)|\le31\cdot128^{20}2^{-256}<2^{-57}.
$$
Every nonzero archived value keeps its sign. Apply the same matrix $I+\mathbf1\mathbf1^{\mathsf T}$ to all source rows viewed as vectors. This multiplies the integral by $(D+1)^4$ and makes every component nonzero at every supported vertex. Clearing denominators by the common factor $2^{256}$ gives integer assignments if desired.

At a supported vertex $v$, write $\epsilon_{ve}$ for $+1$ on outgoing edges and $-1$ on incoming edges. For any ordered list of components $i_1,\ldots,i_k$, use the final transformed source rows in
$$
 \prod_{h=1}^k
 \frac{\sum_{e\ni v}\epsilon_{ve} y_e^{i_h}}{\lambda_v^{i_h}}=1 .
$$
Integrating after expansion proves that some length-$k$ word in edges incident to $v$ has nonzero integral. The assignment works at all lengths, including zero. The proof permits repeated edges and does not determine a particular ordered word. At the root every chosen edge is a spoke. This statement concerns the individual graph integral before any color or superfield contraction.

| Orbits reached from nonzero rows in this archive | Fourfold | Fivefold |
|---|---:|---:|
| Graphs | 1,763 | 10,470 |
| Arbitrary supports | 65,016 | 445,159 |
| Degree two insertion | 4,362 | 52,383 |
| Degree three insertion | 3,274 | 26,562 |
| Degree four insertion | 813 | 4,512 |
| Degree five insertion | 63 | 255 |
| All eligible insertions | 8,512 | 83,712 |

Run `python -B notes/reviews/2026-12-13-four-periods.py` from the repository root to compare the checked-in receipt. The program reads the two compressed archives and uses the census generator, the original graph conventions, python-flint and the existing scalar tables at levels eight and nine.
