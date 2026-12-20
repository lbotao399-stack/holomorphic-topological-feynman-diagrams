# Local BV brackets and marks

Independent AI check of [§9](../../foundations/text/sections/s09_quantization.tex), [§§9.31–9.41](../../foundations/text/sections/s09_marked.tex) and [several marks](../../foundations/bv/marked/common.md). The calculation below uses direct block permutations, including the curvature term, without introducing auxiliary variation parameters to compute the Leibniz or two-mark signs. Rightmost derivatives act first.

## 9.4–9.6 and 9.39. Boundary of the current integral

Use the graph, grounded incidence matrix $B$, cycle matrix $C$, cycle metric $M=CtC^{\mathsf T}$ and $U=\det M$ of §2. For the real covariance $A=-dM\,M^{-1}\wedge dM/2$, differentiate in the exterior algebra.

$$
dA=-\tfrac12 dM\,M^{-1}\wedge dM\,M^{-1}\wedge dM
=\tfrac12\big(dM\,M^{-1}\wedge A+A\wedge M^{-1}dM\big).
$$

Apply the first variation of $\operatorname{Pf}(gAg^{\mathsf T})=\det(g)\operatorname{Pf}(A)$ entrywise to this expression. The even entries of $A$ commute with the one-forms. Thus

$$
d\operatorname{Pf}(A)=\tfrac12\operatorname{tr}(M^{-1}dM)\operatorname{Pf}(A),
\qquad d\rho_n=0,
\qquad \rho_n=U^{-1/2}\operatorname{Pf}(A).
$$

The cycle currents $J$ satisfy $dy=C^{\mathsf T}dJ$ and $MdJ=-C\,dt\,y$ by differentiating the two Kirchhoff equations. Every holomorphic differential is in the top wedge of the $dJ$'s. Consequently multiplication by any finite current word preserves closedness at $\kappa=0$.

For any nonempty subset of edges $S$, a basis starting with its $\ell(S)$ internal cycles requires $D\ell(S)$ differential factors supported there. This holds also for real means. The Euler contraction annihilates the form by $Cty=Ct\bar w=0$ and $\iota_E dM=M$. Restrict to a transversal $t_e=1$ with $e\in S$. Only $|S|-1$ such differentials remain. Hence $D\ell(S)\ge|S|$ implies zero, proving the support assertion even for nonzero $\kappa$. At $D\ge2$ the edge count on induced subgraphs gives exactly the tightness test after repeating each edge $D-1$ times. A subset of repeated edges has at most the count of the corresponding full induced set.

On the upper section $\max t=L$, use the increasing edge order of one sector and the square roots of successive ratios. A fundamental cycle of the greedy tree has only earlier tree edges. Scale column $r$ of $t^{1/2}C^{\mathsf T}$ by the inverse square root of its chord time. The scaled Gram matrix is the identity plus the transpose of the tree block times itself. Its inverse and oriented orthonormalization are smooth on the closed cube. At a zero ratio the frame splits into inner and outer blocks. The real covariance in the orthonormal frame $F$ equals $2\,dF^{\mathsf T}(1-FF^{\mathsf T})\wedge dF$, since the unscaled matrix $S=t^{1/2}C^{\mathsf T}$ has $dS^{\mathsf T}\wedge dS=0$ and $2S^{\mathsf T}dS=dM$. The real mean is $2\mathrm i F^{\mathsf T}d\sqrt t\,\bar w$. It restricts to zero on inner edges. All currents are smooth by the tree average after cancelling the greedy cotree monomial.

The outer voltages at the inner vertices coincide in the limit. Summing their conservation laws adds the sources, while each inner source subtracts its incident exterior currents. Differentiating those currents supplies outer $dJ$'s already present. A collapsed set of $k$ edges and cycle rank $\ell$ therefore needs $D(n-\ell)$ outer slots on $Dn+1-k$ coordinates. This gives $k\le D\ell+1$. The local count forces equality and connectivity. An omitted internal edge becomes a zero self-loop in the quotient.

The sign can be obtained by **tree minors**. Choose a tree in the cluster and lift a tree of the quotient. Use the resulting fundamental cycles, inner chords first. Eliminate the incidence entries on the tree columns. The sign of the full incidence/cycle determinant is the product of the tree minor sign and the complementary chord minor sign, since the remaining Gram determinant is positive. Adding the inner columns at the pivot and then putting the two tree blocks before the two chord blocks gives

$$
\varepsilon_A\pi_V\chi_A\chi_{G/A}
(-1)^{\ell(|V_{G/A}|-1)} .
$$

The radial boundary contributes $\varepsilon_A(-1)^{|A|+1}$. Regrouping directions contributes $(-1)^{\binom H2\ell(n-\ell)}$. A nonzero inner real block has even $\ell$ for $T=1$, and $\ell=0$ for $T\ge2$ by the Pfaffian square. Hence there is no further real interchange sign. The extra exponent $D\ell|V_{G/A}|$ is even. This proves the signed face factor of 9.6 and 9.39. The independent current identity below detects the direction sign.

For the finite box, the coefficient of a corner with lower edge $j$ and upper edge $f$ in increasing free-coordinate order is the sign of the permutation putting $j,f$ first, namely $(-1)^{j+f-\mathbf1_{j<f}}$. Same-side corners have opposite coefficients. Upper and lower sections have equal integrals of $d\omega$, since the two sections with opposite orientations form the boundary of the box. At fixed $L$ the smooth extension just proved allows the lower cutoff to go to zero on the upper section. Common sector interfaces cancel. At $\kappa=0$ the sum vanishes by closedness. At nonzero $\kappa$ the upper section retains the full outer Gaussian.

## An exact test for the odd-loop split

For $T=0$, $H=D\ge2$, use the composite $\Theta_{1,D,D+1}$ in §9 path order, labelled by internal vertices, then $w,u$. Write $\bm\lambda_2,\bm\lambda_3$ for the ordered internal momenta of the two longer paths. At the inner polygon face average the exterior current over the simplex. Its $D+1$ successive partial sums have equal weight, giving the contribution

$$
\frac{[\bm\lambda_3]}{(D!)^2}
\left[\lambda_w+
\sum_{\substack{1\le j\le D\\\mathrm{path\ three}}}
\frac{D+1-j}{D+1}\lambda_{v_{3,j}},\bm\lambda_2\right].
$$

Here brackets are the §9 determinants. A short-path edge collapse violates the local count in the quotient. Collapse long-path edge $i$, $0\le i\le D$, at its endpoints, producing $\Theta_{1,D,D}$. In its weighted source $\bar\lambda_\star$ the coefficient of $\lambda_{v_{3,j}}$ is $(D-j+\mathbf1_{j>i})/D$. Its ordered kernel is the product of the two §9.15 determinants divided by $(D-1)!(D+1)!$. Its face sign is $(-1)^{i+1}$.

To add these determinants, expand each merged column on path three. The minor omitting $j$ occurs at $i=j-1,j$ with opposite signs. The weighted sources at those two positions differ by $\lambda_{v_{3,j}}/D$. Multilinearity and expansion in that omitted column give

$$
\begin{aligned}
&\sum_{\substack{0\le i\le D\\\mathrm{long\ path\ contractions}}}
(-1)^i[\bar\lambda_\star(i),\bm\lambda_2]
[\bar\lambda_\star(i),\bm\lambda_3(i)]\\
&\quad=\frac{[\bm\lambda_3]}{D}
\sum_{\substack{0\le i\le D\\\mathrm{long\ path\ contractions}}}
[\bar\lambda_\star(i),\bm\lambda_2].
\end{aligned}
$$

Indeed, the changes of the second determinants each give $[\bm\lambda_3]/D$. The changes of the first determinants sum to the omitted endpoint term by Cramer's rule, extended by polynomiality to singular momenta. Averaging over $i$ eliminates the columns from path two inside the first determinant and returns the displayed polygon source. Thus the signed contributions cancel. [Exact replay](bv.log) has 84 identities. Dropping the relative two-odd-loop character fails in all 48 tests with $D=2,3,6,7$.

## 9.7–9.12 and 9.33–9.36. Direct Wick signs

Berezin integration in $D$ variables changes parity by $D$. An even action and odd integrated pairing therefore give parity $D$ to an interaction and $p=D+1$ to a contracted pair, as in [common.md](../../foundations/bv/marked/common.md). A bracket has parity $p$ because $p(Dn+1)=p$ modulo two. The ordered kernel removes the direction sign by $\binom{r+s}2-\binom r2-\binom s2=rs$ for loop orders $r,s$. For $T\ge2$ only trees remain. The two possible contractions of a two-edge tree have opposite edge signs after multiplying the two incidence minors. Conservation determines the same unique tree current in both.

Flatten a composite to one list of distinct half-edge letters. Put ordinary interactions first, then zero, one or two marked left inputs and the root $B$. Write $x=|X|$, $y=|Y|$ for the left parities. Contracting a term twice agrees with the flattened contraction up to the following signs.

* Moving the inner derivatives to the right contributes $p(Dr+1)(Ds+1)=p$ in the exponent.
* Replace the collapsed entry in the outer list by the entire inner list. Each inverted pair of entries contributes $D$ plus the product of their parities. For each outer entry before the collapsed one add $Dk_s$ to restore the inner non-root vertices to the front, and add $p$ times the entry parity for the inner derivatives crossing it.
* If the root belongs to the cluster, each unconsumed auxiliary $b_i$ must pass the inner input letters to its left and the inner derivatives. This costs $p$ times one plus the sum of the consumed left parities, and another $p$ for each earlier consumed $b_j$. The even auxiliary letters cost zero.

For example, when only $Y,B$ lie inside among the three external inputs, the first two rules give $1+px$ and the third adds $p(1+y)$. The two binary product signs add $p(x+y)$. The final exponent is $D$. Interchanging $X,Y$ adds $1+xy$.

The following are the resulting coefficients in the zero sum after including the binary product signs. A column specifies the intersection of the inner vertex set with the external slots. A dash means that there is no such slot or the quotient has parallel marks. Each row is divided by its common sign, respectively $1,-(-1)^{px},(-1)^D$.

|marks|none|$X$|$Y$|$B$|$X,B$|$Y,B$|$X,Y,B$|
|---|---|---|---|---|---|---|---|
|0|$(-1)^p$|—|—|$-1$|—|—|—|
|1|$(-1)^{px}$|$-1$|—|$-(-1)^x$|$1$|—|—|
|2|$-1$|$(-1)^p$|$(-1)^{p+x}$|$(-1)^{p+x+y}$|$-(-1)^{xy}$|$1$|$(-1)^p$|

The empty intersection inserts the integrated curvature before the marked left slots. Every marked edge goes directly to $B$. When both left slots merge away from $B$, two parallel edges violate the count for $D\ge2$. The last row requires $D\ge2$.

The factorials are fixed by the independently labelled edges and unmarked interactions. Choosing the inner subsets gives $\binom{j+k}{j}/(j+k)!=1/(j!k!)$ for either list, with $j,k$ its two block sizes. Inner derivatives acting on surviving letters later contracted on exterior edges subtract the corresponding exterior momenta. Hence the graph identity applies term by term, including derivative words. [bv.py](bv.py) also compares the actual flattened and twice-differentiated words for every channel.

The first row is $\mathbf Q^2 B=(-1)^p\{\mathcal O_{\rm anom},B\}_{\mathcal I}$. With all slots integrated and equal to $\mathcal I$, choose the root in the inner cluster. Moving it there costs zero because density and vertex transposition cancel. There are $k_r$ outer and $k_s+1$ inner entries. Dividing the labelled sum by $(k_r+k_s+1)!$ gives

$$
\sum_{\substack{r+s=n\\\mathrm{loop\ splits}}}
\frac{[\{\mathcal I^{k_r},\{\mathcal I^{k_s+1}\}^{(s)}\}^{(r)}]_{\rm red}}
{k_r!(k_s+1)!}=0.
$$

An integrated derivative multiplies by $\lambda_v-(B^{\mathsf T}y)_v=0$. A scalar has no contracted letter. Conversely, polarize the first nonzero reduced coefficient in independent plane waves. Restricting to zero total momentum is injective modulo total derivatives in positive field degree. Indeed, eliminate the last momentum by polynomial division and apply the graded symmetrizer to the resulting ideal expression. Pairing a single elementary field at the root of the tree tests the last slot of this restricted polynomial, with its momentum equal to minus the sum of all the others. The nondegenerate constant pairing detects every slot. Thus vanishing of the square on all jets forces every positive-degree reduced coefficient to vanish. This proves both directions for the fixed interaction.

At the first unsolved order $j$, the integrated identity gives $[Q_0 F]_{\rm red}=0$. The two tree positions of $\mathcal I_j$ cancel the factor $1/2$, so the equation is $[Q_0\mathcal I_j+F]_{\rm red}=0$. For homogeneous classical field and derivative degrees $p,d^i$ of 9.34, each tree map shifts these degrees by $p-2,d^i$. For a graph with $n$ loops and vertices of correction orders adding to $j-n$, each edge removes two fields, and the current volume adds $n$ derivatives per direction. Subtracting the tree shift gives the matching input block

$$
p+j((D-1)p-2D),\qquad d^i+j(1+(D-1)d^i).
$$

Only inverse shifts of occupied blocks can contribute. Finite species and finite jet degree make the augmented-rank criterion finite. Other blocks may supply independent closed additions.

## Several marks and transport

The second row is the signed Leibniz defect of 9.36. For a reduced solution the third gives [common.md, equation (1)](../../foundations/bv/marked/common.md), including both nonclosed-input signs. A unit argument at positive loop order would be a leaf, leaving $Dn$ edges with $n$ loops after deletion. Thus the tree product supplies the unit. Putting $B=1$ gives graded commutativity on cohomology. Applying it twice and using the third row between the two interchanges gives associativity.

For any number of marks, surviving auxiliary $a_i$'s at the root generate a stable ideal. No outer interaction has their partners. In the curvature slot two or more surviving $a_i$'s would give parallel edges to the root. The single surviving $a_i$ multiplies $\mathbf QX_i$ after rooting at the varied insertion. The projected square is therefore zero for closed insertions. A cut vertex would split an admissible graph into two parts of ranks adding to $n$, requiring at least $Dn+2$ edges. Deleting the root leaves at least $|V|-2$ edges, so $r\le n+1$. Equality requires the remaining graph to be a tree. Removing $r$ marked slots and edges from the counts leaves $k_n-r$ interactions and $Dn+1-r$ physical edges. Their difference is $n$, giving the stated dual-letter bound.

For 9.41 take $|X|=p$ again, $s$ odd with $s^2=0$, and vary $\mathcal I$ by $sX$. In the ordered lists the coefficient passes the preceding densities and the pair derivatives. The variations of the differential, marked product and integrated curvature are $sV,-s h_X,-s\mathbf QX$. The coefficient in the signed square gives $\dot{\mathbf Q}=[\mathbf Q,V]$. On the left of the second row it gives

$$
V(A\star B)-(VA)\star B-A\star(VB)+\mathbf Qh_X(A,B)
+h_X(\mathbf QA,B)+(-1)^{|A|}h_X(A,\mathbf QB).
$$

On the right it gives $-\partial_t(A\star B)$ with inputs fixed. The transport $\dot U=-VU$ therefore makes the derivative of the pulled-back product on closed inputs equal to $-\mathbf Q(0)U^{-1}h_X(UA,UB)$. Positive order makes each iterated integral finite at fixed order for a coefficientwise smooth path of polynomial densities.

For the exceptional worldline $D=1$, $H=0$, use the defining ordered product with $[q,p]_{\rm ord}=\hbar$. Symmetrization gives $(q\star q)\star p^2-q\star(q\star p^2)=\hbar^2/2$. Three orthogonal odd generators with squares $\hbar/2$ give $\gamma^2_{\rm ord}=-\hbar^3/8$ for their ordered product $\gamma$. Thus $\mathcal I=q^2(\gamma+c)$ has curvature $-\hbar^2q^4/8$ and square on $p$ equal to $-\hbar^2q^3/2$. The additional term $\hbar^2q^2 b/8$ cancels it exactly because $bc+cb=\hbar$ in the ordered algebra.
