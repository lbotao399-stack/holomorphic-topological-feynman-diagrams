# Heat coefficients and Gaussian elimination

Independent AI check of [§4](../../foundations/text/sections/s04_representation.tex), [§6](../../foundations/text/sections/s06_locality.tex) and [9.31](../../foundations/text/sections/s09_marked.tex). [Exact replay](heat.log) by [heat.py](heat.py).

## 6.1–6.2. Scalar recursion

For one direction let $x$ be the non-root positions, $h$ their source in the exponent $-x^{\mathsf T}\Lambda x+2h^{\mathsf T}x$. In conditional integrals fixing all positions except $x_i$, write $\langle\cdot\rangle_i$ for the normalized moment. Integrate a derivative in $x_i$ on the full line. For $k\ge1$,

$$
\langle x_i^k\rangle_i=
\frac{h_i-\sum_{\substack{j\ne i\\\mathrm{other\ positions}}}\Lambda_{ij}x_j}{\Lambda_{ii}}
\langle x_i^{k-1}\rangle_i+
\frac{k-1}{2\Lambda_{ii}}\langle x_i^{k-2}\rangle_i .
$$

The last term is absent at $k=1$. This is Gaussian polynomial integration, with no assumption of distinct edges in a word. The scalar integral contributes $\Lambda_{ii}^{-1/2}$ in the normalized measure and constant exponent $h_i^2/\Lambda_{ii}$. The remaining entries become

$$
\Lambda'_{jk}=\Lambda_{jk}-\frac{\Lambda_{ji}\Lambda_{ik}}{\Lambda_{ii}},
\qquad h'_j=h_j-\frac{\Lambda_{ji}h_i}{\Lambda_{ii}}\qquad(j,k\ne i).
$$

Positive definiteness keeps every pivot positive. Eliminating a whole block $\circ$ is equivalent to solving its stationary equations. Back substitution gives

$$
\begin{aligned}
x_\circ&=\Lambda_{\circ\circ}^{-1}h_\circ+E x_{R'}+\eta,
& E&=-\Lambda_{\circ\circ}^{-1}\Lambda_{\circ R'},\\
\langle\eta\rangle&=0,
&\langle\eta\eta^{\mathsf T}\rangle&=\tfrac12\Lambda_{\circ\circ}^{-1},
& h'&=h_{R'}+E^{\mathsf T}h_\circ .
\end{aligned}
$$

The product of pivots equals the block determinant by row subtraction. The stationary exponent on the removed block contributes $h_\circ^{\mathsf T}\Lambda_{\circ\circ}^{-1}h_\circ$. The remaining quadratic form is the Schur complement in 6.1. This proves its determinant and exponent identities. With $h=\lambda$ the stationary current $t^{-1}Bx$ gives the two terms of its current identity. With $h=\mathrm i\kappa$ the normalized moments follow by polynomial continuation from real $h$. All coefficients of the time form are polynomial moments multiplied by a scalar Gaussian integral. The recursion leaves the times, incidence rows and cycle rows untouched. It therefore commutes with forming the time coefficients and with integration on compact heat faces.

For $w=t^{-1}Bx$ the full direct covariance is

$$
\tfrac12 t^{-1}B\Lambda^{-1}B^{\mathsf T}t^{-1}
=\tfrac12(t^{-1}-C^{\mathsf T}M^{-1}C).
$$

The identity follows by projecting onto the orthogonal columns of $t^{-1/2}B$ and $t^{1/2}C^{\mathsf T}$, whose dimensions add to $N$. The term $1/(2t_e)$ drops out of a repeated time differential but survives in a repeated current. Indeed a single edge with zero source has $\langle w_e^2\rangle=1/(2t_e)$ and no cycles. The replay compares direct Wick contraction with scalar recursion expanded in vertex positions on 15 sourced graphs, words of degrees zero through six. All 471 determinant, exponent and moment triples agree. All 90 repeated-edge controls detect deleting the diagonal.

## 4.4, 4.7 and 4.10. Complementary minors

Fix a full-rank image in one direction. Use the bulk incidence columns $B_b$ and cycle rows $C$ of that direction, suppressing the image label. For any set $S$ of $m_a$ time or external rows let $I\setminus S$ precede $S$ in the indicated shuffle, preserving order in each part. The signed complementary minor identity is

$$
\operatorname{sgn}(I\setminus S,S)\det B_b[I\setminus S,:]
=\epsilon_a\det C[:,S].
$$

Indeed the left side is the coefficient of the Euclidean Hodge dual of the exterior product of the columns of $B_b$. This dual spans the determinant line of the orthogonal complement. Pair with the row wedge of $C$ to get the multiplier $\det\binom{B_b^{\mathsf T}}C/\det(CC^{\mathsf T})$, equal to $\epsilon_a$ by squaring the block determinant. Cauchy–Binet now gives

$$
\left(\prod_e t_e\right)\det(B_b^{\mathsf T}t^{-1}B_b)
=\sum_{\substack{S\subset I,\ |S|=m_a\\\mathrm{complementary\ minors}}}
\det B_b[I\setminus S,:]^2\prod_{e\in S}t_e
=\epsilon_a^2\det(CtC^{\mathsf T}).
$$

For the ordinary incidence, identifying fixed vertices gives a unit tree minor and the corresponding fundamental cycles have a unit chord minor. Thus $|\epsilon_a|=1$ in this case. The signed case retains both $\epsilon_a$ and its square in the indicated places.

Scalar integration gives the fixed shifts $E_a X_f^a$ and the residual quadratic form $S_a$ in 4.3. In a complex direction integration by parts in $z_b$ replaces every $\bar z_b$ in a polynomial of $\bar z_b$ alone by $A_a^{-1}(\lambda-\Lambda_{bf}\bar z_f)$. There are no contacts among these variables. The source-free complex determinant is $(\det A_a)^{-1}$ and integrating the logarithmic derivative in $\mu$ gives the cross term $\mu^{\mathsf T}A_a^{-1}\lambda$. In a real direction the full covariance above with $B_b$ applies. Passing it through $C\,dt$ on both sides kills the diagonal and gives $\mathcal A^a$. Each surviving minor therefore has the scalar weight, mean and pair factors of 4.4. Reordering the $N$ edge groups of $D$ directions introduces $\binom N2\binom D2$ crossings. A residual block $a$ crosses $m_a|V_b^{a'}|$ entries of each later direction $a'$. These are precisely the two parts of the exponent of $\varsigma_{\rm fix}$.

At a wall vertex reflection interchanges incident direct and image factors. It contributes $\eta_e$ at each incident edge and another minus sign at each outgoing edge. The full form transforms by $\chi_v$ and its top integrated coefficient by $-\chi_v$. The two halves of the full Fourier integral therefore reproduce twice the half-line integral with the prescribed projected source. Each integrated wall coordinate contributes $1/2$. Rank failure kills the top coefficient before integration. Indeed a vector in the incidence kernel propagates with the edge signs, vanishes on fixed vertices, and is forced to zero on a negative cycle. This gives exactly the component criterion for $\Sigma$. On a compact set of positive times the remaining Gaussian quadratic forms are uniformly positive on the integrated coordinates. Linear sources and any finite word preserve absolute integrability there.

## 4.1 and 4.10. Convergence on dyadic boxes

Assume (MA) and the prescribed restriction on $\mu$ when $L=\infty$. Horizontal contraction vanishes by $Ct\bar J=0$ and $\iota_E dM=M$. Pull a heat face back to $\max s=1$ by $t=rs$, $r=\varepsilon/\min s$. Terms in $dr$ drop out by horizontality. Each summand with $j$ unpaired real slots acquires $r^{j/2}e^{-rP}$ times the holomorphic source exponential. The latter is bounded for $r\le L<\infty$ since $A_a(s)\succeq B_b^{\mathsf T}B_b$. For $L=\infty$ it is one. The real means satisfy $s_e|\bar w_e|^2\le P$, so $r^{j/2}e^{-rP}$ times their product is bounded by a constant times $\prod_{\mathrm{unpaired}}s_e^{-1/2}$. The projection bound for each pair supplies the same factor for its two slots. The holomorphic currents are bounded by the root-dipole path argument in [periods.md](periods.md).

Fix the maximum edge, and place each other time in $2^{-l_e-1}<s_e\le2^{-l_e}$ with integer $l_e\ge0$. Put $l_e=0$ at the maximum. For each level $p\ge1$, let $A_p$ be the edges with $l_e\ge p$. A maximal independent row set chosen in decreasing $l_e$ meets each $A_p$ in a basis. Its term in the Cauchy–Binet sum gives

$$
U_a^\sigma(s)\ge 2^{-m_a}
2^{-\sum_{\substack{p\ge1\\\mathrm{dyadic\ levels}}}\ell_a^\sigma(A_p)} .
$$

A nonzero holomorphic minor uses at least $\ell_a^\sigma(A_p)$ edges of $A_p$. Since all time rows are disjoint, at most $|A_p|-\sum_{\substack{a\\\mathrm{holomorphic}}}\ell_a^\sigma(A_p)$ real slots lie there. Taking box volume into account, the decay exponent in base two at that level is at least

$$
|A_p|-\sum_{\substack{a\\\mathrm{directions}}} w_a\ell_a^\sigma(A_p)
-\tfrac12\left(|A_p|-\sum_{\substack{a\\\mathrm{holomorphic}}}\ell_a^\sigma(A_p)\right)
=\tfrac12\left(|A_p|-\sum_{\substack{a\\\mathrm{directions}}}\ell_a^\sigma(A_p)\right).
$$

This is at least $1/2$ for every nonempty level, since the maximum edge lies outside. The total absolute mass of boxes with $\max l_e=l$ is bounded by a constant times $(l+1)^{N-1}2^{-l/2}$, summable independently of $\varepsilon$. On each box $r\to0$ leaves only $j=0$ and the source exponential tends to one. The upper cutoff indicator tends to one as well. This proves the limit in 4.10. With one common fixed root, $\ell_a^\sigma(A)=\ell(A)$ and admissibility gives (MA), hence 4.1. This argument concerns finite holomorphic words. It gives no ultraviolet claim for uncontracted real-current insertions.

## 9.31. Edge order and physical volume

In the common-root case let $m=N-n$ be the number of integrated vertices. The complementary-minor identity in each direction supplies $\chi_\Gamma$, equal to the tree sign for $n=0$ and $1$ for oriented cycles at positive rank. Changing the column order to vertex then direction adds $\binom m2\binom D2$ crossings. The product of the negative time components supplies $nD$ minus signs. The resulting exponent is

$$
nD+\left(\binom N2+\binom m2+mn\right)\binom D2
\equiv nD+\binom n2\binom D2\pmod2 .
$$

For $T=0$ remove the time from each $-dt\wedge P$ to leave the positive contraction $P$. Putting these times last costs $(H-1)(Hn+\binom{Hn}2)+Hj$ at heat edge $j$, in addition to $Hn$ explicit minus signs and face sign $(-1)^j$. The prescribed edge coefficient cancels $(H+1)j$. Since $H(H-1)n$ is even the remaining ratio to $\hat{\mathcal K}$ is $(-1)^{(H-1)\binom{Hn}2}$.

For $T=1$ the per-vertex $d^Hz$ crosses an even number $H(H+1)$ of preceding factors per vertex, and the local conversion to real volume is $v_H$. The real variance of $\tau_e/(2t_e)$ is as above and $\langle\bar z_e^i/t_e\rangle=4y_e^i$. The real moment kills odd $n$. For even $n$,

$$
v_H^{-n}(4\pi)^{-(H+1/2)n}4^{Hn}
=\frac{(-1)^{Hn/2}}{(2^{H+1}\pi^{H+1/2})^n},\qquad
\tbinom{H+1}2-\tbinom H2=H,\qquad
\tbinom n2\equiv n/2\pmod2 .
$$

The phase cancels the difference of cycle characters. This yields the physical multiplier in 9.31.

The independent finite comparison selects the time row on each non-heat edge, expands the remaining incidence determinants in edge order and computes the real moments directly from $\Lambda^{-1}$. The other side uses oriented, sheared cycle rows, their minors and $M^{-1}$. The replay compares before summing any face. For $T=0$ it tests 29,308 selections, 5,454 nonzero. For $T=1$ it tests 23,396 selections, 2,804 nonzero. The tests include both tree signs, polygons, theta graphs and parallel bonds through eight loops.

## 9.40. Independent edge cutoffs

On the ray with maximum coordinate one, the lower box section has scale $r=\max_e(\varepsilon_e/s_e)$ provided $r\le\min_e(L_e/s_e)$. Restricting the dyadic proof to $\max l_e\le l$ gives $r\le 2^{l+1}\max_e\varepsilon_e$, so on any such finite union of boxes the indicator eventually equals one and convergence is uniform. The discarded mass is bounded independently of all cutoffs by a constant times

$$
\sum_{\substack{j>l\\\mathrm{dyadic\ shells}}}(j+1)^{N-1}2^{-j/2}.
$$

This tends to zero. A signed average of mass one multiplies each error estimate by at most its total variation, proving the extension with the stated uniform bound.
