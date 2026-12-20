# Mixed kernels with real current contacts

The [mixed representation](../foundations/unified/UNIFIED.md) specifies the ordered position-space form, including its orientation. The [implementation](mixed_heat.py) integrates every local kernel satisfying (MA) and finite Schwinger boxes or their two radial sections. It also gives the whole differential form at a positive rational time vector. Use one axis at a time in the supplied order. At finite cutoffs allow arbitrarily many copies of any original current, including the real ones. The local theorem uses holomorphic words. A bare local limit with real words need not exist.

## Two defect measurements

Take the path $0\to1\to2$ with one holomorphic direction followed by one real direction. Fix the two holomorphic endpoints at zero with source $\lambda_1=1$ in the middle. Fix the real vertex 2 at zero and take zero real momentum. The two holomorphic mean currents are $-t_1/(t_0+t_1),t_0/(t_0+t_1)$. The real incidence determinant is one. With the sign from regrouping the two directions, the reduced form and its projective integral are
$$
 -\frac{t_0\,dt_1-t_1\,dt_0}{(t_0+t_1)^2},
 \qquad -2\int_0^1\frac{dx}{(1+x)^2}=-1.
$$
Inserting the square of the first real current multiplies this by $1/(2t_0)$. Writing $\varepsilon,L$ for the lower and upper cutoffs, with both sections oriented radially,
$$
\begin{aligned}
 \int_{\min t=\varepsilon}
 &=-\frac12\int_\varepsilon^L
 \frac{1+\varepsilon/t}{(\varepsilon+t)^2}\,dt
 =-\frac1{2\varepsilon}\log\frac{2L}{L+\varepsilon},\\
 \int_{\max t=L}
 &=-\frac12\int_\varepsilon^L
 \frac{1+L/t}{(L+t)^2}\,dt
 =-\frac1{2L}\log\frac{L+\varepsilon}{2\varepsilon}.
\end{aligned}
$$
Omitting the diagonal covariance would give zero on both sections. Even a single real tree edge with momentum $\kappa$ and this insertion gives $(1/(2\varepsilon)-\kappa^2)e^{-\varepsilon\kappa^2}$ at the lower end.

For a wall take the directed bubble $0\to1\to0$. In the first, holomorphic, direction fix 1 at zero and put $\lambda_0=1$. Both real vertices are integrated on the half-line with zero momentum and the same image sign $\eta$ on both edges. The real incidence has determinant $1-\sigma_0\sigma_1$ for the two image choices $\sigma_0,\sigma_1$. Only opposite signs survive. The real factor is $2^{-2}(2\eta)\cdot2/\sqrt4=\eta/2$, giving the local value $-\eta/2$. Thus switching the wall condition reverses the local response.

The two-loop theta with three edges from 0 to 1, one real direction and vertex 1 fixed at zero, gives a half-integral pole. With the last time set to one and the other two denoted by $x,y$, its value is
$$
 \frac12\int_0^\infty\int_0^\infty\frac{dx\,dy}{(xy+x+y)^{3/2}}
 =\int_0^\infty\frac{dy}{\sqrt y(1+y)}
 =2\int_0^\infty\frac{du}{1+u^2}=\pi,\qquad y=u^2 .
$$
The replay compares the six ordered sectors to Machin's formula with alternating-series bounds.

## Direct elimination

For one direction, $B$ is the signed incidence of one image, $B_b$ its columns on the integrated vertices and $B_f$ the remaining columns. The diagonal matrix of times is $t$ with $N$ entries. Write $A=B_b^{\mathsf T}t^{-1}B_b$, $U=(\det t)\det A$. Singular images give no top component in the integrated differentials. The code computes
$$
 U=\sum_{\substack{S\subseteq I,\ |S|=b\\\text{row bases}}}
 \det(B_b[S,:])^2\prod_{e\notin S}t_e,
\qquad
 UA^{-1}=\sum_{\substack{S\subseteq I,\ |S|=b-1\\\text{row minors}}}
 v_S v_S^{\mathsf T}\prod_{e\notin S}t_e .
$$
Here $b$ counts integrated vertices, $I$ is the edge set and entry $j$ of $v_S$ is the determinant on deleting column $j$ of $B_b[S,:]$ times $(-1)^j$. These are Cauchy–Binet applied to the determinant and cofactors. For $b=0$ the first formula is the product of all times and the matrix is empty.

For a holomorphic axis set $x=B_f\bar z_f,\ y=B_f z_f$, with linear coefficients $r=\lambda-B_b^{\mathsf T}t^{-1}x$ and $l=\mu-B_b^{\mathsf T}t^{-1}y$. On a real axis use $x=y=B_fu_f$, $r=l=i\kappa-B_b^{\mathsf T}t^{-1}x$. Completing the square gives exponent, mean and real covariance
$$
 \Phi=-y^{\mathsf T}t^{-1}x+l^{\mathsf T}A^{-1}r,\qquad
 \bar J=t^{-1}(x+B_b A^{-1}r),\qquad
 \operatorname{Cov}(J)=\tfrac12 t^{-1}B_b A^{-1}B_b^{\mathsf T}t^{-1}.
$$
Two holomorphic current slots have zero covariance. To find the coefficient on the ordered time slots $S$ and ordered fixed-vertex differentials $R$, expand the heat wedge by the rows $S$. Delete them and take the determinant on columns consisting of the integrated vertices followed by $R$. Its multiplier is
$$
 \operatorname{sgn}(S^c,S)(-1)^{|S|(1+|R|)}
 \left\langle\prod_{e\in S}J_e \prod_{e\in\text{word}}J_e\right\rangle
 U^{-w} e^\Phi ,
 \qquad w=1\ \text{(holomorphic)},\quad w=1/2\ \text{(real)}.
$$
The time slots supply the minus signs and move past the fixed differentials. All copies belong to the **same** Gaussian. Wick recursion on submultisets takes the first remaining copy times its mean or contracts it with every other remaining copy. The code uses $U\bar J$ and $U^2\operatorname{Cov}(J)$, increasing the denominator power by the total number of current slots. This includes contacts between the word and time slots and repeated equal labels. Combining directions moves their integrated volumes to the front with the [mixed orientation](../foundations/unified/UNIFIED.md#1-data), then wedges the surviving forms in order.

In a wall direction the insertion on image $\sigma$ uses that image's own $J^\sigma$. With multiplicity $m_e$ of the extra real word, the compatible projected source at vertex $v$ is
$$
 \frac{e^{2i\kappa_v u_v}-\chi_v e^{-2i\kappa_vu_v}}2,\qquad
 \chi_v=\prod_{\substack{e(0)=v\\\text{outgoing edges}}}(-1)^{1+m_e}
        \prod_{\substack{e\ni v\\\text{incident edges}}}\eta_e .
$$
Indeed $u_v\mapsto-u_v$ permutes the two images on every incident edge. Only outgoing edges negate the signed argument and its differential. The top integrated coefficient acquires the additional minus sign of $du_v$. This proves the unfolding with weight $2^{-b}\prod_{\sigma_e=-1}\eta_e$ unchanged. It specifies which half-line observable is integrated. An unprojected half-line Fourier source is outside this formula.

## Certified integrals

For the local kernel first check (MA) using the complementary row bases in $U$. For each nonempty proper edge set $A$ the minimum intersection with a cotree is $|A|-\operatorname{rk} B_b[A,:]$, by extending a basis of its rows. Take the worst value over nonsingular images independently on each axis, then sum. If one axis has no nonsingular image the answer is zero. In the convergent domain the [local theorem](../foundations/unified/UNIFIED.md#2-theorem-thmunified) sets $\mu,\kappa$ to zero. The local specialization in the API is for the finite upper endpoint limit.

Order the times and fix the largest to 1. Each remaining time is the product of ratios from its position through the penultimate position, with each ratio in $[0,1]$. The differential coefficient omitting edge $e$ takes radial orientation $(-1)^e$. There is no extra permutation sign since the scalar density is integrated with the absolute Jacobian. This Jacobian gives exponent $k-1$ on ratio $k$, starting at one. Factor out the minimum power in each numerator and denominator. Greedy row choice attains the denominator minima simultaneously, leaving a strictly positive constant. The [sector estimate](../foundations/unified/UNIFIED.md#2-theorem-thmunified) gives exponent greater than $-1$ for every ratio. Equivalently any lower surviving numerator power would violate absolute integrability with the other ratios in a generic compact interior. The code checks all exponents again. A monomial of extra degree $j$ in a variable with weight $x^{s/2-1}$ contributes $2/(s+2j)$.

For a finite time box take all times, or freeze one at the specified endpoint for the radial section. Negative numerator exponents are cleared by moving positive time powers to denominators, likewise for each phase. A free monomial of degree $j$ integrates to $(L^{j+1}-\varepsilon^{j+1})/(j+1)$. This also works for nonzero fixed positions. No interchange with the zero-cutoff limit is used.

After these operations the integrand apart from its monomial measure has a polynomial prefactor and finitely many factors
$$
 Q^{-p}\exp(P/Q),\qquad
 p\in\tfrac12\mathbb Z_{\ge0},\qquad 0<Q_{\min}\le Q\le Q_{\max}.
$$
Here the nonnegative rational coefficients of $Q$ give the bounds at the opposite corners. Choose $B=Q_{\max}$, rounded up to a rational square when $p$ is half odd. Move $B^{-p}$ to the prefactor. Put $\delta=1-Q/B,\ q=1-Q_{\min}/B,\ R=P/B$. Then $0\le\delta\le q<1$. In every factor simultaneously substitute
$$
 (1-z\delta)^{-p}\exp\left(\frac{z R}{1-z\delta}\right).
$$
The original density is recovered at $z=1$. For the full product times prefactor, let $f_j$ be its $j$th coefficient. For each factor maintain two polynomials with $g_{-1}=h_{-1}=0$. Logarithmic differentiation gives
$$
 g_j=f_j+\delta g_{j-1},\qquad h_j=g_j+\delta h_{j-1},\qquad
 (j+1)f_{j+1}=\sum_{\text{factors}}(p\delta g_j+R h_j).
$$

Use $\rho=1+(1-\max q)/2$ (or 2 when all $q$ vanish). For a complex polynomial let $\|P\|$ be its sum of absolute real and imaginary coefficient parts weighted by their monomials at the upper corner. Let $V$ be the total monomial measure. At every point, the series of absolute coefficient values at $\rho$ is bounded by the nonnegative series replacing $\delta,R$ by $q,\|R\|$. Thus through level $J$ the integrated tail in either component is bounded by
$$
 V\|f_0\|\,\rho^{-J-1}
 \prod_{\text{factors}}(1-\rho q)^{-\lceil p\rceil}
 \cdot 3^{\left\lceil\sum_{\text{factors}}\rho\|R\|/(1-\rho q)\right\rceil}.
$$
If $q=0$ and $R=0$ in every factor, only level zero contributes. A constant denominator with a nonsquare rational value can have $q>0$ when its half-integer power requires an outward rational square bound. Add the chart bounds before selecting a level. All arithmetic in the returned interval, including complex multiplication before the selected projection, is rational.

## Cost and replay

With $d$ wall directions the number of joint images is bounded by $2^{Nd}$. For $b$ free vertices on an axis each image takes at most $\binom Nb+b\binom N{b-1}$ scalar minors for $U$ and $UA^{-1}$, with the second term zero when $b=0$. For a whole fibre the number of exterior minors is bounded by $\binom{N+|V_f|}{N-b}$ by choosing fixed columns and time rows. For one specified exterior component use $2^N$. If $b>N$ there is no contribution. With $r$ equal to $N$ plus the word length on that axis, each Wick expansion has at most $2^r$ states with at most $1+r$ products per state. The local test builds its basis lists with at most $\binom Nb$ additional scalar determinants per direction and image (`admission_minors_per_direction_image`). It compares each list to at most $2^N-2$ distinct proper nonempty masks (`subset_tests`). Wedges can use the product of the per-axis lists.

There are at most $N!$ local charts per image, $N$ for either radial section and one for the box. Each takes $J+1$ coefficient steps at level $J$. Per original time variable the exponents of a scaled mean lie in $[-2,1]$, those of a scaled covariance in $[-2,2]$, those of a scaled phase in $[-2,1]$. Thus an upper bound per chart variable after clearing and sector substitution is $N(3\sum_{\text{axes}}r+4J)$. Raising this plus one to the chart dimension bounds the polynomial support. Each coefficient step takes a constant number of polynomial products per denominator, at most twice the axis count plus $N$ denominators. Schoolbook multiplication is at most quadratic in the support bound in rational operations. These are size bounds, with no claim of practical speed for large inputs.

Run `python check_mixed.py | diff - check_mixed.log`. The [tests](check_mixed.py) compare the entire fibre to two older implementations. A separate test differentiates the original wordless formula by varying the Fourier source and interpolating its polynomial part, keeping the fixed-edge phase. The checks include the two defect measurements above, both wall orientations, a complex component, equal-edge contacts, a word paired with a differential, the exponential of a fixed separation, and error paths.
