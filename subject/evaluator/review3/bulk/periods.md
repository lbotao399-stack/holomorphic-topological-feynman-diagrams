# Independent check of the all-orders period theorem

I use [the kernel conventions](../../../../code/htk/CONVENTIONS.md), the statement of [the theorem](../../../foundations/periods/ALL_ORDERS.md) and the [pole and cost bounds](../../../foundations/periods/cost.md). The main independent steps are a Gaussian dependence, a logarithmic bound, reduction by the canonical module of a normal semigroup, and a single generating function for all sector powers.

## 1. Convergence, Fourier limits and zeros

For a tight admissible graph write $D=H+T$, $n$ for its loop number, $N=Dn+1$ for its edge count. In the chart $\max s_e=1$ put $t=rs$ with $r=\varepsilon/\min s_e$. A nonzero minor of the cycle matrix $C$ selects a cotree. Each holomorphic block selects one, and their slots are disjoint. For $M=C\operatorname{diag}(s)C^{\mathsf T}$ put $U=\det M$. Then
$$
\prod_{e\ \mathrm{holomorphic}}s_e\le U^H.
$$
The tree average bounds each holomorphic current by the sum of the absolute non-root injections in its component. If $P$ is the electrical energy at $s$, an unpaired real current is bounded by $\sqrt{P/s_e}$. A real pair contributes at most $1/(2\sqrt{s_es_f})$ by the orthogonal projection with matrix $s^{1/2}C^{\mathsf T}M^{-1}Cs^{1/2}$, with $s$ diagonal here. With $j$ unpaired slots the residual scale factor obeys
$$
(rP)^{j/2}e^{-rP}\le\lceil j/2\rceil!.
$$
Use the cofactor omitting a largest edge. In logarithmic measure each partition is therefore bounded, apart from the source and matching constants, by
$$
\frac{\prod_e s_e}{U^{H+T/2}\sqrt{\prod_{e\ \mathrm{real}}s_e}}
=\left(\frac{\prod_e s_e}{U^D}\right)^{1/2}
 \left(\frac{\prod_{e\ \mathrm{holomorphic}}s_e}{U^H}\right)^{1/2}.
$$
For $x_e=-\log s_e$ and $S_u=\{e:x_e>u\}$, a maximum-weight spanning tree for $x$ contains a maximal forest of every $S_u$. Its cotree has $\ell(S_u)$ edges there, where $\ell$ is cycle rank. Thus
$$
\log\frac{\prod_e s_e}{U^D}
\le-\int_0^{\max x_e}\big(|S_u|-D\ell(S_u)\big)\,du\le-\max x_e.
$$
For $L\ge\varepsilon$ the part with $\max t_e>L$ has integral in each chart bounded by
$$
(\varepsilon/L)^{1/4}\int_{\mathbb R_+^{N-1}}e^{-\max x_e/4}\,d^{N-1}x
=4^{N-1}(N-1)!(\varepsilon/L)^{1/4}.
$$
Multiplication by the $N$ charts and the partition count $(N-1)!/(n!)^D$ recovers the factorials in the Fourier tail. Dominated convergence kills every term with a real mean. Odd Gaussian degree vanishes. For even $n>0$ take independent centred Gaussians $\xi,\eta$ of covariance $M^{-1}$. Wick's identity expresses the square of the real Pfaffian as
$$
(-1/2)^n\,\mathbb E\left[
\bigwedge_{i=1}^n(dM\,\xi)_i\wedge\bigwedge_{i=1}^n(dM\,\eta)_i
\right]=0,
\qquad
\eta^{\mathsf T}dM\,\xi=\xi^{\mathsf T}dM\,\eta .
$$
The displayed dependence of the two lists of one-forms applies pointwise. Here $i$ labels the chosen cycle coordinates. This gives the $T\ge2$ zero.

## 2. Poles from the independent currents

Write $y=y_0+C^{\mathsf T}\ell$ for each component, $y_0$ any particular flow. Then $\psi=-M\,d\ell$. At a generic zero of any irreducible factor of the multiaffine $U$, $dU\ne0$ and $M$ has corank one. By a principal Schur complement use $v,z,R$ of [the cost proof](../../../foundations/periods/cost.md), with $v_1=1$, $Mv=z e_1$ in the first cycle coordinate and $M^{-1}=R+vv^{\mathsf T}/z$. Thus $\ell=\ell_{\rm reg}+v f/z$ with $f$ regular. The holomorphic determinant cancels its outside $U^{-H}$, leaving wedges of
$$
d\ell=d\ell_{\rm reg}+v\,df/z+f\,dv/z-vf\,dz/z^2 .
$$
Per component at most one column proportional to $v$ contributes. Together these cost at most $H$ simple poles, apart from one possible extra $dz/z$. The remaining pole factors use the $n$ forms $dz,dv_2,\ldots,dv_n$.

Each singular real Pfaffian entry costs one simple pole and uses two of these forms since $dM\,v=e_1dz-M\,dv$. If all entries are regular the regular Pfaffian still uses one such form, by taking its first row along $v$. Hence the additional pole count is at most $n$ for $T=0$, $n-1$ for $T=1$, and $n/2$ for $T=1,H=0$ from the Pfaffian alone. Add $T/2$ and the word length $w$.

In the notation of the cost proof $q=H+T/2+b$. Horizontality and pairwise coprimality of the times make the common signed cofactor quotient after clearing poles a polynomial $\mathfrak p$ of degree $nq-N$. To bound the total degree on a series path, scale its times by $R_0\ge1$ and omit an edge of that path. All its cycle columns are equal up to sign. Thus $U$ grows at most linearly in $R_0$, the inverse period matrix stays bounded by positive definiteness, and currents stay bounded by tree averaging. The omitted edge divides the cofactor by $R_0$ times its original time. Hence $|\mathfrak p|\le\mathrm{const}\,R_0^{b-1}$ for every positive starting point, proving the claimed path degree.

Collect equal monomials. If a proper nonempty set $S$ scales to zero, a nonzero leading form stays bounded away from zero on a small patch of ratios. Absolute convergence forces $\alpha(S)>q\ell(S)$ for every surviving monomial, with $\alpha(S)$ the total Schwinger power on $S$. This is sufficient by the logarithmic argument of §1 with $|S|-D\ell(S)$ replaced by $\alpha(S)-q\ell(S)$.

## 3. Independent proof of the normalized-volume bound

For the [orthant lemma](../../../foundations/text/sections/s08_all_orders.tex) let $P$ be the full-dimensional convex hull of the integral exponents $v$ in $l$ variables, $u_v=(1,v)$ and $C$ their cone. In logarithmic coordinates the exponent of the dominant monomial in the integrand is the linear numerator exponent minus $q$ times the support function of $P$. Strict negativity on every ray is equivalent to interiority of $x=(q,\alpha)$ in $C$. A nonnegative ray gives a divergent tube of fixed radius. Lower-dimensional $P$ consequently gives no periods.

Take an integer $d_0$ clearing the fixed residue of $x$, lattice $\Lambda=d_0^{-1}\mathbb Z^{l+1}$, and the ring of monomials $X^x$ for $x\in C\cap\Lambda$. I use two standard inputs on normal affine semigroup rings, Hochster's Cohen–Macaulay theorem and the Danilov–Stanley description of the canonical module by interior lattice points (Bruns–Herzog, *Cohen–Macaulay Rings*, §6.3). The ring is normal by saturation. Its interior monomial module is maximal Cohen–Macaulay.

For generic coefficients $c_v$ consider the $l+1$ entries of
$$
\sum_{\substack{v\\\mathrm{support}}} c_v u_v X^{u_v}.
$$
Their common zero set is the cone vertex. Indeed the nonzero monomials at a point form a face by multiplicativity. On a face over a $k$-face of $P$, the ratios of its support monomials have at most $k$ parameters by their exponent differences. At fixed ratios the vanishing equations impose $k+1$ independent linear constraints on $c_v$ since those columns span rank $k+1$. The incidence projects into a proper closed subset after taking closure. There are finitely many faces. Thus these entries form a homogeneous system of parameters, regular on the interior module. They preserve each residue class modulo $\mathbb Z^{l+1}$, so regularity holds on each summand.

Use $q$ as grading. For the chosen residue let $h_q$ count its interior lattice points at level $q$. Regularity gives the series of quotient dimensions
$$
(1-t)^{l+1}\sum_{\substack{q>0\\\mathrm{levels\ in\ the\ residue}}}h_q t^q .
$$
The quotient is finite. As $q$ increases along this residue, $h_q=\operatorname{vol}(P)q^l+O(q^{l-1})$ by counting unit lattice cubes at distance at most a constant from the boundary. Taking $t\uparrow1$ gives total dimension $l!\operatorname{vol}(P)$, also valid for $l=0$.

Multiplication by the first entry and logarithmic integration by parts for the others give the vector equation
$$
\sum_{\substack{v\\\mathrm{support}}}c_v u_v I(x+u_v)=\frac{x}{q}\,I(x).
$$
Thus quotient representatives span all periods by lowering $q$. This is effective by ordinary linear elimination at each level until the computed total dimension is reached. For a positive family $c_v(s)$, first add independent constant perturbations to the coefficients. Parameter derivatives shift by support columns, preserving interiority and the residue. Therefore a combination and its first $l!\operatorname{vol}(P)$ derivatives satisfy a nonzero rational dependence. Clear denominators and take the lowest nonzero homogeneous degree in the perturbations. Each differentiated integral is analytic there by uniform relative bounds on the positive support. Any nonzero coefficient at this degree yields an equation at the original coefficients. This proves the order bound without a height triangulation.

At fixed coefficients one may instead perturb on a generic rational line. For each representative solve for an annihilator along the line and take the leading Euler polynomial at perturbation zero. Its finitely many nonnegative integer roots determine the Taylor series recursively. At each root, binomial expansion gives only original periods with added support columns. Taking the constant term of any rational reduction against these series gives the fixed-coefficient spanning list. A suitable line is found by rational enumeration and testing the parameter ideal for a zero-dimensional quotient, or by substituting a direction preserving a nonzero leading coefficient of an elimination minor.

## 4. Filtered values, exact span and uniformity

Suppressing a path by its Dirichlet integral contributes $\prod_e(\alpha_e-1)!/(\alpha_{\rm path}-1)!$. A bridge or cut vertex would split $Dn+1$ edges into parts requiring at least $Dn+2$ by admissibility. Thus at $n\ge2$ the core has $m\le\min(Dn+1,3n-3)$ edges. In $U=t_e A+B$ the pivot exponent $a=\alpha_e$ satisfies $0<a<q$. Substitution $u=t_e A/B$ gives $(a-1)! A^{-a}B^{-b'}/(b')_a$ with $b'=q-a$ and $(b')_a$ the rising factorial.

Use ordered ratios of the other times as in [§2 of the theorem](../../../foundations/periods/ALL_ORDERS.md). The two pivot families are spanning trees with the edge forbidden or contracted. Kruskal's algorithm on each family attains every prefix minimum, giving residual polynomials $P,Q$ with constant term one, nonnegative coefficients and individual degrees at most $n$. The remaining $l=m-2$ exponents satisfy $2s_i\in\mathbb Z_{>0}$. For the normalized polynomials $V=1-P/L$, $W=1-Q/M$ of §3 there, the Taylor coefficient polynomial is directly
$$
H_j=\sum_{\substack{0\le i\le j\\\mathrm{binomial\ orders}}}
\frac{(a)_i(b')_{j-i}}{i!(j-i)!}V^iW^{j-i}.
$$
It has individual degree at most $nj$. If $D$ here clears coefficients of $V,W$, then $(4D)^jH_j$ is integral by the central binomial formula. Termwise integration of $x^\nu$ contributes $\prod_i 2/(2s_i+2\nu_i)$. Taking least common multiples through $2nj+\max_i2s_i$ in each variable proves filtration $l$ with slope $2n+1$ after absorbing finitely many initial denominators. The common bound $\rho<1$ on $V,W$ gives radius greater than one.

For differential finiteness set $x_i=w_i^2$. Over $\mathbb Q(z)$ remove the zeros of $(1-zV)(1-zW)$ at $w^2$ and adjoin the square root of $1-zW$ if needed. This is smooth affine, étale over the complement. The lifted cube is relative to its faces. The top form and its $z$ derivatives at fixed $w$ are regular and restrict to zero on each face. Finite-dimensional relative algebraic de Rham cohomology gives a dependence modulo exact relative forms. Integrating gives a differential equation by Stokes. One can find it by enumerating degree and pole bounds for primitives on the ambient affine variety and all face intersections, solving the resulting linear systems over $\mathbb Q(z)$. The alternating face complex computes relative cohomology. At $z=1$ Deligne's weight bounds on the smooth complement and its face intersections give weight at most $2l$, as in the canon.

For exact generators use the displacement series $J(s)$ of the theorem. The denominator $U-sP$ has the same support near zero by the tree formula. Section 3 gives the differential equation over the formal source and direction field with order at most normalized cotree volume. An Euler operator with lowest coefficient $Q_0$ determines every Taylor order except its nonnegative integer roots. After clearing source denominators, multiplication by $Q_0(k)\ne0$ on the polynomial coefficients of order $k$ admits rational elimination by leading monomials. No division by a specialized source value is needed. Each retained coefficient is an actual word coefficient times its rational Taylor factor, giving both inclusions. Products add filtration and weight.

For a second construction of a common finite space across dimensions use each core sector and formal parameters $u_i,v,h$. With $y=\sqrt{Q(w^2)}$ positive, form
$$
\int_{[0,1]^l}
\frac{d^l w}
{(1-sv/P(w^2))(1-sh/y)\prod_i(1-su_i w_i)}.
$$
The same relative argument gives an effective equation in $s$. Its coefficient of $s^{|\nu|+a+j}u^\nu v^a h^j$ is the integral of $w^\nu P^{-a}y^{-j}$. These include all required powers. Retain the finitely many exceptional orders as above. Each retained integral has the same filtration proof after $x_i=w_i^2$, now with $2s_i=\nu_i+1$. Enumerating the finitely many cores gives the common bound $l\le3n-5$. Trees and polygons give rational values directly.

## 5. Two finite checks

On the two long paths of $\Theta(2,2,1)$ let $u,v$ be the respective sums of the two cotree coordinates. The shortened polytope satisfies $0\le u,v\le1$, $u+v\ge1$, with nonnegative coordinates in each pair. Its normalized volume is
$$
4!\int_0^1\int_{1-u}^1 uv\,dv\,du=5.
$$
The exact Hilbert numerators at integer and half-integer pole are $t^3+3t^4+t^5$ and $t^{5/2}+4t^{7/2}$.

For the direct-edge displacement at $H=T=1$ use source $c$ and internal injections $A,B$. With the [two-path moments](README.md) and $q_0=5/2$,
$$
\frac{[s^k]J}{\pi}=
-\frac{(-1)^k(3/2)_k}{3(k+2)!}
\left((c+A+B)^{k+2}-(c+A)^{k+2}-(c+B)^{k+2}+c^{k+2}\right).
$$
The parenthesis obeys the degree-four recurrence with roots $c,c+A,c+B,c+A+B$. Its two preceding differences of powers zero and one vanish. Clearing the factorial ratio gives leading polynomial $(k+2)(k+1)k(k-1)$ and only orders $0,1$ exceptional. [Exact replay](semigroup.py) checks 52 Taylor coefficients including repeated nodes and the zero kernel, and verifies the quotient dimensions by rational elimination through integer part $N+1$ on each residue, with $N$ the edge count. [Log](semigroup.log).
