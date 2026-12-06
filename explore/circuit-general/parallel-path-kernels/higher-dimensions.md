# Parallel paths in arbitrary holomorphic dimension

On $\mathbb R\times\mathbb C^H$ with $H\ge1$, choose an oriented edge $e:A\to B$ of an admissible even-loop parent. Keep $e$ and append $2m$ paths of $H+1$ edges from $A$ to $B$, with disjoint interiors. List the new vertices and edges in path order. Removing a complete added path lowers the loop count by at most one and the edge count by $H+1$. After pruning partial paths, a subgraph containing parent edges therefore satisfies the original local inequality. A subgraph consisting of $l$ complete paths has $(H+1)l$ edges and $l-1$ loops. This proves admissibility of the enlarged graph.

## The original path currents

Let $p_{ij}^\mu$ be holomorphic source component $\mu$ at the $j$th midpoint of path $i$, in the given holomorphic coordinate basis with $\mu=1,\ldots,H$. The index $j$ orders the $H$ interior vertices. Use the original orientation from $A$ to $B$. On a path of total resistance $R_i$, put $X_{ij}$ equal to the resistance from $A$ to its $j$th midpoint divided by $R_i$. Thus $0<X_{i1}<\cdots<X_{iH}<1$. With the direct resistance $R_0$, equivalent resistance $R$ and shares $r_i=R/R_i$ as in the [one-dimensional calculation](README.md), the successive segment currents in positions $t=0,\ldots,H$ are

$$
y_{i,t}^{\mu}=r_i y_e^\mu+
\sum_{\substack{1\le j\le H\\\mathrm{midpoints}}}
 (X_{ij}-\mathbf 1_{t<j})p_{ij}^\mu,\qquad y_0^\mu=r_0 y_e^\mu .
$$

Here $y_e^\mu$ is the parent current at the effective source. Place all new sources at $B$ to define the base parent source. At the tail add $s^\mu=\sum_{\substack{i,j\\\mathrm{midpoints}}}(1-X_{ij})p_{ij}^\mu$ and subtract $s^\mu$ at the head. Indeed the jump from segment $t-1$ to $t$ is $p_{it}^\mu$, while the resistance-weighted path average is $r_i y_e^\mu$. These two equations determine all segment currents.

The real form uses only the path totals. At fixed $R$, the $2m$ internal real rows occupy the $2m$ independent share differentials. The old holomorphic rows lift along the direct edge. For each path the new holomorphic rows must occupy all $H$ differentials $dX_{ij}$. Their matrix in the holomorphic component rows and midpoint columns is $-R_i(p_{ij}^{\mu})_{\mu,j}$. Write $\det(p_i)$ for its source determinant before multiplying by $-R_i$. In particular a linearly dependent set of midpoint sources kills the density on the entire positive cone, including every finite current insertion.

Put $k=2m$ for the number of added paths. The determinant identity $U_{\rm child}=U R^k/\prod_{j=0}^k r_j$ raises the power on each share by $H+1/2$. The internal real determinant contributes $R^k/\prod_j r_j$ and each holomorphic determinant contributes $R_i^H\det(p_i)$ up to its orientation. The remaining scalar weight is

$$
R^m\,r_0^{H-1/2}\prod_{i=1}^k r_i^{-1/2}\det(p_i).
$$

In the adapted cycle basis, changing the resistance totals to adjacent paths and their fractions has sign $(-1)^{H\binom{k}{2}}$. Indeed the total-to-shares change has sign $(-1)^k$, each individual segment block has sign $(-1)^H$, and interleaving the $H$ fractions per path contributes $(-1)^{H\binom{k}{2}}$. Moving blocks of $k$ internal rows past old rows has even parity. Changing the internal rows from component-first to path-first order contributes $(-1)^{\binom H2\binom k2}$. The determinants of the internal real rows and all the factors $-R_i$ give even parity.

For the cycle orientation extend a parent tree by the first $H$ segments of each path. The old grounded vertex may be used since swapping its deleted column with the final ground changes the incidence orientation by $(-1)^{Hk}=1$. The new leaf block in the tree incidence determinant has sign $(-1)^{Hk}=1$. Moving the $Hk$ added tree slots past the old chords has even parity. Grouping all tree slots before all appended chords contributes $(-1)^{H\binom{k}{2}}$. The internal cycles have unit columns on those appended chords, and changing their return path from the direct edge to the tree adds old cycles only. Thus the orientation correction of the adapted cycle basis, raised to its required power $H+1$, is $(-1)^{H(H+1)\binom{k}{2}}=1$. The net sign in the full projective integral is

$$
(-1)^{mH(H+1)/2}.
$$

## Source derivatives and integration

Expand an original word using the segment formulas. In one term let $h_j$ be the power of share $r_j$, let $\ell=\sum_j h_j$ be the number of retained parent currents on $e$, and let $W$ include those currents together with every exterior insertion. Its coefficient is a polynomial in the $X_{ij}$. Denote by $\partial_{e,\mu}$ the source derivative which adds one unit in holomorphic direction $\mu$ at $A$ and subtracts it at $B$. Let $K[W]$ be the parent current moment with its original normalization.

The real Gaussian on distinct branches has conditional cross covariance $r_i r_j/(2R)$. Its $k$ distinct internal factors produce the even moment of $w_e+X$ with independent centered scalar Gaussian $X$ of variance $1/(2R)$. Integrating $\exp(zR(w_e+X)^2)$ changes the parent resistance to $R/(1-z)$ as in the [rank-one calculation](README.md#eliminating-the-repeated-real-current). The scalar response $\eta=y_e(b_e)$ to a unit injection on $e$ acts diagonally in all holomorphic components. For $u=z/(1-z)$ the affine map from a shift $s^\mu$ of the parent source to $s^\mu+u y_e^\mu(s)$ has determinant $(1+u\eta)^H$. Taylor expansion of a test polynomial under this map and integration by parts give its inverse change of density at order $u^j$ as

$$
\frac{(-1)^j}{j!}\,
\partial_{e,\mu_1}\cdots\partial_{e,\mu_j}
\big(y_e^{\mu_1}\cdots y_e^{\mu_j} f\big).
$$

This follows equally by testing against a compactly supported smooth function and Taylor expanding it to order $j$. The ratio $U(R/(1-z))^H/U(R)^H$ supplies the same determinant in the denominator and $(1-z)^{-H}$. Together the real Gaussian and the $\ell$ old currents leave $(1-z)^{-H-1/2-\ell}$. The convergence and finite differentiation argument in the one-dimensional proof applies componentwise. Writing $(a)_j$ for the rising factorial, the contribution of the term is its $X$-polynomial times

$$
\begin{aligned}
&(-1)^{mH(H+1)/2}
\frac{\pi^m\prod_{i=1}^{2m}\det(p_i)}{(H+1/2)_m}
\frac{(H+1/2)_{h_0}\prod_{i=1}^{2m}(1/2)_{h_i}}{(H+m+1/2)_\ell}\\
&\quad\times
\sum_{\substack{0\le j\le m\\\mathrm{source\ derivatives}}}
(-1)^j\binom mj(H+\ell+j+1/2)_{m-j}\,
\partial_{e,\mu_1}\cdots\partial_{e,\mu_j}
K[y_e^{\mu_1}\cdots y_e^{\mu_j}W](s).
\end{aligned}
$$

The shifts $s^\mu$ are evaluated after differentiation. Successive integration on each ordered path simplex replaces $\prod_{j=1}^H X_{ij}^{a_j}$ by $\prod_{j=1}^H(j+a_1+\cdots+a_j)^{-1}$. This gives a finite calculation in the parent source polynomials for every word. [Polynomial evaluator](higher_dimension.py)

## Sharp physical span

Give the two added paths sources $h$ times the coordinate basis in midpoint order, and subtract their total at $B$. Each path yields determinant $h^H$ and simplex volume $1/H!$. Lift every marked factor on $e$ to the sum of the direct current and the first current on both new paths. At $h=0$ this is the parent current. All terms containing an extra midpoint source drop out of the coefficient of $h^{2H}$. If $N=(H+1)n+1$ is the parent edge count and $|W|$ its insertion order, take the holomorphic source divergence of the integrated vertex equations. There are $Hn+1$ independent vertex sources, each of dimension $H$, and $K[W]$ is homogeneous of degree $Hn+|W|$. Therefore

$$
\sum_{\substack{e\\\mathrm{parent\ edges}}}
\partial_{e,\mu}K[y_e^\mu W]
=\bigl(H(Hn+1)+Hn+|W|\bigr)K[W]=(HN+|W|)K[W].
$$

In the path formula the terms of order $j=0$ sum to $\big((H+1/2)N+|W|\big)K[W]$ before the common prefactor. The $j=1$ term subtracts the divergence above. Consequently

$$
\sum_{\substack{e\\\mathrm{attachment\ edges}}}[h^{2H}]K_{\rm child}[W]
=(-1)^{H(H+1)/2}\frac{\pi N}{(2H+1)(H!)^2}\,K[W].
$$

For each $H\ge1$, start with the four-loop prism and $K_{3,3}$ in one holomorphic direction and raise the holomorphic dimension by successive cotree subdivisions. The [signed cotree identity](../../ht-families/dimension_raise.md) expresses each parent period as a finite integral-source combination of child periods. The [two independent prism rows](README.md#sharpness-at-every-even-loop-order) thus persist at four loops for every $H$. Every such four-loop subdivision with any finite holomorphic-current word has period in $\mathbb Q\pi^2+\mathbb Q\pi^4$ by the [three-terminal integration](../three-point-periods/README.md).

At fixed $H$, iterate the parallel-path addition on those seeds. The trace identity multiplies the space of reachable periods by $\pi$ at each two-loop step, by coefficient extraction from rational-source child values. The finite path formula bounds the span from above at all insertion orders. The vertex equation raises insertion order once at any source with nonzero moment. For the resulting family, every even $n\ge4$ and each finite insertion order give exactly

$$
\operatorname{span}_{\mathbb Q}K[W]
=\mathbb Q\pi^{n/2}+\mathbb Q\pi^{n/2+2}.
$$

## A six-loop kernel on $\mathbb R\times\mathbb C^2$

Use the prism edge order $01,02,12,34,35,45,03,14,25$. Subdivide the cotree in slots $(2,5,7,8)$ once, with its four new vertices immediately before the old root. Its oriented cycle minor is one. Then append two three-segment paths parallel to $01$. On the original six vertices take first components $(1,2,-1,3,-2,-3)$, and in the second component put $-4$ at the old root. Each cotree midpoint carries $(0,1)$. Each new path has consecutive midpoint sources $(1,0),(0,1)$. Subtract $(2,2)$ at vertex 1. At these balanced sources the six-loop bare kernel is

$$
K=-\frac{147157659599}{141455160000}\pi^3+
\frac{25974899}{246343680}\pi^5 .
$$

The cotree fractions contribute $\prod_{i\in\{2,5,7,8\}}t_i/U$ in the four-loop prism. The first effective shift on each three-segment path is $u=1-X_{i1}$ with measure $u\,du$ after integrating $X_{i2}$. The unmarked density is independent of the second-component sources on original vertices. On varying these sources in the $01$ direction the first moment in the second component differentiates to $\eta D$, where $\eta=1-t_0\partial_{t_0}\log U$ and $D$ is the bare density. Leaving the radial derivative inside the integral gives 4,056 scalar orbits at pole $13/2$. Eliminating it gives 4,054. The two numerator polynomials differ and integrate to the same two coefficients. Two direct grounded cofactors use all 19 original edge times.

Separately, five bare integrals and sixteen first-current integrals on the four-loop cotree subdivision reconstruct the parent polynomials in both endpoint shifts. The second-component current is affine in all four cotree fractions. Its constant term places half of each midpoint charge at each endpoint. The polynomial evaluator applied to these three reconstructed inputs reproduces the displayed six-loop value.

From the repository root, the [replay](dimension_checks.py) also checks 15 bare and inserted series–parallel integrals at $H=1,2,3,4$. [Output](dimension_checks.log)

~~~sh
PYTHONPATH=code python3 explore/circuit-general/parallel-path-kernels/dimension_checks.py
~~~
