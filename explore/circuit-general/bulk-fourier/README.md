# Bulk kernels at external topological momentum

For a connected admissible bulk graph with $n>0$ loops in $H$ holomorphic and $T\ge1$ real directions, put $N=(H+T)n+1$, the number of edges. Give each vertex a real Fourier momentum $\kappa_v$ with total zero. On the heat boundary $\min_e t_e=\varepsilon$, the limit as $\varepsilon\downarrow0$ equals the zero-momentum projective kernel for every finite word of original holomorphic currents. This holds for each fixed upper cutoff $L>0$ and for $L=\infty$. At finite $\varepsilon$ the integral can depend on $\kappa$ even when its local limit vanishes. The calculation uses the repository's reduced kernel and its original edge order. [Kernel conventions](../../../code/htk/CONVENTIONS.md#2-reduced-kernel) · [Marked heat boundary](../../../sources/LLC_main.tex)

## Fourier continuation on a marked face

Let $t$ be the diagonal matrix of positive edge times, $B$ the grounded incidence matrix and $C$ the oriented cycle matrix. In each coordinate, the original holomorphic current $y$ and the real mean $\bar w$ solve the same circuit with respective sources $\lambda$ and $\kappa$.

$$
\Lambda=B^{\mathsf T}t^{-1}B,\qquad
y=t^{-1}B\Lambda^{-1}\lambda,\qquad
\bar w=t^{-1}B\Lambda^{-1}\kappa .
$$

The Fourier source in the original Gaussian generating integral is $\mathrm i\kappa$. With the Euclidean norm on the real directions, its exponential becomes $e^{-P}$, where

$$
P(t)=\sum_{\substack{e\in I\\\mathrm{edges}}}t_e|\bar w_e|^2
=\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa).
$$

Here $I$ is the original edge set. Put $M=CtC^{\mathsf T}$ and $U=\det M$. For each real coordinate the mean is $\mathrm i\bar w$, and the covariance matrix is $\tfrac12(t^{-1}-C^{\mathsf T}M^{-1}C)$. Different real coordinates are independent. For an ordered set $S$ of $n$ distinct edges the Gaussian block has coefficient $\det C_{[:,S]}$ times the Wick moment of the $n$ currents on $S$. An unpaired edge contributes its mean and a pair of distinct edges contributes $-(C^{\mathsf T}M^{-1}C)_{ef}/2$. Removing the common phase $\mathrm i^{nT}$ from all $T$ blocks changes these two factors to $\bar w_e$ and $+(C^{\mathsf T}M^{-1}C)_{ef}/2$, respectively.

The holomorphic block in direction $i$ has coefficient $\det C_{[:,S]}\prod_{e\in S}y_e^i$. Wedge the real blocks first and then the holomorphic blocks in their original order, multiply by $e^{-P}U^{-H-T/2}$, and insert the requested product of $y_e^i$. The result is $D(t)\,\iota_E\bigwedge_e dt_e$, where $E$ scales all edge times together. Indeed $C t\bar w=Cty=0$ makes the mean one-forms horizontal. The connected pair of cycle one-forms is $-\tfrac12 dM\,M^{-1}\wedge dM$ in matrix notation. Contracting with $E$ gives zero since $\iota_E dM=M$. This proves horizontality separately at each total number $j$ of unpaired real currents.

The cofactor omitting edge $e$ is $(-1)^e t_e D(t)$ in zero-based order. The orientation of its marked face is $(-1)^e\bigwedge_{f\ne e}dt_f$. Thus every face contributes the ordinary integral of $\varepsilon D(t)$ with its sign. Intersections of marked faces have lower dimension.

## Absolute convergence at every corner

Write $t=rs$ on $\max s=1$. Currents have degree zero, $P(rs)=rP(s)$, and a connected covariance at $rs$ is $r^{-1}$ times its value at $s$. After pulling back the differentials, the term with $j$ means has scale

$$
r^{N-1-n(H+T/2)-(nT-j)/2}e^{-rP(s)}
=r^{j/2}e^{-rP(s)}.
$$

On the actual marked boundary $r=\varepsilon/\min s$ and $\min s\ge\varepsilon/L$ for finite $L$. Terms containing $dr$ vanish by horizontality. This gives one positive projective section of the union of the marked faces, up to ties of measure zero.

Order the edges so $s_{e_1}\le\cdots\le s_{e_N}=1$ and use the ratios $x_k=s_{e_k}/s_{e_{k+1}}$. For the prefix $A=\{e_1,\ldots,e_k\}$ let $\ell(A)$ be its cycle rank. The greedy spanning tree in this order contains exactly $k-\ell(A)$ of its edges. Its cotree monomial in the positive spanning-tree polynomial gives the simultaneous bound on all prefixes

$$
 U(s)\ \ge\ \prod_{k=1}^{N-1}x_k^{\ell(\{e_1,\ldots,e_k\})},
 \qquad
 \left|\frac{\partial(s_{e_1},\ldots,s_{e_{N-1}})}
 {\partial(x_1,\ldots,x_{N-1})}\right|
 =\prod_{k=1}^{N-1}x_k^{k-1}.
$$

Each current is the average of spanning-tree currents with positive weights $\prod_{e\notin\tau}s_e/U(s)$ for a tree $\tau$. Its absolute value in holomorphic direction $i$ is at most the sum of $|\lambda_v^i|$ over non-root vertices. The same bound with $\kappa$ applies to the real means. This retains currents on subdivided edges and repeated insertions. [Tree-current identity and proof](../twistor-wheel-periods/README.md#original-current-jacobian)

The matrix $s^{1/2}C^{\mathsf T}M^{-1}Cs^{1/2}$ at $s$ is symmetric and idempotent. Its operator norm is one. The absolute pair factor on distinct $e,f$ is therefore bounded by $1/(2\sqrt{s_es_f})$. For the $j$ unpaired real slots, $s_e|\bar w_e|^2\le P(s)$ gives

$$
r^{j/2}e^{-rP(s)}
 \prod_{\substack{e\ \mathrm{unpaired}\\\mathrm{real\ slots}}}
 |\bar w_e^{\,\mu(e)}|
\ \le\
 \lceil j/2\rceil!
 \prod_{\substack{e\ \mathrm{unpaired}\\\mathrm{real\ slots}}}s_e^{-1/2}.
$$

Here $\mu(e)$ labels the real coordinate of that slot. For $rP\le1$ the scalar bound follows immediately. For $rP\ge1$ it follows by retaining the term of degree $\lceil j/2\rceil$ in $e^{rP}$. The bound is uniform for all $0\le r<\infty$. With a finite cutoff, $r\le L$, the tree bound also controls the original Laplace generating sources, since their exponential is bounded there.

A nonzero cycle minor uses the complement of a spanning tree. Indeed, projection of a cycle to $n$ chosen edges has zero kernel exactly when the remaining $N-n$ edges contain no cycle. They then form a spanning tree, and its fundamental cycles give minor of absolute value one. Every such cotree uses at least $\ell(A)$ edges of $A$. The $H$ holomorphic blocks have disjoint supports in the cofactor, so at most $k-H\ell(A)$ real slots can lie in $A$. Including the Jacobian, the exponent of $x_k$ in the bound plus one is at least

$$
k-(H+T/2)\ell(A)-\tfrac12\bigl(k-H\ell(A)\bigr)
=\tfrac12\bigl(k-(H+T)\ell(A)\bigr)\ \ge\ \tfrac12 .
$$

The last inequality follows by applying the local admissibility inequality to each connected component of the nonempty prefix with edges. Each chart thus has an integrable majorant equal to a constant times $\prod_{k=1}^{N-1}x_k^{-1/2}$. For each interior $s$, $r\to0$ as $\varepsilon\downarrow0$. Every $j>0$ term vanishes, and $e^{-rP(s)}\to1$ for $j=0$. Dominated convergence on all $N!$ charts proves the stated equality. In particular the local positive-loop kernel vanishes for $T\ge2$ and for odd $n$ at $T=1$, at arbitrary real external Fourier momenta. [Zero-momentum Pfaffian calculation, §5](../../taxonomy/one-loop/REPORT.md)

For finite $\varepsilon$, the unbounded part $\max t>L$ corresponds to $\prod_k x_k<\varepsilon/L$. Its integral against the chart majorant is bounded using

$$
\int_{\prod_k x_k<\varepsilon/L}\prod_{k=1}^{N-1}x_k^{-1/2}\,d^{N-1}x
\ \le\ (\varepsilon/L)^{1/4}\prod_{k=1}^{N-1}\int_0^1 x_k^{-3/4}\,dx_k
=4^{N-1}(\varepsilon/L)^{1/4}.
$$

An explicit chart constant is the product of the tree bounds for all $nH$ holomorphic factors and the inserted factors, multiplied by $(N-1)!/(n!)^{H+T}$ for the ordered partition of edge slots, the number of partial matchings on $n$ labels raised to power $T$, and $\lceil nT/2\rceil!$. These factors and all $N!$ sectors are included in the rational tail returned by the evaluator.

## Exact controls

On the oriented bigon $0\to1\to0$, take $(H,T)=(0,1)$ and non-root momentum one. Then $U=t_0+t_1$, $P=t_0t_1/U$ and $\mathrm i^{-1}D=-e^{-P}/U^{3/2}$. Summing both marked faces and substituting $u=\varepsilon/\sqrt{\varepsilon+t}$ gives

$$
-2\varepsilon\int_\varepsilon^L
  \frac{e^{-\varepsilon t/(\varepsilon+t)}}{(\varepsilon+t)^{3/2}}\,dt
=-4e^{-\varepsilon}\int_{\varepsilon/\sqrt{\varepsilon+L}}^{\sqrt{\varepsilon/2}}
  e^{u^2}\,du .
$$

At $(\varepsilon,L)=(2,14)$ integrating the Taylor bounds of degrees 20 and 21 for $e^{-(2-u^2)}$ gives the strict interval $(-496769616816,-496769616815)/10^{12}$. All five successive rational face enclosures contain it. The primitive with lower endpoint zero also checks the unbounded tail.

Subdivide one edge of the tetrahedron. In the oriented edge order $04,14,02,03,12,13,23$ take the four non-root holomorphic sources $(1,2,-1,-3)$ and Fourier momenta $(2,1,0,2)$ at $(H,T)=(1,1)$. At unit times $U=24$, $UP=340$ and $\mathrm i^{-3}e^P U^{9/2}D=-1760$. For $(\varepsilon,L)=(1,5/4)$ the integral over all seven marked faces satisfies

$$
-\frac{6}{10^{12}}
<\ \mathrm i^{-3}\int_{\partial_{\mathrm{UV}}[1,5/4]^7}
D\,\iota_E\bigwedge_e dt_e
<-\frac{3}{10^{15}}.
$$

Its local integral vanishes. At four loops on $K_{3,3}$ orient edges from $\{0,1,2\}$ to $\{3,4,5\}$ in lexicographic order. For independent holomorphic sources $(1,-1,0,1,0)$ and Fourier momenta $(2,-1,3,1,-2)$, the local integral with the original current on edge $03$ is

$$
\frac{2243}{4725}\pi^2-\frac{121}{2520}\pi^4 .
$$

For $s=(1,3,2,1,2,4,3,1,2)$ one has $U(s)=1409$, $P(s)=17491/1409$. After removing $e^{-rP(s)}/\sqrt{U(s)}$ from the pulled-back first-current density, the coefficients of $1,r,r^2$ are

$$
-\frac{4625775}{11106697948772098},\qquad
\frac{165740166900}{7824668704909943041},\qquad
-\frac{74849346000}{7824668704909943041}.
$$

The replay computes these coefficients in a second cycle basis using the grounded vertex covariance. Every omitted edge gives the same values. It recovers all fifty previously integrated outputs on five source assignments and checks all 126 and 510 proper nonempty edge subsets of the tetrahedron subdivision and $K_{3,3}$, respectively. [Independent integrated values](../composite-topological-response/integrated.json)

## Evaluation and replay

In `htk.bulk_momentum`, `ultraviolet_kernel(graph, sources, momenta, H=..., T=..., word=...)` returns the local value using the bulk dispatcher. For positive loop number `FourierBulkKernel(graph, sources, momenta, H=..., T=...)` constructs the exact original-edge polynomial. The two source arrays accept non-root rows, balanced full rows, or dictionaries keyed by vertices. Current slots in `word` are zero-based original edge and holomorphic component pairs.

`interval(epsilon, L, word=..., subdivisions=..., bits=...)` bounds the real coefficient of $\mathrm i^{nT}$ on the complete finite boundary. On each cell, positive and negative numerator monomials are bounded at opposite corners. Both $U$ and $P$ are increasing in each resistance, $U$ by its tree sum and $P$ by minimization of the electrical energy at fixed divergence. Dyadic square roots and alternating exponential bounds enclose the denominator and damping. The enclosure converges as the mesh and arithmetic errors tend to zero since $\varepsilon>0$ and the finite faces are compact. `tail_bound(epsilon, L, word=...)` bounds the absolute difference from the integral with $L=\infty$. Polynomial, minor and complete-grid budgets raise explicit errors. [Implementation](../../../code/htk/bulk_momentum.py)

From the repository root with Python, python-flint, NetworkX and SymPy, run

~~~sh
python3 explore/circuit-general/bulk-fourier/checks.py
python3 code/tests/test_bulk_momentum.py
python3 code/tests/test_bulk_kernels.py
~~~
