# Adding pairs of parallel paths on the real line times the complex line

Take an admissible oriented bulk graph with $n$ even loops, $2n+1$ edges, one holomorphic direction and one topological direction. Keep an edge $e:A\to B$. Append $2m$ paths $A\to v_i\to B$ in that order, with the two edges of each path adjacent. The graph gains $2m$ loops. A degree-two vertex with distinct neighbours preserves the Laman inequalities. On a subset containing the new vertex and at least two old vertices, the edge count and the bound $2|V|-3$ each increase by at most two and exactly two, respectively. A two-vertex subset contains at most one edge.

The complete physical kernel reduces to a finite sum of ordinary holomorphic-current moments on the parent graph. At every even loop order $n\ge4$, the physical periods of iterated additions to the prism and $K_{3,3}$ span precisely

$$
\mathbb Q\pi^{n/2}+\mathbb Q\pi^{n/2+2}.
$$

The same equality holds at each fixed finite current order. The [higher-dimensional calculation](higher-dimensions.md) extends it to every positive holomorphic dimension and evaluates a 19-edge six-loop kernel. All formulas use the [original oriented kernel and projective measure](../../../code/htk/CONVENTIONS.md).

## Original sources and signs

Write $p_i$ for the holomorphic source at $v_i$, $R_0$ for the resistance of the direct edge, $R_i$ for the sum of the two resistances on path $i$, and $x_i$ for the first resistance divided by $R_i$. The equivalent resistance $R$ and conductance shares $r_j$ obey

$$
R^{-1}=\sum_{\substack{0\le j\le2m\\\mathrm{branches}}}R_j^{-1},
\qquad r_j=R/R_j,\qquad \sum_{\substack{0\le j\le2m\\\mathrm{branches}}}r_j=1 .
$$

Place every $p_i$ at $B$ to define the balanced parent source $\lambda$. Let $b_e$ inject $+1$ at $A$ and $-1$ at $B$. The effective source is $\lambda+s b_e$, with $s=\sum_{\substack{1\le i\le2m\\\mathrm{paths}}}p_i(1-x_i)$. If $y_e$ is the parent current at that source, Ohm's law and the original vertex equation give the three child currents

$$
y_0=r_0y_e,\qquad y_{i,-}=r_i y_e-(1-x_i)p_i,\qquad
y_{i,+}=r_i y_e+x_i p_i .
$$

For a product $W$ on exterior edges write $K[W](\lambda)$ for the parent integral with those currents inserted. The bare child value is

$$
(-1)^m\pi^m\prod_i p_i
\int_{[0,1]^{2m}}d^{2m}x\,
\sum_{\substack{0\le j\le m\\\mathrm{source\ derivatives}}}
\frac{(-1)^j\binom mj}{(3/2)_j}\,
\partial_{b_e}^{\,j} K[y_e^j](\lambda+s b_e).
\tag{1}
$$

Here $\partial_{b_e}$ differentiates in the source direction $b_e$, and $(z)_j=z(z+1)\cdots(z+j-1)$ with $(z)_0=1$. The remaining integrand is a polynomial in the original path fractions. Its unit-interval monomial integrals are $1/(h+1)$ in degree $h$. Thus (1) is a finite exact integration for arbitrary rational sources whenever the parent moments are known. For an exterior insertion replace $K[y_e^j]$ by $K[y_e^j W]$.

## The real Gaussian on the parallel branches

Use the cycle matrix $C$, period matrix $M=CtC^{\mathsf T}$, and $U=\det M$ of the original kernel, with $t$ the diagonal matrix of resistances. In the real exterior product each selected edge appears once. Its Wick contractions therefore agree with those of $w=\mathrm i C^{\mathsf T}\xi$, where the real cycle variable $\xi$ has normalized Gaussian density with exponent $-\xi^{\mathsf T}M\xi$. The covariance of $w$ is $-C^{\mathsf T}M^{-1}C/2$. This representation has the same off-diagonal entries as the grounded real-current covariance.

Split a cycle flow on the parallel branches into $w_j=r_jw_e+v_j$, with the internal flows satisfying $\sum_j v_j=0$. Orthogonality in the resistance metric follows from $R_jr_j=R$. The internal Gaussian is independent of the parent. Its covariance is $-(\operatorname{diag}(r)-rr^{\mathsf T})/(2R)$, by conditioning independent branch Gaussians on their sum. The determinant in this change is equivalently the spanning-tree identity

$$
U_{\rm child}=U\frac{\prod_{j=0}^{2m}R_j}{R}
=U\,\frac{R^{2m}}{\prod_{j=0}^{2m}r_j}.
$$

Use the projective slice with $R$ fixed. The new internal cycles run along path $i$ and back along the direct edge. Lift the old cycles along the direct edge. The real forms are independent of $dx_i$ because the cycle flow agrees on the two segments. The $2m$ internal holomorphic rows must supply all the $dx_i$; their diagonal entries are $-p_i R_i$. The internal real rows then consume every $dr_i$. On the remaining exterior differentials the old rows are exactly the old rows with $e$ omitted.

Writing $k=2m$ within this determinant, the coefficient on $dr_1\cdots dr_k$ of the internal real rows $w_i\,dR_i-w_0\,dR_0$ is

$$
(-R)^k\sum_{\substack{0\le l\le k\\\mathrm{omitted\ branch}}}
\prod_{j\ne l}\frac{w_j}{r_j^2}.
$$

Every pair of distinct $v_j/r_j$ has covariance $1/(2R)$. Hence the conditional moment of $\prod_{j\ne l}(w_j/r_j)$ equals the moment of $(w_e+X)^k$ for one independent centered real Gaussian $X$ of variance $1/(2R)$. The remaining sum of reciprocal shares is $1/\prod_j r_j$. The factors from $U_{\rm child}^{-3/2}$ and the internal holomorphic rows leave the positive weight

$$
R^m\prod_i p_i\, r_0^{1/2}\prod_{i=1}^{2m}r_i^{-1/2}.
$$

The coordinate change from $(R,r_1,\ldots,r_k)$ to the branch totals has sign $(-1)^k$. Passing from all totals and all $x_i$ to adjacent pairs has sign $(-1)^{k(k-1)/2+k}$. Moving the $k$ internal real rows past the old holomorphic rows gives $(-1)^{kn}=1$. Together with the two internal determinants the overall sign is $(-1)^m$. The positive share integral is

$$
\frac{\Gamma(3/2)\Gamma(1/2)^{2m}}{\Gamma(m+3/2)}
=\frac{\pi^m}{(3/2)_m}.
$$

## Eliminating the repeated real current

Retain a factor $y_e^\ell W$ on the parent. In the cofactor omitting $e$, generate the even contractions by inserting $\exp(zR(w_e+X)^2)$. The scalar Gaussian integral over $X$ gives $(1-z)^{-1/2}\exp(zRw_e^2/(1-z))$. The remaining cycle Gaussian changes the resistance on $e$ to $R'=R/(1-z)$. The variables on all other edges stay fixed. In the positive projective integral use a different edge to fix the scale, so $dR/R=dR'/R'$. The single-edge parent follows directly with $w_e=0$.

In the changed circuit let $y=y_e(\lambda)$ and $\eta=y_e(b_e)$. At the same terminal potentials, the current on $e$ is multiplied by $1-z$ in passing from $R$ to $R'$. By conservation the old exterior currents are the new ones at the source $\lambda-u y b_e/(1+u\eta)$, where $u=z/(1-z)$. The old current on $e$ has the additional factor $(1-z)^{-1}$. Since $U$ is affine in $R'$ and $R'\partial_{R'}\log U=1-\eta$, the holomorphic determinant factor has ratio

$$
\frac{U(R')}{U(R)}=\frac1{(1-z)(1+u\eta)}.
$$

For any polynomial $f$ in the source, Taylor expansion and $\partial_{b_e}y=\eta$ give

$$
\frac{f(\lambda-u y b_e/(1+u\eta))}{1+u\eta}
=\sum_{\substack{j\ge0\\\mathrm{Taylor\ series}}}
\frac{(-u)^j}{j!}\,\partial_{b_e}^{\,j}(y^j f)(\lambda).
$$

Indeed, Leibniz's rule gives the coefficient of $y^h\partial_{b_e}^hf/h!$ at order $u^j$ as $(-1)^j\binom jh\eta^{j-h}$. Including the scalar Gaussian and the $\ell$ currents on $e$ leaves $(1-z)^{-3/2-\ell}$. Extracting $m!$ times the coefficient of $z^m$ gives the parent combination

$$
\sum_{\substack{0\le j\le m\\\mathrm{source\ derivatives}}}
(-1)^j\binom mj(j+\ell+3/2)_{m-j}\,
\partial_{b_e}^{\,j}K[y_e^{\ell+j}W].
\tag{2}
$$

For $\ell=0$ the share integral gives (1). For an original path-current word, expand the three current formulas above. A term with share powers $h_0,\ldots,h_{2m}$ has $\ell=\sum_j h_j$. Multiply (2) by

$$
(-1)^m\frac{\pi^m\prod_i p_i}{(3/2)_m}
\frac{(3/2)_{h_0}\prod_{i=1}^{2m}(1/2)_{h_i}}{(m+3/2)_\ell}
$$

and integrate its remaining polynomial in $x$. This includes repeated original edges, reversed current orientations and sources on the grounded vertex. The [evaluator](../../../code/htk/parallel_paths.py) integrates each source polynomial by interpolation at one more node than its degree. A bare parent has degree $n$; each current adds one.

Absolute convergence of the parent form and every finite holomorphic-current insertion follows from the [ordered-sector bound](../bulk-fourier/README.md). For a polynomial numerator, shrink a proper edge subset with positive internal ratios. On an open set of ratios its lowest-degree polynomial is nonzero. Absolute integrability forces the strict power-counting inequality for that lowest degree, hence for every monomial. Ordered sectors then give monomial majorants. This applies to source coefficients by finite polynomial interpolation. For small complex $z$, $|U(R')|$ is bounded below by a fixed positive multiple of $U(R)$ by its affine dependence with positive coefficients. Every numerator monomial changes in magnitude by a bounded factor, and the tree formula bounds $y$ and $\eta$ uniformly there. The majorants therefore permit the finite coefficient extraction under the projective integral.

## Sharpness at every even loop order

For each parent edge append two paths, give both midpoints source $h$, and subtract $2h$ at its head. Thus the parent at $h=0$ has the original source. For a word $W$, lift each occurrence of the selected edge to the sum of the direct current and both first-segment currents. At $h=0$ that sum is $y_e$. Let $\ell_e$ be its multiplicity in $W$ and let $K_{\rm child}[W]$ use the expanded lift. Equation (2) gives

$$
[h^2]K_{\rm child}[W]
=-\pi\left[\left(1+\frac{2\ell_e}{3}\right)K[W]
-\frac23\partial_{b_e}K[y_eW]\right].
$$

Kirchhoff's equation integrated against $W$ is $\sum_{\substack{e\\\mathrm{edges}}} b_e K[y_e W]=\lambda K[W]$ on the independent non-root sources. Taking its divergence gives $(n+1+n+|W|)K[W]$ on the right by homogeneity and the $n+1$ independent sources. Summing the preceding coefficient over the $2n+1$ edges yields

$$
\sum_{\substack{e\\\mathrm{attachment\ edges}}}[h^2]K_{\rm child}[W]
=-\frac{2n+1}{3}\,\pi K[W].
\tag{3}
$$

Finite rational interpolation extracts $[h^2]$ from integer $h$. Thus each two-loop addition embeds $\pi$ times the parent's rational period span into that of its descendants. In the order $\pi^2,\pi^4$, the four-loop prism has the two bare rows $(311/630,-17/360)$ and $(-704/315,73/315)$ at the balanced sources $(1,1,0,-1,0,-1)$ and $(1,2,-1,3,-2,-3)$. Their determinant is $1759/198450$. Equation (3) supplies the lower bound at every even order. Equation (2) and the [four-loop all-current upper bound](../three-point-periods/README.md) give the reverse inclusion by induction. The transcendence of $\pi$ gives dimension two. At a source with a nonzero moment some $\lambda_v\ne0$. The vertex equation expresses that moment using moments with one more current, proving sharpness at every fixed insertion order.

## Six and eight loops

Use the stored prism and $K_{3,3}$ edge orders. Attach the paths to the first edge and append the new vertices in path order. For the six-loop sources $(1,2,-1,3,-2,-4,2,-1)$ the two bare values are

$$
K_{\rm prism}=-\frac{142943}{85050}\pi^3+\frac{26659}{181440}\pi^5,
\qquad
K_{K_{3,3}}=\frac{25610}{567}\pi^3-\frac{3467}{756}\pi^5 .
$$

On $K_{3,3}$ with four appended paths, at $(1,-1,0,1,0,-2,1,-1,2,-1)$ the eight-loop value is

$$
K=-\frac{44936}{37125}\pi^4+\frac{1823}{14850}\pi^6 .
$$

On the distinct six-loop core $K_{3,4}$, subdivide $03$ by vertex $7$ and orient the two segments $0\to7\to3$. Keep the other edges directed from the three-vertex part to the four-vertex part. At sources $(1,2,-1,2,1,-1,1,-5)$ the swap $(4\,6)$ fixes all sources and exchanges three edge pairs. The bare integral equals its negative. The same calculation gives zero for every word on the two split edges, including their Kirchhoff difference. At times $1,\ldots,13$ in split-segments-first, then lexicographic order, the original grounded Pfaffian has

$$
\sqrt{59894576}\,D
=-\frac{85189773383843180839784744315}{90168533857074962408335017130694444710658048}.
$$

More generally its bare source polynomial is alternating in $\lambda_4,\lambda_5,\lambda_6$. Each transposition exchanges three edge pairs. It is therefore divisible by all three pairwise differences. The [complete physical polynomial](../subdivided-bipartite/README.md) evaluates both channels at arbitrary balanced sources.

## Exact checks

The [original-graph replay](checks.py) checks the reconstructed density and every original current at two rational time assignments at both six and eight loops. It evaluates all 18 choices of attachment on the two labeled cores, checks the nine-edge trace by interpolation of full six-loop values, and compares six bare or inserted integrals with the independent series–parallel evaluator. The single-edge parent also gives the 22-loop value $-\pi^{11}/23$. [Output](checks.log)

The [scalar replay](scalar_replay.py) retains the resistance derivative before taking the projective integral. At fixed $R$, the factor $dR'/dR=(1-z)^{-1}$ changes the coefficient operator for a parent density $F$ to

$$
[z^h](1-z)^{-c}F(R/(1-z))
=\frac1{h!}\prod_{i=0}^{h-1}(R\partial_R+c+i)F(R),
\qquad c=5/2+\ell+j .
$$

On a numerator $P$ at pole $q$, one such factor gives $[U(R\partial_R+c)P-qR(\partial_RU)P]/U^{q+1}$. The replay constructs the parent polynomial from its original Pfaffian, applies these operators, and integrates the resulting scalar monomials by three-point position integrals. This retains the radial terms discarded by a projective integration by parts. It also integrates both oriented first moments on a split path and checks their difference against the bare kernel. [Output](scalar_replay.log)

From the repository root, with python-flint, NetworkX, NumPy and SymPy installed, run

~~~sh
PYTHONPATH=code python3 explore/circuit-general/parallel-path-kernels/checks.py
PYTHONPATH=code python3 explore/circuit-general/parallel-path-kernels/scalar_replay.py
~~~
