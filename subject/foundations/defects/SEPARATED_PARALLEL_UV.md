# All-loop separated UV-face kernels for parallel paths

This generalizes [the two-path separated cycle](SEPARATED_CYCLE_UV.md) to any number of parallel paths. The result is for a noncoincident fixed-vertex family and not for arbitrary graphs, finite full time-volume amplitudes, or diagonal distributions.

## Family and result

Take \(P\ge2\) internally disjoint paths between graph vertices \(A,B\), with \(N\) total edges and loop number \(P-1\); edges on each path are oriented from \(A\) to \(B\). Work in \(\mathbb C^H\). Fix both endpoints in \(d\) complex directions, \(1\le d\le H\), and fix only \(A\) in the other \(H-d\) directions. All fixed-coordinate differentials vanish; the free coordinates of \(B\) are integrated. Allow arbitrary holomorphic exponential sources at free vertices and arbitrary finite words in original holomorphic edge currents. Require
\[
H(P-1)+d=N-1,\qquad
\rho=\sum_{\text{doubly fixed directions }c}|A^c-B^c|^2>0.
\]
The degree condition follows because the relative cycle rank in each anchored direction is \(P\), and in each merely rooted direction is \(P-1\).

Use the inward UV faces of \([\varepsilon,L]^N\) with the normalized [repository heat form](DEFECT.md). The UV limit at finite \(L\) exists. All scale integrations reduce to finite combinations of integer-index incomplete gamma functions; the remaining angular integrals are over the explicitly specified product-simplex facets. In the subsequent \(L\to\infty\) limit the scale integrations are factorial/Dirichlet moments and the angular integrals are polynomial-exponential simplex integrals. This gives exact finite exponential divided-difference formulas, including derivatives for the angular polynomials, for every graph and holomorphic current word in this family.

## 1. Anchored and rooted factors

Let \(s_j\) be the total time on path \(j\), \(r_{j,e}=t_e/s_j\) its increments, and \(p_{j,i}\) interior cumulative fractions. In a doubly fixed direction the \(P\) path Gaussians decouple after their endpoints are fixed. The directional factors per path are those of [the separated path formula](SEPARATED_PATH_UV.md); each is a constant-in-angles coefficient times \(ds_j/s_j^2\) plus an angular differential with constant coefficients, times its exponential. The anchored currents are affine angular expressions with an extra \(\overline{A^c-B^c}/s_j\). Combining the exponents produces \(e^{-\rho\sum_j 1/s_j}\) times an exponential affine in the angular coordinates. No centered holomorphic contractions supplement the word.

In a singly rooted direction choose \(A=0\), or keep the constant source phase if its fixed value is nonzero. The source weight at \(B\) may be nonzero. Let \(P_{j,e}\) be the prefix sum of the sources inside path \(j\) before edge \(e\), \(F_j=\sum_e r_{j,e}P_{j,e}\), and \(Z=\lambda_B+\sum_{\mathrm{interior}}\lambda_i\) for that direction. The current on an edge is \(J_{j,e}=Y_j+P_{j,e}\). Vertex balance gives \(\sum_jY_j=-Z\), while every pair of paths has equal total current drop \(s_j(Y_j+F_j)\). Therefore
\[
Y_j=-F_j+\beta_j\left(\sum_kF_k-Z\right),\qquad
\beta_j=\frac{1/s_j}{\sum_k1/s_k}.
\tag{1}
\]
In the fixed-vertex cycle formula choose a constant particular solution \(J^0\) of the vertex constraints and write \(J=J^0+C^T\ell\) using a fixed cycle basis \(C\). The cycle relation \(CtJ=0\) yields
\(-C\,J\,dt=CtC^T\,d\ell\), where the left side means the column of sums \(-\sum_e C_{ie}J_e dt_e\). Its wedge contributes \(\det(CtC^T)\), cancelling the scalar heat factor in this direction. Thus the available forms are the \(d\ell_i\); their coefficients are polynomial in angles and in \(\beta\) and their only scale dependence is through \(d\beta\). The original rooted currents are likewise polynomial in those variables.

These steps keep the convention's incidence and exterior-order signs. Since all angular simplex ratios and all \(\beta_j\) lie between zero and one, derivatives in the original time coordinates have at worst polynomial growth in the reciprocals \(1/s_j\) (the derivative of \(\beta_j\) is bounded by a constant times one such reciprocal). At finite \(L\), \(e^{-\rho\sum_j 1/s_j}\) dominates this growth uniformly near any simultaneous branch collapse. This justifies moving each UV face to \(t_e=0\) by dominated convergence. For a branch of length one, its collapsing face has \(s_j=\varepsilon\) and contributes zero in that limit. Otherwise the surviving face sets one angular fraction to zero on a branch, leaving angular dimension \(N-P-1\), and the top degree therefore needs exactly \(P\) scale differentials.

## 2. Exact radial integration

Set \(x_j=\rho/s_j,\ v=\sum_jx_j,\ \beta_j=x_j/v\). Rooted forms contribute only angular differentials or \(d\beta\)'s. An anchored radial form is a constant multiple of \(dx_j/\rho\), and \(dx_j=\beta_j\,dv+v\,d\beta_j\). Consequently a nonzero top form on a limiting face must use at least one anchored radial row. Among \(r\ge1\) chosen anchored radial rows exactly one supplies \(dv\); the other \(r-1\) supply a factor \(v^{r-1}\). Current words contribute a polynomial in \(v,\beta\) and the angular coordinates, with only nonnegative \(v\)-powers. The scalar exponential of scale is \(e^{-v}\). Thus at \(L=\infty\), in \((v,\beta)\) coordinates the scale coefficient is \(e^{-v}\) times an actual polynomial with nonnegative radial degree. Each term is absolutely integrable, and its radial and angular-scale integrations are the usual factorial and Dirichlet moments. This also proves dominated convergence as \(L\to\infty\). The remaining angular coefficients are polynomial times an exponential affine in the angular coordinates.

At finite \(L\), for each angular point the admissible scale domain is the rectangular quadrant
\[
x_j\ge a_j=\rho\,\max_e r_{j,e}/L.
\]
In original \(x\) coordinates the coefficient is a finite sum of \(e^{-\sum x}x^\alpha/(\sum x)^k\), with integer \(k\), as follows by expanding \(d\beta_j\) rationally. Translate \(x_j=a_j+X_j\), put \(V=\sum X\), and integrate the polynomial in the new simplex fractions \(X_j/V\). This leaves a finite sum of moments of \(e^{-(a_*+V)}V^b/(a_*+V)^k\) with \(a_*=\sum a_j>0\) and nonnegative integer \(b\). Expanding \(V=(a_*+V)-a_*\) reduces these to incomplete gamma functions of integer indices. The angular domain is the product of simplex facets stated above, with the largest fraction on each branch chosen piecewise when needed. This is a scale evaluation at finite \(L\), not a claim that all its remaining angular integrals are elementary.

## 3. Explicit nonzero control at every loop order

Take \(H=2,\ d=1\) and \(P\) paths of length two, each through its own interior vertex. Order the two forward edges of path \(1\), then path \(2\), and so on. In the anchored direction set \(A=1,B=0\) and give each interior vertex source \(1\). In the rooted direction set \(A=0\) and use just the source \(1\) at \(B\). Write \(r_j\) for the first fraction of each path. The anchored factors are \(ds_j/s_j^2-dr_j\), and the rooted first-edge currents are \(Y_j=-\beta_j\). The combined normalizations and reorderings give
\[
-\exp\!\left(P-\sum_jr_j-\sum_j1/s_j\right)
  \bigwedge_{j=1}^P(ds_j/s_j^2-dr_j)
  \wedge d\beta_1\wedge\cdots\wedge d\beta_{P-1}.
\]
For the sign, the anchor's relative-incidence determinant has sign \((-1)^{P(P+1)/2}\), by interleaving the \(P\) interior rows with their \(P\) path rows; the singly rooted incidence determinant has sign \((-1)^{P(P-1)/2}\), by putting the first edge of every path before all second edges and eliminating the path interior rows. The edge-to-direction grouping contributes \((-1)^P\). These three signs cancel, leaving \((-1)^P\) from the anchored \(-J\,dt\) choices and \((-1)^{P-1}\) on replacing the rooted \(dY\)'s by \(d\beta\)'s. Thus the overall sign is \(-1\) as displayed.

On the face of path \(j\), the other \(P-1\) anchored factors must be angular, and the scale density is \(\beta_j\,dv\,d^{P-1}\beta\). The inward lower-face sign relative to the endpoint difference \(r_j=1\) minus \(r_j=0\) is \((-1)^{P(P-1)/2}\). This follows from the volume Jacobian from \((x_1,\ldots,x_P,r_1,\ldots,r_P)\) to the ordered times, of sign \((-1)^{P(P-1)/2}\), and the ordered wedge \(dx_j\wedge d\beta_1\wedge\cdots\wedge d\beta_{P-1}\), with coefficient \((-1)^{P-1}\beta_j/v^{P-1}\) on \(d^P x\). The endpoint difference contributes \(1-e\), and each other angular integral contributes \(e-1\). The scale moment for each face is \(1/P!\). Thus for one mark in either direction on the **first edge of path 1**, the three exact cutoff-removed values are
\[
K=(-1)^{1+P(P-1)/2}\frac{(e-1)^P}{(P-1)!},\qquad
K_{\rm anchored}=-\frac{K}{e-1},\qquad K_{\rm rooted}=-\frac K P.
\]
Indeed the rooted mark is \(-\beta_1\), and weighting by \(\beta_j\) and summing over \(j\) gives the uniform Dirichlet mean \(1/P\). The marked anchored current is \(v\beta_1+r_1-1\). Its scale average after summing over faces is \(1/P\), the endpoint-weighted average of \(r_1-1\) is \(-e/(e-1)\) when path 1 is cut, and its interval average is \(-1/(e-1)\) when another path is cut. Averaging these contributions gives \(-1/(e-1)\). For \(P=2\) the controls agree with the diamond; for \(P=3\) the bare value is \(+(e-1)^3/2\).

## Replay

Run: python -B subject/foundations/defects/check_separated_parallel_uv.py

For \(P=2,3,4,5\) the replay tests the unreduced Gaussian incidence coefficients exactly at rational Schwinger times against the reduced path and cycle forms, with two generic source choices, every missing time, and every required clean-source face orientation. It also checks the moment normalizations independently by beta marginal quadratures. See the separate diamond replay for quadrature along the actual lower faces as \(\varepsilon\downarrow0\).
