# Integrated response of sourced composite networks

A connected subnetwork can be eliminated before evaluating a bulk kernel, with its interior sources and every original current insertion retained. At zero external topological momentum the surviving Gaussian pairs have two contributions, propagation through the terminals and a conditional covariance within each subnetwork. On the four-loop $K_{3,3}$ both local contractions can contribute simultaneously. Integrating the complete response reproduces the bare polynomial and all nine first-current polynomials in the five independent sources. [Complete calculation](integrated.json)

## Sources and Gaussian pairs

Ground one retained terminal. Let $B$ be the original edge-by-vertex incidence matrix with the ground column removed, and $g$ the diagonal matrix of conductances $1/t_e$ for the original positive resistances $t_e$. Partition its columns into interior and retained vertices, denoted by $I$ and $R$. In $L=B^{\mathsf T}gB$ use the same block order. The interior voltage for injected sources $\lambda_I$ and retained voltage $\phi_R$ satisfies
$$
\phi_I=L_{II}^{-1}\lambda_I+h\phi_R,\qquad h=-L_{II}^{-1}L_{IR}.
$$
Substitution in the retained equation and in the original edge currents gives
$$
\begin{aligned}
L_r&=L_{RR}+L_{RI}h,&
L_r\phi_R&=\lambda_R+h^{\mathsf T}\lambda_I,\\
y&=gB_I L_{II}^{-1}\lambda_I+g(B_R+B_Ih)\phi_R,&
\det L&=\det L_{II}\det L_r .
\end{aligned}
$$
The block $L_{II}$ is positive definite since each interior component reaches a terminal. If separate subnetworks meet only at retained vertices, their interior blocks form a direct sum. Add their contributions to $L_r$ and $h^{\mathsf T}\lambda_I$, include the direct terminal edges, and solve the one retained equation. The same calculation applies independently to every holomorphic component of $\lambda$.

In the repository's Gaussian convention the edge covariance is $\tfrac12gBL^{-1}B^{\mathsf T}g$. Completing the square in the interior variables gives
$$
gBL^{-1}B^{\mathsf T}g
=g(B_R+B_Ih)L_r^{-1}(B_R+B_Ih)^{\mathsf T}g
 +gB_I L_{II}^{-1}B_I^{\mathsf T}g .
$$
The last term is supported on pairs of edges of the same subnetwork. Insert these two terms into every original Wick pairing, including the factor $1/2$ per pair, and retain the permutation sign of the original edge differentials. This proves the composition law for each finite word of original holomorphic currents. For one topological direction an odd loop number gives an odd centered Gaussian moment. For two or more topological directions the square of the positive-loop topological form vanishes. [Original form and normalization](../../../code/htk/CONVENTIONS.md) · [Exterior-square identity](../topological/REPORT.md#3-rho_nwedgerho_n0-nge1)

## Integrating local resistances

Fix any positive exterior resistances, including the projective scale. [NetworkFibre](network_fibre.py) selects the remaining resistances and computes the integral of the original scalar density $D(t)$ times the requested currents against their ordinary resistance differentials. On the slice $t_\ell=c$, the pullback of the Euler volume contributes the factor $(-1)^\ell c$ in zero-based original edge order. For the positive scalar measure at unit scale the code integrates $D$ directly. This is an integral at fixed exterior resistances. The terminal response can vary throughout the integration.

Write $U=(\prod_e t_e)\det L$ and $F=(\prod_e t_e)\det L_{II}$. The matrix-tree theorem expresses $U$ and $F$ as complement polynomials of spanning trees and rooted forests, respectively. The forest is a spanning tree after the terminals have been identified. The numerators $Uy_e$ are also multiaffine by the tree-current formula. For distinct original edges $e,f$, the cofactor in the off-diagonal covariance has a forest expansion with $e,f$ absent. Indeed inserting either of their incidence rows in that cofactor repeats a row in one of the two determinants of Cauchy–Binet. The two explicit conductance factors therefore occur at most once. The same argument on the interior columns applies to the local covariance. After multiplication by $U$ or $F$ these off-diagonal entries are multiaffine in the resistances. Exterior products use distinct edges. Values at $t_e=1,2$ for each local edge consequently determine every required polynomial.

For the sector integral, sort the local resistances with the fixed scale $1$. Use successive ratios between adjacent resistances on each side of $1$, inverting the ratios above $1$ so every coordinate belongs to $(0,1)$. A greedy tree minimizes every prefix omitted-edge count simultaneously, with the fixed edges tied. This supplies one monomial attaining all coordinate minima of $U$ on that sector. The wired graph gives the same assertion for $F$. After removing that monomial, each denominator lies between its positive constant coefficient and the sum of its coefficients. Squaring each ratio variable makes all half-integer powers integral. The sector test checks every monomial of the collected numerator for integrability on each face. Higher intersections are then integrable by the product bound.

For a residual denominator $V$ of power $q$, choose a positive rational square $M$ with $|1-V/M|\le r<1$. The binomial expansion of $V^{-q}$ is uniformly convergent on the closed cube. For several factors take the largest $r$ and let $p$ be the ceiling of the sum of their powers. Through total series order $k$, an absolute tail bound, before multiplication by the integrated absolute numerator majorant and the constant scales, is
$$
r^{k+1}\sum_{\substack{0\le j<p\\\mathrm{binomial\ tail}}}
\binom{k+j}{j}(1-r)^{j-p}.
$$
It follows by summing the tail of $(1-r)^{-p}$ after order $k$. Every term is an exact product of monomial integrals. The same bound applies separately to any integrable selected contact order. Combining all contact orders before the face test also permits cancellations in the numerator. [Sector integral](partial_integral.py)

For one or two unfixed resistances the complete denominator is a single power of the original $U$. Writing $x$ for the first resistance gives $U=A+Bx$ with $A,B>0$ at interior values of the other resistance. For a numerator power $0\le j<q-1$ the result is
$$
\int_0^\infty \frac{x^j\,dx}{(A+Bx)^q}
=\frac{j!\,\Gamma(q-j-1)}{\Gamma(q)}
  \frac{A^{j+1-q}}{B^{j+1}} .
$$
Here $\Gamma$ is the Euler gamma function. With a second resistance $y$, both $A,B$ are affine in $y$. At half-integer $q$ substitute $s=\sqrt{A(y)}$ when $A$ is nonconstant. The remaining integrand is rational and its primitive is checked by differentiation before evaluation at the endpoints. [Exact one- and two-resistance integrator](two_resistances.py)

## Integrated controls

* For two sourced stars on the same three terminals, integrating one resistance from each star gives the bare value
$$
-\frac{418}{1575}+\frac{264}{625}\log\frac{49}{24}.
$$
* For $K_{3,3}$ eliminate vertices $0,1,3$ and take the five independent sources $(1,2,0,3,0)$. Set all resistances to one except the second, denoted by $x$. Then $U=36x+45$ and $F=13x+8$. The terms with zero, one, and two conditional contractions all have nonzero integrals. Their logarithms cancel exactly. The full bare integral is $17\sqrt5/1822500$ and inserting the first edge current gives its negative. [Individual primitives](fibres.json)
* Integrating the second and fifth $K_{3,3}$ resistances gives the bare value
$$
-\frac{89\sqrt{21}}{105840}
+\frac{13\sqrt3}{4860}\left(\frac{\pi}{2}-\arctan\frac{\sqrt7}{3}\right).
$$
Both orders of integration give identical values for the bare, first and second moments on both graphs. Each integrand agrees coefficient by coefficient with the full original-graph polynomial, and each value lies in the independently integrated sector enclosure. [Edges, sources and six integrals](network_integrals.json)
* Full positive projective integration of $K_{3,3}$ uses 403 strictly convergent scalar orbits. Of 1,204 original source slots, the vertex equations and graph symmetries leave five independent coefficients. Three assignments determine them and two additional assignments check all ten outputs each. All five assignments were integrated through the sourced Schur response. The bare polynomial vanishes, while all nine first-current polynomials have nonzero coefficients. A nonzero partial bare integral is consistent with the full projective cancellation. [Fifty integrated outputs](integrated.json)

From the repository root, with Python, python-flint, NetworkX, NumPy and SymPy, run

~~~sh
python3 explore/circuit-general/composite-topological-response/checks.py
python3 explore/circuit-general/composite-topological-response/fibre_checks.py
python3 explore/circuit-general/composite-topological-response/network_checks.py
~~~
