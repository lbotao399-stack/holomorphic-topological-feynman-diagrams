# Ear-decomposable pure-holomorphic deficit-one scalar amplitudes

This is a general positive-sector criterion and exact projective formula, plus a new finite three-loop census. It is an extension of the K2,4 and cross-path examples, not a claim to have evaluated all possible graph topologies or normalized periods.

Let a graph have two fixed terminals \(x,0\) at nonzero complex separation \(z\in\mathbb C^2\), and \(m\ge1\) internal vertices \(v_1,\dots,v_m\). In the bare type \((2,0)\) scalar position projection assume the graph is the union of the \(m\) directed two-edge blocks \(a_j\to v_j\to b_j\), where \(a_j,b_j\) are distinct earlier vertices (either fixed or earlier \(v_i\)). Use time order by block and complex-component grouped fibre order by \(v_j\). Write \([V,W]=V_1W_2-V_2W_1\), \(R^2=z\cdot\bar z>0\), and \(c_e>0\) for the \(2m\) inverse widths. Let \(\mathcal L\) be the internal grounded Laplacian, \(D=\det\mathcal L\), and \(F\) the spanning-tree polynomial of the full graph, so the effective conductance is \(F/D\). Set \(G=\operatorname{adj}\mathcal L\) and let \(s\) be the vector of conductances from \(x\) to internal vertices. The harmonic coefficients \(p\) are \(p_x=1,p_0=0,p_{\rm int}=\mathcal L^{-1}s\), and \(u:=\mathcal L^{-1}\lambda\) is the antiholomorphic mean shift for independent internal sources \(\lambda\) (put zero shifts at the terminals).

At fixed inverse widths, after the Gaussian the \(j\)-th angular factor is
\[
[(p_{a_j}-p_{b_j})\bar z+u_{a_j}-u_{b_j},
(p_{v_j}-p_{b_j})\bar z+u_{v_j}-u_{b_j}].
\]
Indeed, restoring the vertex paired complex-component order initially, the full time-first angular matrix is block lower triangular. Its two-row diagonal block at \(v_j\) gives the same two-vector bracket as the single length-two path. With the fixed time-first convention, replacing fibre order by component-grouped order multiplies the product by \((-1)^{\binom m2}\).

For each ear, let \(P,Q\) be row vectors encoding the internal differences \(a_j-b_j,v_j-b_j\), and \(\delta_P,\delta_Q\) the corresponding differences on the coefficient of \(x\). If \(H_{ab}\) is \(D\) times the minor on columns \(a,b\) of the two rows \(P\mathcal L^{-1},Q\mathcal L^{-1}\), the two angular numerators over \(D\) are
\[
B_j=\sum_i(\delta_P QG-\delta_Q PG)_i[\bar z,\lambda_i]
       +\sum_{a<b}H_{ab}(s_a[\bar z,\lambda_b]-s_b[\bar z,\lambda_a]),
\quad
C_j=\sum_{a<b}H_{ab}[\lambda_a,\lambda_b].
\]
Jacobi complementary minors express each \(H_{ab}\) as a signed combination of minors of \(\mathcal L\) of size \(m-2\); in particular \(B_j,C_j\) are polynomials homogeneous in the inverse widths of degrees \(m-1,m-2\) respectively (identically zero polynomials may be omitted). The first ear has both ends fixed, so \(C_1=0\) and there is no term with all factors quadratic.

In sector projective coordinates choose the maximal inverse width, set it to one, and integrate all other inverse widths over the positive unit cube, summing over the \(2m\) choices of the maximal width. The amplitude is
\[
(-1)^{\binom m2}\sum_{S\subseteq \{1,\dots,m\}}
  \frac{\Gamma(m-|S|)}{R^{2(m-|S|)}}\int_{\text{sectors}}
  e^{z\cdot(p\cdot\lambda)}
  \frac{(\prod_e c_e)(\prod_{j\notin S}B_j)(\prod_{j\in S}C_j)}
       {D^{2+|S|}F^{m-|S|}},
\]
where identically zero terms are omitted, including \(S=\{1,\dots,m\}\). Quadratic terms reduce the radial power by one each; the factor \(D^{-2}\) is the complex Gaussian. This formula is an equality at the Gaussian-first level whenever the indicated compact integrals converge absolutely. No momentum or local cutoff limit is taken here.

For a polynomial \(P\), use \(\mathrm{val}_J(P)\) equal to the minimum degree in the variables in \(J\) among all its source coefficients, discarding zero coefficients. A sufficient convergence/entirety condition is that for all proper nonempty edge subsets \(J\) and every nonzero numerator choice \(S\),
\[
2|J|+\sum_{j\notin S}\mathrm{val}_{J}(B_j)+\sum_{j\in S}\mathrm{val}_{J}(C_j)
  -(2+|S|)\mathrm{val}_{J}(D)-(m-|S|)\mathrm{val}_{J}(F)>0.
\]
The factor \(2|J|\) includes the direct-edge raw \(\prod_e c_e\) as well as the projective edge measure. To prove the criterion, order the inverse edge widths and use successive ratios. Greedy spanning trees in the full graph and in the graph with terminals identified attain the minimum exponents simultaneously along all nested tails for \(F\) and \(D\), respectively; the numerator is bounded by the monomial with each tail's minimum exponent. Thus the inequality is a direct product-integrability sufficient condition in every sector, and the bounded harmonic voltages yield uniformity on compact source sets. This does not assert it is necessary or that it holds for all orders. No generic nonvanishing after integration is asserted.

## Exhaustive three-loop finite certificate

For simple connected six-vertex, eight-edge graphs: **22 topologies, 191 unordered terminal-pair orbits, 124 elementary local zeros** (adjacent fixed pair or internal leaf), **67 candidates**. Of those, **43** admit the stated two-edge ear order. For each of the 43, the displayed all-source convergence condition passes, with minimum integer margin **1** over every nonzero term and every proper nonempty edge subset. Of the other 24 candidates, nine vanish by [the pinned rigidity test](PINNED_RIGIDITY.md) and 15 are outside this particular ear certificate. The latter are not asserted divergent or zero. Some evaluated compact amplitudes may vanish by cancellations; the claim is the compact formula and its convergence, not 43 nonzero periods.

Enumeration details: lexicographically minimize edge-bitmasks under all \(6!\) vertex permutations, then take unordered terminal pair representatives under each graph automorphism group. Reverse degree-two elimination discovers precisely this ear class here: in any such ordering a degree-two internal node has no younger neighbor and can be moved to the final step; therefore any available internal degree-two node can be deleted at each iteration. The two terminals may not be removed. Polynomial operations are exact integers with exponents encoded in radix 8; the relevant polynomial total degrees never exceed 5. In the graph-level certificate use the union of supports of distinct bracket coefficients (no cancellation between independent source monomials is needed for an upper bound).

## Replay

Run `node subject/foundations/nonlaman/check_ear_criteria.js` for the exact support enumeration. Run `node subject/foundations/nonlaman/check_ear_orientation.js` for 688 independent checks against the original eight-row angular determinant and Cramer substitutions at unrestricted source data. Those 688 values are held-time controls, not integrated nonvanishing witnesses.
