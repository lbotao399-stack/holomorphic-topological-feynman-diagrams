# Exact mixed multi-theta contact with arbitrary holomorphic edge-derivative placement

Use the ordered \(H=T=1\) primitive of the preceding notes, one central edge and \(m\ge1\) two-edge paths. Put \(k_0\ge0\) holomorphic derivatives on the central propagator and \(k_{i,1},k_{i,2}\ge0\) on the two propagators of side path \(i\), in their \(y_i,x-y_i\) displacement coordinates. Let \(K_i=k_{i,1}+k_{i,2}\), \(K=k_0+\sum_i K_i\). The signed \(d'\)-sum of the resulting primitive has a heat-rate-independent limit by [the arbitrary-placement convergence theorem](holomorphic_multitheta_arbitrary_placements.md). Its support is complete coincidence, and odd \(m\) gives zero. For even \(m\), it acts only on all-holomorphic jets of degree \(m+K\), and only on those containing a positive degree in each \(z_{y_i}\).

For a Taylor monomial \(z_x^n\prod_i z_{y_i}^{\ell_i}\) with \(n+\sum_i\ell_i=m+K\), \(\ell_i\ge1\), the coefficient is as follows. Sum over \(0\le h_{i,1}\le k_{i,1}\), \(0\le h_{i,2}\le k_{i,2}\), subject to \(r_i=h_{i,1}+h_{i,2}\le\ell_i-1\). Define \(e_i=K_i-r_i\), \(d=k_0+\sum_i e_i\), and
\[
b_i=(-1)^{K_i+h_{i,2}}
 {k_{i,1}\choose h_{i,1}}{k_{i,2}\choose h_{i,2}}
 \frac{h_{i,1}!(\ell_i-h_{i,1}-1)!}{(\ell_i-r_i-1)!}.
\]
Then the desired coefficient is
\[
(-1)^{k_0+1} i^{m+1} 2^{1-m/2}(m-1)!!
\,\pi^{3(m+1)/2}\!
\sum_{\{h_{i,1},h_{i,2}\}}
 d!\,\prod_i \big(b_i\Gamma(e_i+1/2)\big)\,
 \frac{\Gamma(k_0+3/2)}{\Gamma((m+3)/2+d)} .
\]
The sign convention is \(d'\) acting on the entire primitive with holomorphic volume on its left. For \(d'\) acting on the propagator product alone, then wedging the holomorphic volume, multiply by \((-1)^{m+1}\). Edge orders here mean derivatives in the particular oriented displacement, so differentiating with respect to the opposite position coordinate changes the sign for odd derivative order.

## Why a side-first hierarchy eliminates every side heat mark

At fixed central heat time \(a>0\), take all side heat times equal to \(b\downarrow0\). It suffices to show that the pairing of each side heat mark tends to zero. Use \(r=|x|\), \(h=\sqrt b\); if the marked edge is \(x-y_i\), first change the selected displacement to \(y=x-y_i\). In the marked branch the scalar kernel is, up to a constant and sign,
\[
(\partial_z^{j_1}G_b)(y)\,(\partial_z^{j_2}R_b)(x-y)\,J(x,y),
\qquad j_1+j_2=K_i.
\]
The central scalar derivative \(\partial_z^{k_0}R_a\) multiplies this after wedging at \(x\). It has weight \(-k_0\) and is \(O_a(r^{k_0})\) near zero, since \(a\) is fixed. The marked branch on a degree-\(\ell\) test has angular weight at most \(q_i=\ell-1-K_i\), exactly as the full unmarked local jet.

For \(r\ge h\), the marked branch bound is \(C r^{q_i}(h/r)\). On \(|y|\le r/2\) transfer the heat derivatives onto the test and the separated derivative of \(R_b\); none can hit \(J\), whose position numerator is antiholomorphic or real. If \(s\) such derivatives hit the degree-\(\ell\) test, use \(|J|\le C r|y|\), the corresponding heat moment \(h^{\ell-s+1}\), and \(|\partial_z^{K_i-s}R_b|\le C r^{-3-K_i+s}\). This gives \(r^{q_i}(h/r)^{\ell-s+1}\), hence the claimed bound. If \(s>\ell\) for a monomial jet, only bump derivatives survive and they lie away from zero, with exponentially small heat weight. The high Taylor remainder obeys the same bound by sufficiently many neighborhood seminorms. On \(|y|>r/2\) the heat kernel has arbitrarily high power suppression in \(h/r\). Near \(y=x\) transfer derivatives off the separated-from-zero \(R_b\) singularity in the local variable \(x-y\) onto the Gaussian, partition and test; holomorphic transfers do not differentiate the alternating factor, which vanishes linearly at \(y=x\). Thus the product of \(R_b\) and that factor has the integrable bound \(C|x-y|^{-2}\). Scaling by \(r\) gives the same \(r^{q_i}\) prefactor with any desired power of \(h/r\).

For \(r\le h\), the marked degree-\(\ell\) jet instead has \(O(h^{q_i})\) bound by scaling by \(h\), since all its kernels are smooth at scaled heat time one. For unmarked full branch jet expansions in the same region, retain their analytic \(x\)-Taylor terms as before, with \(r^n\le h^n\); their local remainders now have \(O(h^{q_i}(1+|\log h|))\) bounds by splitting at \(|y|=2h\) instead of \(2r\), and using smooth scaled heat time one in the inner region. Their angular weights and those of analytic terms satisfy the previous bounds.

Use the same sufficiently deep joint branch and \(x\)-Taylor expansion as the convergence theorem. In both regions, combine radial orders into \(q\); the angular weight on a potential low-order shell term is at most \(q-k_0\), since all geometric branch factors are now scalar alternating factors. Every term with \(q<k_0\) therefore cancels on each \(x\)-sphere. Remaining terms in \(r\ge h\) are bounded by a fixed integrable \(a\)-dependent function times the extra factor \(h/r\), which tends pointwise to zero for \(r>0\). In the inner ball their pairing is bounded by \(C_a h^{2k_0+3}(1+|\log h|)^p\). Hence each side heat mark vanishes in the iterated side-first limit. In particular, for each test one can choose a diagonal path \(b=b(a)\) with \(b/a\to0\) and vanishing sum of the side contributions, then invoke the already-proved heat-rate independence. The limiting central contribution computed next is the same on any such diagonal path.

The central mark is concentrated on \(x=0\) by its heat factor \(\partial_{z_x}^{k_0}G_a\). If a side site stays separated from zero, its branch factor has an ordinary \(x\)-Taylor expansion starting in degree one with weight at most the degree minus one because of \(J\). The other branch expansions from the convergence theorem and the \(x\)-test jets then imply that every shell term with total order \(q\le k_0\) has negative weight. Their cancellations leave \(O(a^{1/2}(1+|\log a|)^p)\) in the central mark; the tail away from \(x=0\) decays exponentially. This proves full-diagonal support. Scaling all spatial coordinates and all heat times shows that the limit has scalar homogeneity degree \(-(4m+3+K)\) in dimension \(3m+3\), so its support at one point forces derivatives of delta of order \(m+K\). Complex rotation has weight \(-(m+K)\), requiring entirely holomorphic test jets at that degree. The simultaneous reflection of all real \(u\)'s gives parity \((-1)^m\), so odd \(m\) vanishes.

## Gaussian computation and finite beta sum

For an all-holomorphic monomial use a Gaussian test with the specified jet; the separated-tail estimates permit the Gaussian without changing the limiting compact-jet pairing. The Schwinger representation on branch \(i\) uses variables \(s_i,t_i\) and gives multiplier
\[
(-s_i)^{k_{i,1}}(-t_i)^{k_{i,2}}
(\alpha_i\bar z_x+\bar\xi_i)^{k_{i,1}}
((1-\alpha_i)\bar z_x-\bar\xi_i)^{k_{i,2}},
\]
after completing the square \(z_{y_i}=\alpha_i z_x+\xi_i\) conditional on \(x\). Branch Gaussian residuals are independent. The alternating factor contributes only \(-u_x\bar\xi_i\), since its alternative real residual is unpaired. If \(\ell_i=0\) the branch vanishes. Suppose the two derivative polynomials contribute \(h_{i,1},h_{i,2}\) residual complex conjugates. The holomorphic monomial must contribute \(r_i+1\) residuals, and their Gaussian pairing contributes \(\ell_i! (2S_i)^{r_i+1}/(\ell_i-r_i-1)!\), where \(S_i\) is the real scalar residual variance. The other \(\ell_i-r_i-1\) test factors are replaced by \(\alpha_i z_x\).

Rescale the Schwinger variables by \(4a\). At \(a=0\) in the rescaled integrand, put \(p_i=s_it_i/(s_i+t_i)\), \(\alpha_i=t_i/(s_i+t_i)\). Then \(s_i\alpha_i=t_i(1-\alpha_i)=p_i\), \(2S_i=1/(s_i+t_i)\) in rescaled units, and the branch multiplier left after extracting the original single residual pairing is, before auxiliary averaging, proportional to
\[
p_i^{K_i-r_i}\alpha_i^{\ell_i-h_{i,1}-1}(1-\alpha_i)^{h_{i,1}}
\,\bar z_x^{K_i-r_i} z_x^{\ell_i-r_i-1}.
\]
The sign is \((-1)^{K_i+h_{i,2}}\) and the binomial factors are as in \(b_i\). The full auxiliary interval is uniform in \(\alpha_i\) because this is the side-first profile. The beta average is \((\ell_i-h_{i,1}-1)!h_{i,1}!/\ell_i!\), giving exactly \(b_i\).

After adding the heat derivative, the central complex moment is \(d!(2V_x)^d\) because the number of conjugate coordinates is \(k_0+\sum_i(K_i-r_i)=d\), equal to the number of holomorphic coordinates by the total test degree. The real Gaussian moment is \((m-1)!! V_x^{m/2}\). The conductance integral is
\[
\int_{(0,\infty)^m}\frac{\prod_i p_i^{e_i-1/2}\,dp_i}{(1+\sum_i p_i)^{(m+3)/2+d}}
=
\frac{\prod_i\Gamma(e_i+1/2)\,\Gamma(k_0+3/2)}{\Gamma((m+3)/2+d)}.
\]
Termwise dominated convergence in the finite Wick expansion is valid: \(\alpha_i\in[0,1]\); at rescaled finite \(A=4a\) one has \(s_i\alpha_i\le p_i\), \(t_i(1-\alpha_i)\le p_i+A\), and \(2S_i s_i,2S_i t_i\le1\) in rescaled units. The rescaled Schur factor is at least \(1+\sum_i p_i\). Thus the remaining factors from each term are dominated by \((1+\sum_i p_i)^{\sum_i e_i}\) divided by \((1+\sum_i p_i)^d\), on top of the usual integrable bare majorant, for \(A\le1\). Combining the orientation, heat factor, Gaussian volume and residual powers gives the common prefactor stated above. The case \(K_i=0\) for all sides reduces to the independently replayed exact fixed-central formula.

As another analytic cross-check, for one derivative on the first or second edge of a fixed side path, the relative coefficient to the bare all-side first-jet coefficient is \(-1/(m+3)\) for all the eligible degree-\(m+1\) monomials, plus \(-1\) or \(+1\), respectively, on the repeated jet at that side site. Their difference is exactly the derivative in that side coordinate of the bare contact. Summing all second-edge derivatives plus the central derivative likewise equals the derivative in the central coordinate of the bare contact. These are direct coordinate chain-rule tests on two nontrivial combinations.

## Reproduction and arithmetic scope

Run `python -B subject/foundations/bv/marked/verify_holomorphic_multitheta_arbitrary_placement_exact.py` to replay the 1,275 exact chain-rule identities and 21 fixed-central checks. The [independent equal-cut comparison](independent_equal_cut_single_side_derivative.md) evaluates a different side-decorated example by separately integrating its five marks. The factorial and half-integer Gamma expressions here give rational numbers after dividing out \(i^{m+1}\pi^{2m+3/2}\) at even m: this family generates no new zeta values in these local coefficients. It does not characterize unmarked graph periods or physical BV sums.
