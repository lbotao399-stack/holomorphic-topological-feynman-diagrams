# Upper power counting closes the positive-anchor joint limit at generic junction frequencies

Use the all-D, nine-edge nonparallel rank-four graph and fixed hol data of TOTAL_COLLAPSE_AND_NONPARALLEL_RANK4_PERIOD.md, with arbitrary fixed \(A>0\) and two real junction cosines p,q (ears unsourced). We prove:
1. For any \((p,q)\ne(0,0)\), the **upper** chain tends to zero jointly, with cutoff-uniform bound \(O((1+\sqrt L\max(|p|,|q|))^{-1/9})\).
2. For \(pq(p-q)(p+q)\ne0\), combine this with POSITIVE_ANCHOR_NONPARALLEL_WARD_BULK_LIMIT.md: the full lower chain has a jointly removed value, exactly minus that convergent Ward bulk in the declared Stokes orientation. This is a full-integral representation, **not** the sum of the separated corner periods, and is not a closed scalar evaluation of generic p,q.
3. At literal \(p=q=0\), the full positive-height lower chain has the exact joint limit \(-16\pi^2/9\), and explicit tail \(O((A/\sqrt L)^{1/9}+\sqrt{\varepsilon/L}[1+\log^7(L/\varepsilon)])\) for large L. This zero-mode result uses closedness, not an unproved continuity in frequencies.

The [resonance and continuity sequel](NONPARALLEL_RANK4_RESONANCES_AND_ORIGIN_CONTINUITY.md) now treats the remaining nonzero resonant cases in the bulk; the upper-flux estimate here already includes them.

## Strict proper subgraph counting on the upper face

An upper sector has a fixed largest edge time; write that time as one after extracting L, and use ordered times \(0<t_1<\cdots<t_9=1\). Treat ties as null sets. The rescaled real anchor is \(A'=A/\sqrt L\), and the momenta are \((p\sqrt L,q\sqrt L)\). Define \(r_k=\sqrt{t_k/t_{k+1}}\), \(1\le k\le8\). Then \(d\log t_1\cdots d\log t_8\) is \(2^8\prod_k dr_k/r_k\) up to ordering sign. For a proper prefix \(S_k\) of k smallest edges, let \(c_H(S_k)=k-\operatorname{rank}G_{S_k}\), \(c_R(S_k)=k-\operatorname{rank}G_{S_k}^\sigma\), in the ordinary/real signed integrated incidence. Always \(c_R\le c_H\) because a maximal forest of the ordinary subgraph has linearly independent signed rows after grounding the one anchor. Exact edge-subset enumeration on this graph gives maximum \(c_H\) at sizes \(1,\ldots,8\) equal to \(0,0,1,1,2,2,3,3\). Thus every proper prefix satisfies
\[
k-c_H(S_k)-c_R(S_k)\ge1 .
\]

Expand the normalized form at positive times in the log-time slots. In a nonzero term let \(I\) be the four real time rows and \(J\) the four hol time rows. They are disjoint and fill the eight varying time slots. The real spatial rows are the complement of I in **all nine edges**, hence a signed-incidence basis when its determinant is nonzero. The hol log-time coefficient is bounded by
\[
C\,\frac{|\det C_J|\prod_{j\in J}t_j}{\det(CTC^\mathsf{T})}.
\]
Here the source-only hol currents are bounded independently of times (for real data orient physical currents along descending potential; flow along each edge is at most the sum of the fixed positive supply by the acyclic cut argument). Cauchy–Binet lower bounds the denominator by the time product for the greedily largest-time independent cycle columns. Such a column basis has exactly \(c_H(S_k)\) columns in each low prefix: the complement column rank is \(4-c_H(S_k)\). Every nonzero hol minor has at least this many prefix columns. Thus this bound contributes ratio factors
\[
\prod_{k=1}^{8}r_k^{\,2(|J\cap S_k|-c_H(S_k))}.
\]

For the real time coefficient, \(P_t(z)=e^{-z^2/t}d(z/\sqrt t)\) supplies a factor bounded by \(C|z|/\sqrt t\) in each log-time slot and \(t^{-1/2}\) on spatial rows, times the Gaussian. Absorb all real time factors into a weakened Gaussian and integrate the entire spatial polynomial envelope. Completing the square gives a constant times \(1/\sqrt{\det(G^\sigma{}^\mathsf{T}T^{-1}G^\sigma)}\), uniformly in the affine anchor (the minimum action is nonnegative). Thus its real absolute spatial integral is bounded by
\[
C\,\frac{\prod_{e\in B_0}\sqrt{t_e}}{\prod_{e\notin I}\sqrt{t_e}},
\]
where \(B_0\) is the greedy smallest-time signed spatial basis, using Cauchy–Binet on this determinant. The rank on each prefix gives \(|B_0\cap S_k|=k-c_R(S_k)\). This contributes \(\prod r_k^{|I\cap S_k|-c_R(S_k)}\), with nonnegative exponents since actual spatial rows are independent. The same estimate applies with the phases replaced by modulus one and all local BC signs replaced by absolute weights. It uses original nine-edge incidence, so upper faces inside unsourced ears require no special convolution or midpoint assumption.

For every low prefix \(|I\cap S_k|+|J\cap S_k|=k\), since the fixed upper edge is last and omitted. Their combined exponent is at least \(k-c_H(S_k)-c_R(S_k)\ge1\) (the remaining \(|J\cap S_k|-c_H(S_k)\) is nonnegative). After the log measure the combined absolute time integrand is therefore bounded by a constant times Lebesgue measure on the unit ratio cube, uniformly in the rescaled anchor, Fourier phases, and lower cutoff. This strict-prefix argument is an upper-volume fact: for a lower face a minimum edge is omitted instead, and the same exponent loses one power on every prefix. Thus one must not directly apply this upper domination to decompose the lower time corners.

## Upper oscillation and rate

At fixed positive projective shape the spatial coefficients are Gaussian polynomials with continuous L1 dependence on \(A'\). Fourier wavenumbers \((p\sqrt L,q\sqrt L)\) tend to infinity whenever the actual wave vector is nonzero; Riemann–Lebesgue at fixed shape and the above ratio domination already give complete upper removal. For the quantitative estimate delete the region where some \(r_k<\delta\): the uniform cube density bounds its mass by \(O(\delta)\). On the remaining shape, \(t_{\min}\ge\delta^{16}\). A derivative on a real Gaussian spatial coefficient (not on the phase) is bounded by the same weakened Gaussian estimate with factor \(C t_{\min}^{-1/2}\): every derivative of a heat residual in this representation costs at most \(C/\sqrt t\), whether it hits the Gaussian or a normalized time polynomial. Integrate by parts once against the larger of the two junction frequencies while keeping all other phase factors. This costs \(C(\sqrt L\max(|p|,|q|))^{-1}\delta^{-8}\). Choose \(\delta=(\sqrt L\max(|p|,|q|))^{-1/9}\) if this wavenumber is large, otherwise use the uniform bound cube. The indicated upper rate follows with no dependence on the lower cutoff. The finite-box Gaussian justifies the spatial integration by parts.

Finite-box Stokes uses the closed surrogate scaled by \(2^4\) after real pushforward, and \(H=d\ell_1\wedge\cdots\wedge d\ell_4\) is closed. Thus the combined inward lower chain equals the outward upper chain minus the oriented Ward bulk. The already proven generic positive-height bulk limit therefore concludes actual joint removal for those nonzero generic momenta. No regrouping of nested-sector contributions is assumed.

## Literal zero frequencies at positive height

At \(p=q=0\) the real spatial pushforward is closed, hence the finite lower chain equals the upper chain. After scaling by L, the upper real height \(A'=A/\sqrt L\) tends to zero. On shapes with all ratios \(\ge\delta\), variation in \(A'\) has the same bound \(C A'\delta^{-8}\) as one residual derivative above; missing small-ratio shape mass is \(O(\delta)\). Taking \(\delta=(A')^{1/9}\) gives the uniform height comparison. The remaining omitted lower cutoff part in the upper shape is \(\{\prod r_k<\sqrt{\varepsilon/L}\}\), with the exact Gamma-tail volume bound used in the homogeneous-period note. At A'=0 and zero waves the upper value in the joint limit equals the oriented projective period \(-16\pi^2/9\). This proves the signed full positive-height value at literal zero frequencies with the stated estimate.

For perspective, at p=q=0 the previously *separated* periods from total collapse, the three nonzero five-edge corners and singleton c happen to add algebraically to \(-16\pi^2/9\), while the separated b,e and the first five-edge corner are zero. This arithmetic check is consistent with the actual full value proved here via Stokes and upper domination, but it is **not** a proof of an oriented sector decomposition, nor does it establish individual cancellations of the six ear-segment singleton models in the complete joint cutoff.
