# Canonical mixed K5: keep the modulus in the first elliptic remainder

This is a narrow, separately versioned refinement of
`ht_mixed_K5_undamped_elliptic_split_three_checked_complete_proof_20261221.md`.
It has the same canonical Schwinger label 2244343341, exact physical normalization, compact radial/azimuth grid, three-spare partition, and independently enclosed full rim. Earlier proof and replay files are unchanged.

Let \(\mu_\ell=\int_0^1v^{2\ell}\sqrt{1-v^2}\,dv\), \(a=\pi/4\), \(N=e^{-2h_{xy}}\), and \(m=e^{-2h_{yu}}\). The tangent bound on the modulus root and the increasing ratios \(\mu_{\ell+1}/\mu_\ell=(2\ell+1)/(2\ell+4)\) imply
\[
J(m,n)\le a(1-m/8)+n(1-m/4)c(N),
\qquad c(N)=a/(1+\sqrt{1-N})^2 .
\]
Indeed the \(\ell=0\) term has ratio \(1/4\); every term \(\ell\ge1\) has ratio at least \(1/2\), and \(n\le N\) bounds the residual positive series after taking out one \(n\). This proof also applies at \(N=1\) by monotone convergence and endpoint integrability.

Write the correction's original spare factors as \(f(x,u)g(y,u)\). Its new modulus factor \(1-m/4\) depends only on the second and spare sites, so the same Hölder exponents \(3/2,3\) apply to \(f,\ g(1-m/4)\). The sole source edit is to multiply each regular local y-correction supplier cell by an upward-rounded cube of \(1-e_{\rm lo}^2/4\), where \(e_{\rm lo}\le e^{-h_{yu}}\) is the already audited directed geometry bound. Concretely the lower enclosure of \(e_{\rm lo}^2/4\) uses two downward rounded products/divisions; subtraction and all cube products round up. Clamping the upper factor at one is valid because \(m\ge0\).

Every analytic tail still bounds the original normalized integrand; it is not tightened by this correction under a table miss. Static invariant: each last/unbounded or \(R_{\rm lo}\le0\) Fermi head initializes all four supplier bounds to the full positive spare-stratum mass \(M_s\) before continuing, regardless of computed local penalty. The omitted spare-theta/psi endpoint contributions start with the unchanged unconditional positive mass bounds. Outside certified Fermi table range, no improved bound enters the min; the original signed-side supremum remains. The original whole-table finite-positive guard remains before contractions. Thus selective local modulus weighting never makes a previously out-of-grid or unassigned cell vanish.

### Reproducibility

New compact source: `ht_mixed_K5_undamped_elliptic_split_mquarter_three_checked_replay_20261221.cpp`
SHA-256 `e78fe03f15cf5530d6f8d184a5b29d1e5569e6cb738d4774c706bde0648a9f2f`.
Compile with `g++ -O3 -std=c++17 -fno-fast-math`.
The previous corrected three-strata rim source and numbers apply unchanged.

### Untested closed optional refinement

When only one positive scalar tail is desired, apply Jensen to the full semicircle-tail law instead of applying the tangent termwise. Put
\[
C_j(N)=\int_0^1\frac{v^{2j+2}\sqrt{1-v^2}}{1-Nv^2}\,dv,\quad
R(N)=C_1(N)/C_0(N)=\frac{3+\sqrt{1-N}}{4(1+\sqrt{1-N})}.
\]
Then
\[
J(m,n)\le a\sqrt{1-m/4}+n C_0(N)\sqrt{1-m R(N)} .
\]
To justify \(n\to N\) within the square-root factor and \(C_0\) jointly, write their product as \(\sqrt{C_0(N)(C_0(N)-m C_1(N))}\): both positive integrals increase in \(N\) for fixed \(m\in[0,1]\). But replacing \(n\to N\) only inside \(R\), while retaining \(C_0(n)\), would be wrong. No numerical claim for this optional variant.


## Directed output and actual complete-domain bracket

The compact replay returned EXIT0 after 139.189 seconds (single core).
Main compact upper 1.3828364691589 is byte-identical to the prior replay.
Correction compact upper now 0.0442255543472296 (old 0.0469298508317913).
Compact total printed 1.42706202350613; an outward decimal ceiling
accounting for format rounding is 1.42706202350615. Its main CRT row sums
remain (554486,1534306), (648399,1694191), (444059,1314869).
Correction row sums are (283152,769038), (213638,788028), (293555,910077).

With unchanged independently directed sharper rim, padded upward
to 0.00689945170630, and analytic base ceiling 18.75209428870560,
the exact sum of rational decimal ceilings is 20.18605576391805.
Thus the **complete undamped physical P+Q < 20.186055763919**.
The earlier independent complete lower is 19.7809533505263; the
same-grid prior upper 20.188760060403 is improved by 0.002704296484.
Use this as an enclosure, not as the actual complete period value.

