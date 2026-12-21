# Gram-free Schwinger reduction for arbitrary fixed distance numerator

This is a structural reduction, not a census or an all-q21 arithmetic theorem. At a fixed configuration of three distinct terminals p_1,p_2,p_3 in Euclidean odd dimension N=2q, consider two independent star integrations with positive terminal powers β_i and γ_i, and one distance numerator |Z−W|^(2h), integer h≥0. Normalize each position measure by π^(-q). Use `Star_Q(σ)` for the ordinary three-leg position integral in dimension 2Q, with the same terminal distances and that same per-dimension normalization; the terminals are embedded isometrically in the larger ambient space when Q>q. There are no appended external Gaussian factors.

If this fixed-terminal moment is finite, local power counting with the other site in a compact region away from all terminals forces β_i,γ_i<q. Similarly take W bounded away from all terminals and Z large, where its numerator grows like |Z|^(2h) independently of direction. This forces B=Σβ−q>h, C=Σγ−q>h. Interchange the sites for the second inequality. Retain these strict hypotheses throughout: they would fail for some separately regulated contributions, for which the conclusion cannot be applied without further analysis.

## One exact Gaussian identity

Write the six Schwinger times as A s_i and B_0 t_i, with s,t in the probability simplex and A,B_0>0. Let z_s=Σ_i s_i p_i, z_t=Σ_i t_i p_i, M=|z_s−z_t|², and Q_s=Σ_(i<j) s_i s_j |p_i−p_j|², with Q_t similarly. Completing squares gives the normalizing factors A^(-q) exp(−A Q_s) and B_0^(-q)exp(−B_0 Q_t); conditional on the times, the difference of the two moving sites is Gaussian with mean z_s−z_t and covariance λ I/2, λ=A^(-1)+B_0^(-1). Consequently its moment generating series is (1−λ u)^(-q) exp(Mu/(1−λ u)). Comparing the u^h coefficient gives
$$
E|Z-W|^{2h}=sum_{j=0}^{h}inom hj(q+h-j)_j,lambda^j M^{h-j}.
$$
All summands are nonnegative for positive times. This Gaussian-angular relation has no terminal Gram denominator. It is different from the relative angular average at fixed distances: joint Gaussian averaging has already integrated the site radii conditioned on Schwinger data. The independent replay compares this finite series with the exact Cartesian-component expansion in dimensions 3, 5 and 21, through h=8, including the quartic and dimension-shift coefficients.

## Positive barycentric formula and even dimension shifts

Expand λ^j=∑_(r=0)^j binom(j,r) A^(−r) B_0^(−j+r) and integrate both radial scales. Divide by the original Γ(β_i)Γ(γ_i) Schwinger factors. The term (j,r) has Gamma factors Γ(B−r)Γ(C−j+r) and the double simplex kernel
$$
s^{eta-1}t^{gamma-1} M^{h-j},Q_s^{-B+r},Q_t^{-C+j-r},
$$
with coefficient binom(h,j) binom(j,r) (q+h−j)_j. Each is positive and convergent by the strict assumptions and Tonelli. Using Σ(s_i−t_i)=0, expand
$$
M=-sum_{i<j}(s_i-t_i)(s_j-t_j)|p_i-p_j|^2 .
$$
Every surviving monomial has a terminal-side polynomial factor and independent s^ℓ and t^k factors. To recover a standard first star use β′=β+ℓ, q′=q+r+|ℓ|; the Feynman-simplex exponent Σβ′−q′ is exactly B−r. Similarly γ′=γ+k and q″=q+j−r+|k|. The coefficient multiplier is precisely
$$
prod_irac{Gamma(eta_i+ell_i)}{Gamma(eta_i)}rac{Gamma(gamma_i+k_i)}{Gamma(gamma_i)}
=prod_i(eta_i)_{ell_i}(gamma_i)_{k_i}.
$$
There is no hidden π-factor because each star uses its own π^(-Q) position normalization. The inequalities β′_i<q′, Σβ′>q′ (and their counterparts) hold term by term. Both Q shifts are nonnegative integers, so odd ambient dimension and the common all-integer/all-half-integer weight parities of each star are preserved. The integration at this point is therefore expressible as an exact finite sum of products of ordinary positive three-point star functions in shifted odd dimensions, with polynomial terminal-side factors. For h=0 the formula reduces to the product of the two original normalized stars.

## Why the signed monomial expansion is globally safe at the star level

It is not sufficient to say a finite polynomial expansion can be integrated termwise when terminal shapes subsequently approach boundaries. Here it can be justified under the same strict convergence that gives finite total positive original scalar (with its positive external scalar shape measure). The coefficientwise absolute majorant of the displayed M polynomial is at most
$$
S=sum_{i<j}(s_i+t_i)(s_j+t_j)|p_i-p_j|^2
=M+2Q_s+2Q_t.
$$
Indeed Q_s+Q_t are the same-probability pair contributions and the two cross-probability contributions sum to E|P_s−P_t|²=M+Q_s+Q_t for two independent terminal choices. Expand S^(h−j) in its three positive summands. A term with Q_s^a Q_t^b, a+b≤h−j, can be absorbed into further inverse-radial powers using, e.g.,
$$
Gamma(B-r)Q_s^{-B+r+a}
=rac{Gamma(B-r)}{Gamma(B-r-a)},Gamma(B-r-a)Q_s^{-B+r+a}.
$$
The Gamma ratio is finite because r+a≤h. The resulting kernel is exactly of the same type as the original positive moment contribution at j'=j+a+b and r'=r+a, and has the corresponding lower mean exponent. Match the remaining constants by a finite positive factor depending only on h,β,γ,q. Thus the sum of the absolute values of all monomials of the signed side-polynomial expansion is bounded, *after radial integration*, by a constant times a finite sum of the original nonnegative moment contributions. Tonelli and the assumed strict global convergence make each product-of-stars term integrable against the external shape measure. This proof does not require positivity after expanding the individual star master functions themselves.

## Scope of the remaining hurdle

This removes the Gram division and its exact cancellation burden at the star-master level for every h: no collinear pole is introduced by the numerator reduction. It provides a second route for new higher-h q21 strata and an exact basis dictionary in shifted dimensions. It does not show that all Laurent monomials generated in a subsequent closed formula for each star are individually integrable over the final shape domain. To extract a uniform all-label result one must still ensure a common shape-regulator/finite-part prescription or exhibit a standard finite atlas there, account for the q21 seed/recurrence geometry, and budget the number of distinct shifted parameter tuples. No claim of an evaluated broad class or of automatic two-channel reduction without that last arithmetic input is made.
