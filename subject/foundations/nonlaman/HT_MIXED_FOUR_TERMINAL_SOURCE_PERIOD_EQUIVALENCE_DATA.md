# What additional data determine the matched source period? One exact equivalence operation

Consider the actual physical direct first-cut branch of the fixed-ordered-collinear-base four-terminal graph, one active normalized source β. Near the true middle threshold h0=b², write e=h−h0 and let the increasing-v matched logarithmic row be ∑ R_n(β)e^n, so the CCW monodromy difference is −2πi times that row. The prior same-j examples have identical real elliptic curve and distinguished r∈[0,1] cycle, but different physical zero-source values, phase-normalized slopes and opposite relative source curvature. This supplies a counterexample even after arbitrary independent constant amplitude and linear source rescalings. Therefore curve+cycle alone, even with the same scalar phase coordinate, are insufficient.

## Exact minimal observable data for the local matched source function

In the angular chart put λ=(a+b)/(c−a), Y²=r(1−r)(1+λr), x=1−r, A=(a+b)/2, and phase-normalized source ξ=Aβ. Let V_(n,j)(r) be the multiplying rows of G_beta^(j)(A x) after extraction of the stated positive common angular prefactor C and sqrt(1+λr)/sqrt(r(1−r)). Here G_beta(z)=∫₀¹ exp(beta tz)dt and derivative j is in z. For n=0, j≤3; at any finite n, j≤2n+3 by the matched-jet degree count. This fixed finite-order extraction guarantees the coefficients have integrable angular endpoints for every fixed nondegenerate positive ordered pin set.

For each n,j push forward, to u=x t∈[0,1], the finite signed measure
dμ_(n,j) = [ (1+λr)V_(n,j)(r)/(A^j Y) ] t^j dr dt, r,t∈[0,1].
Call the result ν_(n,j). Overall C is kept separate; real orientation and interval convention are fixed. Define compactly supported distributions on the real u-line by
T_n=C∑_j (−1)^j ∂_u^j ν_(n,j).
Distribution derivatives include any contributions at u=0,1; simply discarding endpoint terms is not an equivalent prescription. By elementary pushforward and derivative conventions,
R_n(ξ/A)=⟨T_n,e^(ξu)⟩,
because G_beta^(j)(Ax)=(ξ/A)^j∫₀¹ t^j exp(ξ x t)dt. The finite support makes this an entire function of ξ. No integration by parts at a singular endpoint is required to define T_n.

This gives a precise minimum **observable** datum for this particular source function in an already aligned ξ coordinate: two such functions agree exactly iff their T_n agree as distributions. For agreement on an interval (or a set with a finite accumulation point), the identity theorem gives equality everywhere, then restrict ξ to the imaginary axis and use injectivity of the Fourier transform on compactly supported distributions. Allowing a prescribed nonzero global amplitude scalar multiplies T_n by it; allowing ξ→kξ with real nonzero k pushes T_n forward by u→ku. The raw angular multipliers are sufficient but need not be individually necessary: their image in T_n can cancel via integration-by-parts identities or along the fibers of u. This characterization is not a geometric classification of pin shapes. It says exactly how much of their marked source weights the *local matched coefficient* can see.

For the whole local logarithmic defect in a common aligned e coordinate, the corresponding necessary and sufficient observable data are the sequence (T_n) together with the chosen threshold continuation and amplitude convention. If e is rescaled, its Taylor mixing/scaling must also be accounted for. That does not classify full finite-h period-function equivalence: other cut cycles, analytic terms and subtraction terms may be invisible to the local log row. A practical sufficient test for a full period identity is to exhibit a map of the h-parameterized contour geometry carrying the identified transported cycle/relative chain and normalized source-weighted differential (up to exact terms whose boundary integrals are zero), with branches and any analytic/subtraction pieces matched as well. Curve isomorphism and homology alone do not establish this test. Nor is literal equality of differential forms necessary when a difference pairs to zero with the specified cycle.

## An exact checked equivalence: joint length/source rescaling of the first cut

For τ>0, set
(a_new,b_new,c_new,h_new,beta_new) = (τa,τb,τc,τ²h,β/τ).
In the original onset U chart, epsilon=h−a², T_θ=θ/(b−a)+(1−θ)/(c−a), V_θ=(a+b)θ+(a+c)(1−θ), P=1−epsilon U T_θ, Z=1−U V_θ, D=1−2aU−epsilon U², kappa=(a+epsilon U)Z/D. Use U_new=U/τ with the same θ, so:
epsilon_new=τ² epsilon, T_new=T/τ, V_new=τ V,
P_new=P, Z_new=Z, D_new=D, kappa_new=τ kappa.
The θ weight and its endpoint orientation do not change, and the first-cut terminal 1/V and sheet labels transform exactly. For the **normalized** source kernel,
G_(β/τ)(τkappa)=G_β(kappa), and
G_(β/τ)(τkappa)+2τkappa G'_(β/τ)(τkappa)=G_β(kappa)+2kappa G'_β(kappa).
The second equality uses differentiation in the argument, G'_(β/τ)(τkappa)=τ^−1G'_β(kappa), with no hidden overall source-winding factor. Also c_*=[(b−a)³(c−a)]^(-1/2) scales as τ^−2 and U dU scales as τ^−2. The C form has additional epsilon, scaling as τ²; the already differentiated Kprime form does not. Therefore their exact continued integral values obey C_new(h_new)=τ^−2 C(h) and Kprime_new(h_new)=τ^−4 Kprime(h). Positive τ preserves real orientations, and scaling every h-loop/path maps continuation and subtraction accordingly.

By ∂h_new=τ^−2∂h, the direct divided difference C+4h C'+(4/3)h² C''−(2/3)h Kprime obeys the exact same τ^−2 scaling on these matched determinations. In the local defect e_new=τ² e, hence R_(n,new)(β/τ)=τ^(−2−2n)R_n(β). The dimensionless phase ξ is unchanged, and h0^(n+1) R_n(ξ/A) is invariant; correspondingly T_(n,new) scales by τ^(−2−2n). If discussing the log expansion rather than its monodromy, log(−e_new)=log(−e)+2log τ only modifies a nonlog term. This is exact for the named normalized direct first-cut branch and its transported defects, not an assertion that arbitrary diagram insertions, unnormalized source amplitudes, or an independently subtracted uncut function are equivalent. No numerical comparison, global classification, or generic-order claim is used.
