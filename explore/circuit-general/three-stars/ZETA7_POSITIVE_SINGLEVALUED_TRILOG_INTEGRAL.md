# Positive weight-seven graphical integral from a single-valued trilogarithm

This is a value-level positive counterpart to an existing signed HT graphical channel. The repository file explore/circuit-general/three-stars/ordinary.md (branch research/ht-kernel-frontiers-20261220 of lbotao399-stack/holomorphic-topological-feynman-diagrams), simple-pole table row (n,p,q)=(3,0,0), column 01, gives the exact value 63 ζ(7) for the circular finite part of F³/[z(z̄−1)] with measure d²z/π, where F=4iD and D is Bloch–Wigner. The positive integral below uses the same 0,1 polylogarithmic alphabet but is not asserted to be a pointwise rewrite of the signed F³ integrand.

## Single-valued weight-3 combination and inversion
Define L₃(z)=Re[Li₃(z)−log|z| Li₂(z)+(log²|z|/3) Li₁(z)], with Li₁(z)=−log(1−z) and ordinary principal branches. The real boundary values coincide across the positive cut by conjugation, so this is the real single-valued combination. Its needed inversion L₃(1/z)=L₃(z) can be verified without using a generalized-polylog theorem. Off the positive real axis put a=log(−z) and l=log|z|=Re a. Then
Li₁(z)−Li₁(1/z)=−a,
Li₂(z)+Li₂(1/z)=−π²/6−a²/2,
Li₃(z)−Li₃(1/z)=−π²a/6−a³/6.
The first follows from logarithms at negative z and continues analytically. Integrate the corresponding derivative identities with respect to log z to obtain the next two, fixing integration constants at z=−1 (the alternating Li₂ value there is −π²/12). Therefore the difference of L₃ under inversion is the real part of
−π²a/6−a³/6 + l π²/6 + l a²/2 − l² a/3,
which vanishes: writing a=l+iθ, the real l³, lθ² and π²l terms each cancel separately. Values on the cut do not affect the integral.

## Exact positive integral and independent elementary convergence
On z=r exp(iθ), 0<r<1, put x=−log r. The ordinary polylogarithm series give
L₃(z)=Σ_(n≥1) r^n [n⁻³+x n⁻²+x²/(3n)] cos(nθ).
The series is absolutely convergent in angle for fixed r<1. Angular Parseval with dθ/π gives the sum of squared coefficients. The inversion identity and invariance of d²z/|z|² double the disk; nonnegative Tonelli justifies the subsequent radial sum. Substitute y=nx to obtain
∫_ℂ L₃(z)² |z|^(−2) d²z/π
 = 2 ζ(7) ∫₀∞ e^(−2y) (1+y+y²/3)² dy
 = (7/2) ζ(7).
The last integral is 7/4 by the elementary factorial moments in the expanded quartic. This proves absolute convergence and strict positivity (the function is nonzero, e.g. an angle Fourier coefficient is nonzero). Retaining the first M angular modes gives after normalization exactly Σ_(n≤M)1/n⁷, with positive omitted tail between 1/[6(M+1)^6] and 1/[6M^6]. This is just the ordinary rational partial-sum scale.

For connection to the existing signed channel, its integrand is also absolutely integrable: the Bloch–Wigner disk sine expansion gives D=O(r(1+|log r|)) near 0; the relation D(1−z)=−D(z), proved by its differential and zero value at real midpoint, gives the same bound near 1; inversion gives O(r^−1(1+log r)) at infinity. The two written simple-pole factors therefore cause no divergent site. Hence the repository's exact finite-part value equals the genuine signed integral and one has the exact equality
∫_ℂ F³/[z(z̄−1)] d²z/π = 63ζ(7) = 18∫_ℂ L₃²/|z|² d²z/π.
This supplies a positive graphical representation for a higher existing HT ordinary channel, not a new claim of arithmetic independence, irrationality, priority, or a direct positive change of variables for F³.
