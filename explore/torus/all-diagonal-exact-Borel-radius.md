# Sharp ordinary Borel radius for every diagonal Gram

For Q=diag(a,b) with a,b>0, for the same fixed-source amplitude and ordinary Borel-in-u series of D/ρ², the exact radius is
R(a,b)=π/√[max(a,b)(a+b)].
At fixed reciprocal area Q(r)=diag(1/r,r), this is R(r)=π/√[1+max(r²,r⁻²)]. It is invariant under reciprocal aspect, peaks at the square value π/√2, and has a cusp there. For a≠b, four genuine radial singularities are z=±e^(±i arg(p_eff)/2) in the normalized Borel disk, with p_eff=4(√a+i√b)² for b>a and p_eff=−4(√a+i√b)² for a>b. The square points and radius agree with the separate square proof, despite its distinct fourfold shell cancellation rule. No assertion of analytic continuation or other boundary singularities is made.

## No pole ties and nonzero residue
In orthonormal spatial coordinates let α=√a+i√b, β=i√b, γ=a⁻¹/²−i b⁻¹/², A₀=a+b and B₀=b. The null expression is
K(u,y)=−γ[(1+A₀u)β+(1+B₀u)α]/[2((1+A₀u)²−p y)((1+B₀u)²−q y)], p=4α², q=4β².
Here |p|=4(a+b)>4b=|q| for every SPD diagonal shape, so no finite pole-modulus ties occur. Also p is nonreal for all such shapes and the dominant partial fraction amplitude at zero is A(0)=−γ(α+β)p/[2(p−q)]≠0. The pole gap is allowed to shrink toward a degenerate aspect, and nothing is asserted uniformly there.

## Shortest shell transition
The dual rectangular lattice has shortest radius λ=1/√max(a,b). If b>a its two shortest vectors are vertical, and their cosine sign (−1)^(j+1) at degree 2j+2 cancels the Fourier phase (−i)^(2j+2). If a>b they are horizontal, so the Fourier phase is retained. The latter is incorporated exactly by replacing both p,q by their negatives and multiplying the shell amplitude by an overall −1. Let σ=+1 in the vertical case and −1 in the horizontal case; then p_eff=σp, q_eff=σq and shell amplitude σ times the positive geometry normalization. All longer dual shells have an exponentially small relative bound for each fixed nonsquare shape because their distance is strictly greater than λ. When a=b, horizontal and vertical shortest pairs tie, so one must instead use the fourfold parity filter; this is the only shortest-shell tie considered here.

## Sharpness and singularities
As in the explicit rectangle proof, put N=2J+1+t with t∈{0,1}, and z₀=2πλ A₀/√p_eff for either consistent square-root branch. The positive geometry normalization is C_t=4π R^(1+t)(−A₀)^t/(2πλ)², with R=2πλ/√|p_eff|. Then
R^N d_N/N! = σ Re[C_t A(0)e^(iJ arg p_eff) F_t(z₀)] + o(1),
where F₀=cosh and F₁=sinh/z. The same factorial estimate and all-r resummation apply with 5 replaced by A₀; the constants in the analytic prefactor and longer-shell bounds need only be finite at the fixed shape. In particular the leading rational function plus its coefficientwise conjugate is the σ-weighted real-coefficient symmetrization of
C₀ A(0) z [cosh z₀−A₀R z·sinh(z₀)/z₀]/(1−e^(i arg p_eff)z²).
At its own denominator roots z=±e^(−i arg(p_eff)/2), the bracket becomes e^∓z₀; none is zero, even if one of the individual parity amplitudes cosh(z₀) or sinh(z₀) should vanish. The conjugate denominator has distinct roots since p_eff is nonreal. The Abel radial limit detects all four poles of this model in the actual Borel series, while uniform bounded normalized coefficients prove convergence inside R. This establishes exact sharpness without relying on a generic nonresonance assertion or ignoring one parity class.
