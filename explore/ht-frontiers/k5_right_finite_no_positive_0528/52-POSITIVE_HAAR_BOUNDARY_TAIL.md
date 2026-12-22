# Exact boundary cut, first large-shear correction and sixth-moment finite part

Scope: the actual original mode-one K5 positive Haar density in the previously pinned right-onset compact normalization, with any external source-only phase excluded or canceled by normalization. Fix an active near-onset lobe (a single chart or its exact axial copies); no result is inferred from a merely reduced score. The statements below apply at every sufficiently small active detuning.

## Boundary coefficient and first correction at fixed active detuning

In τ=v² and actual azimuth θ, the exact physical measure has the form dI_+=τ² A(τ,θ)[U(τ,θ)]_+ dτ dθ with smooth positive analytic A near the lobe. Define
    J(τ)=∫ A(τ,θ)[U(τ,θ)]_+ dθ.
At a fixed active detuning, J is real analytic near τ=0, by the angular Morse integration with strictly positive M(0). Let J0=J(0)>0, J1=J′(0). In the physical absolute shear ℓ=|λ|=τ^−1/2−τ^1/2 one has
    μ′(ℓ)= 2 τ^(7/2) J(τ)/(1+τ)
           = 2J0 ℓ^−7 + 2(J1−8J0) ℓ^−9 + O(ℓ^−11),
    μ((ℓ,∞))= (J0/3)ℓ^−6 + [(J1−8J0)/4]ℓ^−8 + O(ℓ^−10).
Indeed τ=ℓ^−2−2ℓ^−4+O(ℓ^−6); the −8J0 term is the exact physical shear-coordinate correction, not a fitted curvature. J1 is the exact differentiated angular integral ∫_{U(0,θ)>0} ∂τ(AU)(0,θ)dθ, since the moving boundary has zero integrand. At higher order, products of endpoint derivatives do enter.

The leading residue 2J0 is itself the physical generic positive boundary cut. In one folded right chart its exact formula is
    2J0 = (1−r²)^7 β(H)/(16π) ∫_chart K(0,θ) (D_M D_F)^(-5/2) [Q_generic(θ)]_+ dθ.
Here Q_generic=lim U(τ,θ)·g²/(4v²), so the boundary expression is well defined without dividing by a possibly tied g. D_M,D_F at α=0 are the true boundary Poisson denominators and K(0,θ) is the positive integrated spectator. Derivation: the previously checked Fermi identity gives exact full folded density β_H(1−r²)^7 sin³α·K·Π(D_+D_-)^(-5/4)g²U/(1024π) dα dθ; sin³α dα/dv∼16v³ and g²U∼4v² Q_generic. Changing to τ gives the factor one half in J0. This is a boundary angular cut of the ORIGINAL lobe, not the generic normalized score alone.

At near-onset δ=r−r_*>0, let C_H,A,B_v,d be the already directed local Haar prefactor, radial score derivative, v² decrement, and half angular curvature. Then for one folded chart
    J0 ∼ [2 C_H A^(3/2)/(3√d)] δ^(3/2),
    J1 ∼ [−C_H B_v√(A/d)] δ^(1/2).
For J0 integrate the parabolic angular positive part; for J1 the carrier derivative term is O(δ^(3/2)) while the score derivative tends to −B_v on width ∼2√(Aδ/d). Thus the first large-shear correction J1−8J0 is strictly negative near onset. Exact directed coefficient guards give J0 leading coefficient in (5.5157e−5,5.5159e−5), J1 in (−1.6550e−4,−1.6549e−4), in the exact per-chart pinned prephase normalization.

The logarithmic divergence of the unscaled sixth moment has residue 2J0, i.e. lim_{Λ→∞}(∫_{ℓ≤Λ}ℓ^6 dμ − 2J0 logΛ) exists. If treating shear moments as a Mellin transform, the first two tail terms give poles proportional to 2J0/(6−q) and 2(J1−8J0)/(8−q) after analytic continuation from the absolutely convergent half-plane (lower cutoffs away from infinity affect only analytic terms). These are cutoff subtractions for a geometric moment, not quantum field theory renormalization counterterms. In the unfolded original short-spectator α→0 sector the stronger v^10 weight gives ℓ^−12 density and a finite sixth moment; the genuine logarithmic residue is carried by the complementary long sector, consistent with exact spectator folding.

## Phase-free scaled sixth-moment finite part

Condition on the current active chart (or its identical axial pair) and put T=τ/τ_c, L=ℓ√τ_c=(1−τ_c T)/√T. The exact T density has form T² h_δ(T), where h_δ converges in C^1[0,1] to (315/16)(1−T)^(3/2) with O(δ). This is the parameter-analytic Morse integral after scaling: h_δ is (1−T)^(3/2) times a uniformly analytic factor near [0,1], and normalized positive total is finite. The exact scaled sixth moment subtraction coefficient is 2h_δ(0) (do not subtract its limiting value before taking the cutoff to infinity). The cutoff L≤Λ corresponds to T≥Λ^−2(1+O(Λ^−2)), so
    FP_δ := lim_{Λ→∞} [E(L^6 1_{L≤Λ})−2h_δ(0)logΛ]
          = ∫₀¹ [h_δ(T)(1−τ_c T)^6−h_δ(0)] dT/T.
C^1 convergence controls the endpoint difference quotient uniformly and gives
    FP_δ = (315/16)(2 log 2−8/3)+O(δ).
The elementary integral behind the constant is ∫₀¹[(1−T)^(3/2)−1]dT/T; substitute u=sqrt(1−T) to obtain −∫₀¹[2u²+2u/(1+u)]du. This is a phase-free finite part of the true scaled physical shear, not an ill-defined sixth moment of the limiting Beta law.

In the limiting scaled density the leading and first correction coefficients are 315/8 and −945/16; equivalently they are limits of 2J0 τ_c³/I_+ and 2(J1−8J0)τ_c⁴/I_+ for this lobe, exactly consistent with the Beta-law density (315/8)L^−7(1−L^−2)^(3/2). Shape sources may be unequal if one treats each active branch with its own cutoff. No raw phase assumption is made.


For the exact coefficient replay, run `python 53-check-positive-haar-boundary-tail.py`; the preceding lobe constants are independently recalculated in the same script.
