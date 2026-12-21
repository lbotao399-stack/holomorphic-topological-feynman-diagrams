# Whole physical E−A enclosure from invariant placement Hölder

In physical J/4 normalization, R_E−R_A=−W(0)/120 has the certified interval (−0.276763, 0.069176). The input finite prefix is the actual whole-domain k=0,...,6 interval with its same-owner mode-1 sharpening. No finite mode is estimated by extrapolating an asymptotic, no extra compact boundary is omitted, and the global sign is not assigned.

## Eliminate the uniform exponential site-comparison loss

In the actual centered carrier W_i=(2/π)(P0P3)^(d_i)P5, d=(1,5/4,5/4). Fix the true normal lengths P,Q and the signed relative tangent angle γ at x; these determine the entire relative hyperbolic triangle up to orientation-preserving isometry. A placement and initial unit direction are parametrized by g∈PSL(2,R), with Haar measure normalized as dA(x)dα/(2π). Its right invariance follows from unimodularity. For any fixed point p, integration of f(gp) against this Haar measure is ∫f dA; this follows by right-translating p to the reference base point. Thus Hölder gives, at every shape,
 ∫ W_x(gp_x)W_y(gp_y)W_u(gp_u) dg ≤ ∥W_x∥₃∥W_y∥₃∥W_u∥₃.
This is a replacement for the entire root-and-common-orientation integral, not a pointwise estimate at the physical root. The normalized orientation integral commutes with the relative geometry bounds, which depend only on P,Q,γ, so the original full normal polar angular measure remains unchanged.

Since P0P3≤1/4, both W_y and W_u are at most W_x/√2 at the same point. Hence the bound is at most (1/2)∫W_x³. The original three-ideal-anchor positive star formula at powers (3,3,3), with site prefactor adjusted from (2/π) to (2/π)³, gives ∫W_x³=3/(512π). Explicit multiplication:
 (2/π)^2·(2/√π)·2^(−7)·Γ(4)Γ(3/2)^3/Γ(3)^3 = 3/(512π).
Therefore the Haar estimate is 3/(1024π), replacing profile-ratio times collision-star by a constant. Relative to the exact unshifted mixed root star 7/(960π²), this is ratio 45π/112.

## Mode bound and numerical recomposition

Use the actual score bound |U|≤(9/32)L² exp[(P+Q)/2+D], exterior exp[−kL−P−Q−D/2], and normal Jacobians ≤exp(P+Q). All profiles were already handled by the placement integral. The net exponential is now simply exp[−(k−1/2)L], as opposed to exp[−(k−4)L] with individual pointwise site comparison. Use J_k ≤ 2/[(2k+1)(2k+3)]+L/[2(2k+1)] from half-edge detuning D≤L/2. The unchanged tangent direction area and true radial comparison yield, for b=k−1/2>0,
 |a_E,k−a_A,k| ≤ (45π/112)(9/32)(8√π/15)
   · [40/((2k+1)(2k+3)b⁶)+60/((2k+1)b⁷)].
Exact Fraction summation k=N,...,255 after scaling by (k+1)^5/120 gives a finite charge. For k≥256 use coarser denominator replacement, giving 6(45π/112)√π b^−8 per unweighted mode, and the convex midpoint formula for Σ b^−3. Using π<22/7 and √π<1.773 gives tail ceilings at N=7,8,12,32 of .002899, .001960, .000658, .0000662 respectively. At N=7, combining this with the actual already certified prefix bounds (−.2738634145832944..., .06627675212357605...) proves the asserted full interval. No low-mode archive has been newly run.

The standalone Fraction replay takes the archived prefix as a directed input (outward rounded to 9 decimal places). It recomputes the entire tail and its combination; it does not recompute the low-mode input.
The archived same-owner prefix verifier has SHA-256 `2940afa7d9a60453623a57ec5654f9f7a0db883e59a16eeb407de9532c0a7265`.
