# Physical Gaussian equality derivative is negative on the entire pre-counterterm band

For the actual fixed reflected a=−1 Gaussian, j(b)<0 for all 0<b<1. The previous proofs cover b≤3/5. On the new band 3/5≤b<1, j(b)<−3 B_1(b)/100; its normalized integral is at most −1/180000. The pointwise statement excludes b=1, where the explicit log counterterm switches on (the endpoint has no effect on the integral). No total J or finite-width slope sign is claimed.

Reuse Dflat, S=−dot Pflat+Pflat/2, and the exact dot D<7/125 from MIXED_EAR_DN_GAUSSIAN_J_SIGN_TO_THREE_FIFTHS.md. The upper on P/2 is sharpened by retaining the original joint angular Gaussian normalization and the minus damping. Under reflected angular pairing let y=2θ−1 on θ≥1/2. The half-weight angular factor times the bound on the primitive is \((3y^2+y^4/4)/(2\sqrt{L+(1-y^2)/4})\,dy\). Thus for b∈[a,b1] the upper on P/2 is obtained in each λ-bin [s,t] by
  * L≥a s, hence inverse square root is bounded on angular bin [x,y] by 1/√(a s+(1−y²)/4).
  * The positive angular polynomial weight integrates exactly to ((y³−x³)+(y⁵−x⁵)/20)/2.
  * The attenuation e^(−4L) is upper bounded by 1/(1+4a s+8(a s)²).
  * The entire angular upper is also bounded by 51π/64<2.51, as proved in the earlier D/S/P sign split. Use this alone on the initial λ-bin and the final λ tail.
  * Multiply by the exact (1+λ)^−4 mass and b1. For the inverse square root on inner boxes the portable code uses the exact upper K/floor(sqrt(K² r)) for positive rational argument r and K=10^6; the integer floor is positive on every retained inner box.

Run adjacent MIXED_EAR_DN_GAUSSIAN_J_BEFORE_COUNTERTERM_REPLAY.js (Node). The D and S bounds use the same positive 576 boxes as the prior certificate. The new P upper uses 32 angular bins and only 18 radial bins plus the exact analytic tail mass. The two full closed guard bands [3/5,4/5] and [4/5,1] both passed exact BigInt arithmetic, guarding the uncountertermed j/B upper max(dot D+S−D/2,dot D+S−D+P/2)<−3/100 irrespective of the sign of U=D−P. For b<1 there is no counterterm, so this is the actual j bound on these bands. On this interval B≥exp(−4b)√b/20>1/2160, using exp(−4)>1/81 and √(3/5)>3/4. Multiplying by the interval length 2/5 gives the claimed partial upper.
Independent exact replay: both guard bands PASS.
