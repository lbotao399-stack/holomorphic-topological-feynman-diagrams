# Smooth signed-Haar observable pulled back along the unequal-leg onset cusp

This is strictly the same exact **prephase** signed Haar normalization as [the exact signed observable](37-SIGNED_PREPHASE_IMBALANCE_HESSIAN.md). At the right radius r_*,
    −5.747476884×10^−5 < ∂_r I_s(r_*,0) < −5.747364331×10^−5.
The exact directed driver proves the slightly rounded equivalent interval (−.000057475,−.000057473) uniformly on the pinned r bracket; the tight displayed decimal bounds come directly from the raw integer enclosure. Varying both radii together simply changes the first tip jet sign to +1; the exact e-disc/DFT error bounds apply verbatim to the common-radius analytic increment.

At fixed r=r_*, the signed observable is smooth and even in leg split, and its first nonconstant term is negative quadratic e² (see Hessian note). In contrast, **measuring the same signed observable along the moving first-onset crease** r_c(e)=r_*−c|e|+O(e²) gives
    I_s(r_c(e),e)=I_s(r_*,0)+D|e|+O(e²),
    7.229×10^−5 < D=−c∂_r I_s(r_*,0) < 7.230×10^−5.
Thus the pullback along the two-branch lower envelope is not C¹ at equal legs, even though I_s itself is analytic as a function of the two shape coordinates. The distinct positive-part cusp at fixed radius remains the higher |e|^(9/2) phenomenon; no singular term of that order remains in the signed sum. This is an observable distinction between evaluating at a fixed radial slice and tracking the shape-dependent onset. No statement is made about restoring an external source phase.

Fresh author replay EXIT0; raw standalone fence SHA-256 c893ff5943c444643823ba437d2cecaa9a42868d173793da636b39423aae48d9. The code is the same directed Haar jet with r_M and r_F both first derivative +1 and exact final derivative/crease assertions.


Replay with `python 42-check-common-radius-signed-jet.py`. This is a shape-dependent prephase number, not an invariant kink under multiplication by an external source phase.
