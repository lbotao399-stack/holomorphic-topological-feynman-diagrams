# Matched radial finite part on a bounded negative-imaginary edge blowup

At the existing actual exceptional shape a=i, T=−i/2, b=−3(1+i)/4, use y0=1/3 and X=x+z, t=(z−x)/X, v=(y−y0)/X. The real cube near the edge has −1≤t≤1 and, on every fixed bounded v chart for sufficiently small X, no extra y-boundary. The positive Jacobian is X²/2. Write U=X(U1+XU2), V=X(V1+XV2), where

U1=−(t+i)/4,   V1=t/2+i(3v/2−1/2).

These are the exact limiting normalized stars. The bright factor is uniformly bounded away from its zero and its principal cut. The sole limiting dark angular pole is at (t,v)=(0,1/3), in the interior of the t strip, and its complex real-normal determinant is 3/4. Its principal cut can cross t=−1, but the dark star is nonzero there and its imaginary v derivative is 3/2. On bounded v charts these structures persist for all sufficiently small X. The dark homogeneous finite part thus has a smooth distribution-valued dependence on X: near its zero use the smoothly moving complex coordinate, near the angular boundary cut take the ordinary moving piecewise smooth values with transverse v variable, and elsewhere use ordinary smooth values. The coefficient derivatives in X include the motion of the cut; do not replace them by ordinary holomorphic power derivatives across that cut.

The actual source jets start at degree six. After stripping X^6 and including the positive Jacobian 1/2 and the normalized stars, write the angular distribution family G(X)=G0+XG1+X²G2+O(X³), where the remainder is uniform in some finite test seminorm on each fixed bounded chart. The physical radial distribution tested against a smooth angular χ is then X^−3 ⟨G(X),χ⟩dX. For an angular test depending smoothly on X, apply the same expansion to the product with that test. Define the radial finite part by integrating X≥δ, subtracting ⟨G0,χ⟩/(2δ²)+⟨G1,χ⟩/δ−⟨G2,χ⟩logδ, and taking δ→0. The remainder is O(1) in radial density in the stated test norm. Linearity immediately glues this prescription across smooth angular partitions including overlapping regular-cone and bounded transverse charts, **provided the same radial defining function X and its jet subtraction are used**. No proof is given of gluing to charts with unbounded v, or of any full-cube prescription.

## Actual nonzero scale anomaly on a regular conic patch

On the test ray t=1,v=0 (x=0,y=1/3,z=X), both stars are exactly linear, with U1=−(1+i)/4, V1=(1−i)/2, off both principal cuts. Let Φ=√T atan(1/√T) on its angular branch. The exact numerator coefficients N6,N7,N8 are:

* N6=−1/1281280−i/3843840.
* N7=9953/295206912+907i/22708224+Φ(−283−881i)/14057472.
* N8=−644515/1180827648−39691i/168689664+Φ(343201/656015360+1062121i/1968046080).

On that ray the ordinary G_j equal N_{6+j} U1^−11/2 V1^−11/2/2. The N8 coefficient of Φ is nonzero. Since exp(2i Φ/√T)=(1+i/√T)/(1−i/√T) is algebraic and not one, Hermite–Lindemann makes Φ transcendental, and N8 cannot vanish. Hence G2 is a nonzero smooth function on some adjacent interior regular conic patch. The replay certifies the exact Gaussian rational coefficients from the signed compact rows.

Even restricting to such a regular patch, the finite part is not invariant under arbitrary smooth homogeneous changes of radial defining function. For positive A(t,v), changing to X'=A(t,v)X imposes lower cutoff X=δ/A. The two power counterterms become respectively A² and A times their original angular coefficients and leave no finite shift. The logarithmic subtraction leaves exactly ⟨G2,χ log A⟩. A positive A equal to one outside a small regular patch can give a nonzero shift, by the nonzero smooth anchor. This does not negate the common-X angular gluing theorem; it identifies compatibility data required for gluing using independent radial conventions. No general radial-coordinate-independence or negative exceptional limit is claimed.

Replay with `python check_bounded_edge_finite_part.py source_cache.pkl` against the validated compact Rows cache reconstructed as in README.md. It asserts all six Gaussian rational N6,N7,N8 coefficients and the minimum source degree.
Normalization check: the physical V/X is 3/2 times the rescaled dark star used in some intermediate angular calculations. The statement here uses the physical star. Verify the exact quadratic expansion with `python check_physical_edge_stars.py`.

Angular normalization: the displayed P+QΦ coefficients are the reduced numerator before the common nonzero factor √T[(1+a)(1+b)]^(7/2). Restore its reciprocal for the physical coefficient. This factor does not alter the fixed T=−i/2 nonvanishing argument.
