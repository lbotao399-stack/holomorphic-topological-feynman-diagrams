# Canonical mixed K5: what the deformed-tube computation establishes

Canonical Schwinger label 2244343341. The scalar fixed physical remainder is P+Q in the established position-integral normalization.

| Object | Established result | Do not infer |
|---|---|---|
| Bare tangent-disk finite angular integral, no actual site factors | Fractional incoming/outgoing cusp orders for the idealized tangent geometry, with exact constants in the tangent notes | Curved hyperbolic shape values or physical site-weighted singularities |
| Bare true hyperbolic relative geometry, still no actual site factors | Complex incoming higher-order logs from the diametral corner; even and odd sectors differ because the exact hyperbolic gap changes the angular cancellation | That those high orders are the first singularities after restoring site factors |
| Actual site-weighted equal-disk deformation, full center and both disks | Original moved-J tube has leading \(4i\sqrt\pi\log(1/z)\) in the archived normalization, where \(z=1-\alpha/\alpha_0\). A convergent integral represents its finite part. The moved deficit \(e^{-T-d/2}(1-J)\) instead has a finite incoming limit. | Outgoing monodromy or a complete complex analytic radius |
| Unequal actual disks, both cosine floors nonnegative | Same finite part after the explicit sum-of-floors log, uniformly even when one positive-domain floor tends to zero first | Continuation past the first site threshold by substituting a negative floor |
| Later unequal thresholds | Larger-u direct real contour is not absolutely integrable; larger-y direct principal integral does converge at fixed strict detuning, but a local \(y\) branch jump survives antipodal pairing and full small-u angular integration on a compact center patch | The unrestricted contour-prescribed monodromy, or cancellation over all centers |
| Fixed undeformed period \(P+Q\) | Independent certified bracket \(19.7809533505263<P+Q<20.186055763919\) | Exact evaluation, elliptic arithmetic necessity, or divergence of the original fixed positive integral |

## Independent normalization using the accepted positive-period site profiles

The transferred Fermi profile with powers (1,1,1) at the height-one
center \(x_*\) has density \(1/(4\pi)\) per ordinary hyperbolic area;
the transferred (3/2,3/2,1) profile is exactly one half of that at
\(x_*\), giving \(1/(8\pi)\). Both facts follow directly from the archived
positive-period Fermi densities, without the ideal representative
calculation. The third transferred site is again (1,1,1). Transferring
powers between sites multiplies one density by the inverse factor
of the other on the diagonal, hence it preserves the diagonal product
pointwise. Thus the *original* diagonal profile, including all three
area-normalization densities, has
\[
 W_0(x_*)=\frac1{8\pi}\frac1{4\pi}\frac1{4\pi}=\frac1{128\pi^3}.
\]
The exact residue geometry gives \(W_0(x_*)\int_{\mathbb R}\mathrm{sech}\ell\,d\ell
=\pi W_0(x_*)\). The two antipodal 03 cones contribute twice the elementary
convolution \(2\pi^2\), and the exact angular corner is \(i\) for the original
moved J. Multiplication by the original \(128\sqrt\pi\) gives
\(128\sqrt\pi\cdot\pi/(128\pi^3)\cdot4\pi^2\cdot i=4i\sqrt\pi\).
This check uses the real undamped measure normalization and does not
choose or fit a complex regulator. The antipodal 35 leading terms
cancel; the 05 cone is lower order.

## Exact two-cutoff replay benchmark for future finite-part quadrature

Write \(H(A,B)\) for the exact complex density after center and angles,
with the two radial cosine measures removed. Put \(h=h_1+h_2>0\),
\(E=A+B\), and let L denote the verified complex leading coefficient.
For the test density
\[
 H_{\rm test}(A,B)=L/E^2+\mathcal B/E+\mathcal C\log E
\]
the independent exact first term on the *whole* square
\([h_1,1]\times[h_2,1]\) is
\[
 L\log\!\left(\frac{(1+h_1)(1+h_2)}{2(h_1+h_2)}\right)
\]
by its elementary mixed antiderivative. The other two terms are
integrable; their zero-floor values are exactly
\(2\mathcal B\log 2+\mathcal C(2\log2-3/2)\). The second identity may be
replayed with mixed primitive
\(\frac12 E^2\log E-\frac34 E^2\). Thus the test finite part after
subtracting \(L\log(1/h)\) is
\[
 -L\log2+2\mathcal B\log2+\mathcal C(2\log2-3/2).
\]
At equal floors \(h_1=h_2=\sin(\pi z/2)\), subtracting \(L\log(1/z)\)
instead shifts the answer by \(-L\log\pi\). This catches missing
antipodal factors, geometric radial Jacobians, and the conversion
from a cosine gap to z in any numerical replay, including extreme
floor ratios. It verifies the subtraction machinery, not a numeric
value of the unknown actual finite part.

For the actual density one may choose any \(0<E_0<1\).
Its incoming finite part in z is
\[
 L(\log(E_0/\pi)-1)+
 \int_{(0,1)^2}\left(H(A,B)-L\,\mathbf1_{A+B<E_0}/(A+B)^2\right)dA\,dB.
\]
The error density is absolutely integrable after center and angular
integration; changing \(E_0\) cancels exactly between the two terms.
On replacing the artificial \(\log(1/z)\) by \(\log(1/(h_1+h_2))\)
the finite constant shifts by exactly \(L\log\pi\), again independent
of radial gap ratio in the nonnegative-floor region.

## Proof packet

- [Classify local anchor pinch and nonstationary cancellation](ht_mixed_K5_anchor_same_sign_and_restricted_opposite_pinch_20261221.md)
- [Control all radial-gap ratios in compact anchor pinches](ht_mixed_K5_anchor_unbalanced_pinch_and_compact_center_checked_20261221.md)
- [Control opposing near-ideal Fermi corridor tails](ht_mixed_K5_near_ideal_horizontal_pinch_exhaustion_checked_20261221.md)
- [Control the nonhorizontal center sectors](ht_mixed_K5_nonhorizontal_center_exhaustion_20261221.md)
- [Assemble the exact incoming physical centered-tube logarithm](ht_mixed_K5_global_center_incoming_log_assembly_20261221.md)
- [Prove bounded physical deficit at the incoming threshold](ht_mixed_K5_incoming_deficit_bounded_cold_audit_20261221.md)
- [Represent the centered-tube finite part by a convergent integral](ht_mixed_K5_incoming_log_finite_part_20261221.md)
