# Positive retained weight for the exact S3-null directional solution

Use the same true perimeter L, normalized side ratios (p,q,d),
three bounded S3-null polynomials F=(A,B,C), and positive
definite tangent Gram matrix G of the previous directional
four-log solution. The radial baseline remains the negative
unit window. Add the angular correction on a separate finite
radial band:

 Ψδ = −1_[L≤δ] + 1_[Rδ<L≤2Rδ] Σ_i c_i F_i(p,q,d),

where R≥2 is fixed, independently of δ. The correction has
EXACT zero integral in the centered ordinary physical carrier
for every δ, because its band depends only on L and its angular
polynomial has zero S3 average. Thus every centered ordinary
log stays matched.

The three physical cutoff-log shifts of interest are exactly
homogeneous of radial power 5 (mixed leading), 6 (noncentered
ordinary next difference), and 7 (mixed next difference).
This follows either by the explicit tangent-ball integrals
or by subtracting the same hard profiles at radii 2Rδ and Rδ.
With fixed R the coefficient of log(1/δ) obeys this exact
scaling; log R and log(2R) only alter regular coefficients.
Consequently the exact required Gram equation for this band is

 G c =
  ( −11/[48·(2⁵−1)R⁵], 0, 203/[7150·(2⁷−1)R⁷] )^t.

The middle equation remains zero after multiplication by the
nonzero factor (2⁶−1)R⁶. Therefore this solution matches the
same three previously computed angular coefficients, not just
their leading radial ansatz. The full-root β and tilt estimates
apply on this fixed finite band because δ→0 at fixed R.

Here is a concrete finite support bound in terms of exact
universal tangent integrals, requiring no numerical rank test.
Define the finite, strictly positive constant

 B_* = (11/(48·31)) Σ_i |(G^−1)_(i1)|
       + (203/(7150·127)) Σ_i |(G^−1)_(i3)|,

and choose R=2+ceil(B_*). The three |F_i| are ≤1 on the entire
ratio simplex; hence |Σ_i c_iF_i|≤Σ_i|c_i|≤B_*/R⁵<1/2.
The only other values of Ψδ are −1 on the baseline support
and 0 between or outside the bands. Thus the retained weight
1−Ψδ is strictly >1/2 everywhere (apart from the arbitrary
zero-measure collision representative, which may be fixed at
the baseline value). All support is within L≤2Rδ. This formula
defines an exact profile and explicit sufficient radius via
fixed positive finite tangent integrals; it is not a numerical
estimate of minimal radius. The band angular correction itself
must have both signs because it is nonzero and pointwise S3-null.

No higher mixed or noncentered ordinary coefficients, and no
full-germ equality, are claimed. The limited centered exact
identity is due solely to true geometric permutation symmetry.
