# Positive large-diagonal conditional asymptotic and verified finite positive point

For the actual protected fixed-source conditional slice S(W,Z), one has
 S(w,w)=w^(−7/2) E(1/w)
for positive w, with E analytic at zero and E(0)>0. Hence S(w,w) is strictly positive for all sufficiently large real w and has leading coefficient E(0) in that normalization. Independently the exact checker proves S(10000,10000)>0, with pointwise strict positivity of the entire conditional integrand on 0<T<∞ at this finite number. No inference is made about the signed angular integral over all W,Z.

The signed numerator F6 of the angular density is homogeneous of degree 72 in u=(u0,u1,u2,u3). This follows directly from its denominator-clearing construction: N contributes degree 24, and each degree-six padded binomial numerator for a determinant with four homogeneous linear active factors contributes degree 24. The physical density on the projective chart u=(1,T,W,Z) equals
 C sqrt(TWZ) F6(u) / [Ψ(u)^(39/2) L(u)^15 Q(u)^12]
relative to dT dW dZ, with known C=−720·10^28·c0^(−41/2)<0, Ψ,Q homogeneous quadratic, L linear. This is the signed normalization derived from the original radial residue and angular Jacobian, not just a carrier sign.

Set T=w y and ε=1/w so u=w(ε,y,1,1). Tracking the numerator and determinant homogeneities together with sqrt(Tw²) dT gives the power w^(72−78+3/2+1)=w^(−7/2). Thus
 E(ε)=C ∫_0^∞ sqrt(y) F6(ε,y,1,1) /
    [Ψ(ε,y,1,1)^(39/2) L(ε,y,1,1)^15 Q(ε,y,1,1)^12] dy.
Compactify y=t/(1−t) and employ the homogeneous representatives v=(ε(1−t),t,1−t,1−t). Then
 E(ε)=C ∫_0^1 t^(1/2)(1−t)^(7/2)
    F6(v) / [Ψ(v)^(39/2) L(v)^15 Q(v)^12] dt.
At ε=0 all three denominator forms are uniformly strictly positive for t∈[0,1]: L has positive entries, Q has positive diagonal, and Ψ contains all four strictly positive diagonal squares from the four spanning stars. At either endpoint at least one of the last three coordinates is nonzero; the same holds throughout the compact interval. Hence a common complex ε neighborhood and the positively anchored branch yield an analytic E by integration against the fixed integrable Jacobi weight. This argument does not require extrapolating finite-w samples or selecting a branch for w^(−7/2) away from the positive ray.

The checker reconstructs invariant signed F6 at u=(0,y,1,1) and at u=(1,10000y,10000,10000), using integer-cleared t_i and a single 25-point degree-24 interpolation in y of the seven radial N coefficients for each ray. The independent y=25 holdout checks all seven coefficients. It then contracts with exact padded binomial polynomials; all clearing multipliers are strictly positive. Each final polynomial has degree 72 and all 73 coefficients are strictly negative, so each F6 is negative for y≥0 and its homogeneous compactification is strictly negative even at t=1. Since C<0 and the angular measure is positive, E(0)>0 and the finite conditional slice is strictly positive. The coefficient tests are over the integers, not samples of signs or quadrature. For ε close to 0 and κ close to 1 the same strict limiting face coefficient signs persist by polynomial dependence for u=(ε,y,1,κ); this also supplies a non-explicit open cone of positive off-diagonal slices near the large positive diagonal, but no claimed size.

Replay uses CLI AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS with the authenticated private layer stream on standard input. Do not disclose the coefficient payload. The checker does not use floating sign comparisons or print the signed polynomial.

Independent cold replay confirmed all 73 coefficient signs for both the limiting face and finite w=10000. These certify the limiting sign and positivity at this finite point, not uniform moderate-width positivity or a sign of the total integral.
