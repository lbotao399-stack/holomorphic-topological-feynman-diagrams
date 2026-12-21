# Universal positive high-circle terms and first shape-dependent correction
Use dimensionless radius-one torus Gram Q>0 and physical reciprocal basis vectors P,Qv (Qv denotes the second vector, not the Gram). In the all-radius odd lattice formula define D_m as the signed contribution of the paired ±m routes, m≥1, already including the determinant factor Δ. Then, uniformly on compact families of positive-definite Grams,
D_m = π/(12 m⁴) + π[1/30−|Qv|²/20−(|P|²+P·Qv)/30]/m⁶ + O_K(m⁻⁸).
In particular each sufficiently high circle term is strictly positive, even on nonrectangular reversal shapes. Any negative total or cancellation against it must come from finitely many low circle modes at each fixed shape. This does not settle the intermediate ordered rectangle and is not an anomaly claim.

Proof. In the exact signed paired sum write the physical reciprocal lattice vector as m x and h=1/m. Write A=P+Qv, B=Qv, R=1+|x|², s=x·A, t=x·B, d=|A|²,e=|B|². Let N be the real linear functional with N(P)=1,N(Qv)=−1, so that u−v=m N(x). The four scaled denominators multiply to
(R+2hs+h²d)(R+2ht+h²e)[R²+(2R−4)h²+h⁴].
The spatial lattice Riemann sum has density m²/Δ, canceling the external Δ. With prefactor m² and u−v=m N(x) the remaining power is m^−3. Poisson summation on the reciprocal spatial lattice gives a superalgebraically small error after scaling: the rational kernels and derivatives of any fixed order have uniform integrable envelopes on compact Gram sets (for h small), which is enough for arbitrary inverse powers of m by integration by parts. Equivalently standard high-order lattice quadrature suffices. Inversion x→−x selects the odd h part. Its first term is R^−4·[−2(s+t)/R] h. Since N·A=0,N·B=−1, isotropy gives ∫ N(x)[−2(s+t)]R^−5 dx=∫|x|² R^−5 dx=π/12.

The cubic coefficient in the bracket after factoring R^−4 is
[4 s d+4 t e+2 s e+2 t d+4(s+t)]/R²
−[8(s³+t³+s²t+st²)+8(s+t)]/R³.
For a radial kernel in two dimensions the second tensor is (1/2) times its radial r² integral, the fourth tensor is (1/8) times the three pairings and its r⁴ integral. Thus the total cubic moment is
−π(4e+2d+4)/40 + 2π/15 + π(3e+d+2 A·B)/60.
Use ∫r²/R⁶=π/20, ∫r²/R⁷=π/30, ∫r⁴/R⁷=π/60. This simplifies to π[1/30−e/20−(d−A·B)/30], and d−A·B=|P|²+P·Qv. The odd Taylor remainder has integrable O(h⁵) majorant, proving the stated O(m⁻⁸) after the common m^−3 factor. Numeric sanity only: for square Gram the predicted m^−6 coefficient is −π/20=−.15707963; folded direct lattice checks of (m⁴D_m−π/12)m² at m=8,16,32 gave −.15787958,−.15728441,−.15713634, consistent with the derivation.