# Exact conditional Gaussian reduction and a sign obstruction for the broad mixed mass

This note addresses why simple time positivity does not sign the constant-marker amplitudes −E±2K of the actual opposite-chord NN/DD branches. It does not conclude the final sign of either amplitude. Use the swapped canonical doublet chart already audited in NN_RANK5_OPPOSITE_CHORD_NEGATIVE_PIN.md. Let (X,Y)=(old0,old1) be the native two-variable Gaussian with variances α=1+t²R and P=1+(2−t)²R and covariance b=α−2tR, in the orientation where this b is the covariance. Its determinant is 4R. Let l=1−t, and write f_Λ(z)=z/√(Λ+z²), with the Gamma ear scale Λ>0. Fix Γ variable p>0, so Λ=8pR/α (equivalently this is fixed by the known pin Gamma ratio). Overall calibrated signs multiplying the canonical mixed response are irrelevant to the following sign-change obstruction.

The actual canonical swapped NN plus and DD minus ears at fixed native times are
   H_± = E[(1−l X²) sgn(X)(f_Λ(X+Y) ± f_Λ(X−Y))].
No angular ratio variable is required for the broad-marker integration. For each of the two linear combinations Z=X±Y, use c=Cov(X,Z)=α±b and V=Var(Z)=α+P±2b, and d=det Cov(X,Z)=4R. The scalar exact conditional formula is
   E[(1−l X²) sgn(X) f_Λ(Z)]
      = (√2/π) c ∫₀∞ [e^(−Λs) s^(−1/2)] /
             [(1+2sV) √(α+2sd)] · [1−2l(α+2sd)/(1+2sV)] ds.
Indeed expand (Λ+Z²)^−1/2 by the positive Gamma(1/2) Laplace kernel. Under the e^(−s Z²) tilt, the mass is (1+2sV)^−1/2, covariance Cov_s(X,Z)=c/(1+2sV), and variance Var_s X=(α+2sd)/(1+2sV). Regress Z on X: E_s[sgn X·Z]=(c_s/Var_s X)E_s|X|, while insertion of X² multiplies this expression by 2 Var_s X. This proves the formula by absolute Fubini (at fixed positive Λ all Gaussian polynomial moments are finite, and the ear is bounded).

## Both mixed integrands change native time sign

Fix R=1/2 (or any fixed 0<R<1) and p>0. At t↓0, α=b=1, l=1, Y=X+2√R Z₀ where Z₀ standard independent, and X standard. The X−Y ear contributes zero by oddness and independence. For the X+Y ear condition on X: h(X)=E_Z₀ f_Λ(2X+2√R Z₀) is odd and strictly increasing, so the remaining integrand is E[(1−X²)h(|X|)]<0. Strictness follows by the two-copy covariance identity for the strictly decreasing function 1−|X|² and strictly increasing h; E(1−X²)=0. Thus both canonical choices H_± have strictly negative limiting value at this endpoint.

At t↑1, l=0, α=P=1+R and b=1−R>0. In the scalar Laplace formula the surviving factors outside c/(1+2sV) agree between ear branches. Both c are strictly positive, giving H_+>0. For the subtractive H_−, the factor difference at any t with l=0 has numerator
   (α+b)(1+2s V_−)−(α−b)(1+2s V_+)
      =2b[1+2s(P−α)],
strictly positive here. Hence H_−>0 as well. These signs hold in open interior native parameter sets by Gaussian dominated continuity in t,R,p (Λ remains positive at the chosen endpoint limits). The native deleted and Gamma probability laws have positive density in these neighborhoods: R=1/2 stays strictly within 0<R<1/(tl) and p>0. Multiplying by the overall sign of the directed physical mixed chart cannot eliminate its two opposite signs.

Thus any attempt to sign the integrated broad mixed contribution by saying its exact conditional covariance/Laplace integrand has a fixed sign after the Gaussian integration fails for **both** ears. A useful next possibility is a certified averaging inequality or direct conditional comparison with the active E integral; the present exact sign-change test does not disprove domination by E and does not sign the fully weighted broad moment. It also does not decide which native sign dominates after the time-law integration, and it uses no sampled or asymptotic inference about a raw physical amplitude.