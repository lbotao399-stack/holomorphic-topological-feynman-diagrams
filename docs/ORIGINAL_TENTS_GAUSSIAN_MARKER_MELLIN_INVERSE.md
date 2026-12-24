# Continuum Gaussian and compact polynomial marker scans

Use the original tent normalization and the calibrated top-hat inverse of ORIGINAL_TENTS_TOP_HAT_MELLIN_STABLE_INVERSE.md. Set F(t)=e^(t/2) f(e^t), V_B(t)=e^(−t/2)B(e^t), where B(s) is the response to 1_{|u|≤As}. The multiplier m_B satisfies
   (1/(4√2))⟨ω⟩^−3 ≤ |m_B(ω)| ≤ (6/(5√2))⟨ω⟩^−3,  ⟨ω⟩=(1+ω²)^(1/2).
All scans below are centered, use nonnegative profiles, and vary the width s>0 continuously. The statements concern the linear original tent transform on signed ratio densities, not realization of arbitrary trial densities by physical boundary labels.

## Smooth Gaussian scan: exact multiplier and logarithmic conditional recovery

Let G(s) be the response to exp[−(u/(As))²], and V_G(t)=e^(−t/2)G(e^t). Layer cake in the absolute physical coordinate gives
   G(s)=∫₀∞2r e^(−r²) B(sr)dr,
so V_G(t)=∫₀∞2r^(3/2)e^(−r²)V_B(t+log r)dr. The kernel is L¹ in log r, so Fourier and the shifted convolution identity hold on weighted L² by density. Its exact frequency factor is
   m_G(ω)/m_B(ω)=∫₀∞2r^(3/2+iω)e^(−r²)dr=Γ(5/4+iω/2),
under the Fourier convention exp(−iωt). The Gamma function has no zeros. Stirling on the vertical line, then continuity on the remaining bounded interval, gives strictly positive constants c,C with
   c⟨ω⟩^−9/4 exp(−π|ω|/4) ≤ |m_G(ω)| ≤ C⟨ω⟩^−9/4 exp(−π|ω|/4).
Thus continuum noiseless uniqueness holds but no finite Sobolev loss bound from V_G to F holds, even for smooth compactly supported trial inputs F. For such inputs modulate any nonzero compact smooth φ as φ(t)cos(nt). Its L² norm stays away from zero while every fixed H^r output norm tends to zero by translating the Schwartz Fourier profile and applying dominated convergence to the bounded exponentially decaying multiplier weight.

More positively assume ∥F∥_{H^σ}≤M, σ>0, and a full registered continuum reading with deterministic L² error ≤δ, 0<δ<M. Spectrally divide by m_G for |ω|≤Ω and return zero beyond Ω. The error bound is
   ∥F_rec−F∥₂ ≤ c^−1 δ ⟨Ω⟩^(9/4) exp(πΩ/4) + M⟨Ω⟩^−σ.
Choosing Ω=(2/π)log(M/δ) shows uniform O_σ(M[log(M/δ)]^−σ) as δ/M→0. This order is sharp on the abstract whole weighted H^σ input class: choose a real conjugate-symmetric smooth Fourier bump supported in [Ω,Ω+1] and its negative, scale to L² size c_σ M⟨Ω⟩^−σ and thus H^σ at most M, and take Ω=(4/π)log(C′M/δ), with C′ large enough. Its output is ≤δ, and it is indistinguishable from zero at L² noise level δ. This sharpness construction is on the full weighted prior class, not on the smaller class requiring extra power-law endpoint asymptotics or compact support in log coordinates; the upper bound needs only the weighted Sobolev prior. This is continuum, not a finite sampling result.

One exactly recoverable low-frequency integrated quantity requires no deconvolution if corresponding absolute integrals exist:
   ∫_ℝ V_G(t)dt = Γ(5/4) m_B(0)∫_ℝ F(t)dt
                  = [6Γ(5/4)/(5√2)] ∫₀∞ w^−1/2 f(w)dw.
The multiplier at zero is positive; this is the physical signed inverse-half-ratio moment. Any error controlled in registered L¹ gives the same linear stability for this moment with factor 5√2/[6Γ(5/4)]. This stability does not follow from an L²-only error bound on the whole real log axis.

## Compact polynomial markers: finite, exact loss

For integer n≥1 use h_n(x)=(1−x²)^n on |x|≤1, zero outside. The profile is globally C^(n−1), not smooth to all orders. Let G_n(s) be its response as h_n(u/(As)), and V_n(t)=e^(−t/2)G_n(e^t). Its derivative layer-cake weight is 2nr(1−r²)^(n−1) on 0<r<1. Substitution x=r² therefore supplies exactly
   m_n(ω)/m_B(ω)=n B(5/4+iω/2,n)
                =n! / ∏_{j=0}^{n−1}(5/4+j+iω/2).
In particular these nonnegative compact markers give ∥V_n∥_{H^{3+n}} comparable to ∥F∥₂ with constants depending only on n, and admit exact spectral inversion. This yields finite-regularity choices of any prescribed differentiability, with a controlled extra derivative lost for each increment in n. Loss 3+n is necessary on the signed input class by the same fixed-annulus modulation argument.

For a nonnegative, even, nonzero C∞ compact marker h, the layer cake log kernel is −e^(3r/2) h′(e^r); all its derivatives are L¹ (flatness at the support boundary and exponential decay as r→−∞), so its multiplier decays superalgebraically and no finite derivative recovery bound can hold. Nonetheless its transform is holomorphic on an open strip containing the real frequency axis, since the kernel has a finite positive exponential moment. Its value at zero is (1/2)∫₀∞x^−1/2 h(x)dx>0 by integration by parts. Therefore any real Fourier zeros are isolated and the continuum scan is still injective on L², though dividing close to such zeros can be ill-conditioned even at finite frequency.