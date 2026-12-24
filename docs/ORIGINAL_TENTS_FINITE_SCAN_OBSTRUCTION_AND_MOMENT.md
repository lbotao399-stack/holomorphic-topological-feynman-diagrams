# Finite centered scans: an exact obstruction and one robust moment

Retain the original exterior tents and calibrated physical marker normalization. Consider smooth real signed input ratio densities supported in a known annulus (a,b), 0<a<b. This is a theorem for the linear resolved marker transform and does not assert that an arbitrary signed input f occurs as a Feynman label. Put p(x)=1−3x+2x² on 0≤x≤1/2. For an even physical marker h, its response is
   K[h]=(1/2)∫_a^b f(w)∫₀^(1/2) p(x)h(Awx)dx dw.

## Finite obstruction, even for noiseless and adaptive widths

Any fixed finite list of centered Gaussian and/or top-hat widths cannot recover the inverse-half moment ∫w^−1/2 f(w)dw on these inputs. A centered Gaussian of dimensionless width s gives measurement kernel
   g_s(w)=(1/2)∫₀^(1/2)p(x) exp[−(w x/s)²]dx,
an entire even function of complex w by locally uniform integration. A top hat of dimensionless width s gives kernel
   b_s(w)=(1/2)[x−(3/2)x²+(2/3)x³]_{x=min(s/w,1/2)}.
Choose a nonempty open cell J⊂(a,b) avoiding the finitely many top-hat breakpoints 2s. Each b_s is either constant or a polynomial in w^−1 of degree ≤3 throughout J. If w^−1/2 were in the span of these restricted measurement kernels, multiplication by w³ would give an entire function equal to w^(5/2) on J. Real analytic continuation on (0,∞) would force equality at every positive w, impossible because the third derivative of w^(5/2) diverges as w↓0 while the entire function has a bounded third derivative there.

For an exact witness, choose a smooth bump χ compactly supported in J, positive on a nonempty subinterval. Project w^−1/2 onto the real restricted finite measurement span in the χ-weighted L² space. If r is the projection residual, set f*=χr. The residual is smooth on J, its χ-weighted square norm is strictly positive by the same analytic argument on the positive subinterval, and ∫g_s f*=∫b_s f*=0 for every sampled width. Yet ∫w^−1/2 f*=∫χr²>0. Thus f* and −f* give identical data and distinct target moments; scaling gives the same exact obstruction on any centered ball of a finite-order Sobolev norm. For a deterministic adaptive algorithm with an a priori finite sample budget, take its chosen widths on the all-zero transcript, construct f* after this finite list, and then inductively verify identical transcript for ±f*. The lower separation is design-dependent; no sample-complexity lower rate or claim for arbitrary marker families is made.

## A positive finite result: the full inverse-first moment

The same finite experiment can exactly and stably recover M1=∫w^−1 f(w)dw. Choose h=a/6 and record the three actual top-hat responses B(h),B(2h),B(3h) at physical half-widths Ah,2Ah,3Ah. For w≥a each cutoff is unsaturated (equality is harmless), so exactly
   B(s)=(s/2) M1−(3s²/4) M2+(s³/3) M3,   M_j=∫w^−j f(w)dw.
The following contrast eliminates the two higher nuisance moments without any fit:
   M1=[18B(h)−9B(2h)+2B(3h)]/(3h).
If each recorded response has absolute error ≤δ, the deterministic error in this moment is at most (29/(3h))δ=58δ/a. This is a band moment because the input is supported in (a,b). It requires a certified positive lower annulus edge; tails below that edge change the polynomial branch and invalidate the exact contrast. No positivity of f, absolute-amplitude approximation, sign assumption, or continuum data is required. General compact C∞ profiles or Gaussian probes are not silently substituted for top hats in this exact polynomial design.