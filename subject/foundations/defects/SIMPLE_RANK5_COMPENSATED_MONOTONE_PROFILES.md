# Corrected compensated DD comparison for even monotone profiles

This note concerns the same rank-five two-label averaged active projections as SIMPLE_RANK5_COMPENSATED_DD_NN_WIDTH_RATIOS.md, with no change of exterior labels and no claim about an individually named DD amplitude. Let b be a bounded, measurable, nonnegative, even function, nonincreasing on the positive half-line, normalized by b(0)=1 and right-continuous at zero. At the nonshared old terminal replace the Gaussian by b(X1/L) and let R=|x|/L. Denote the active coefficients in the common positive orientation by N_b(R), D_b(R).

**Conclusion.** For every finite R>=0, 0<D_b(R)<N_b(R). Compact tents, smooth decreasing bumps, and discontinuous boxes are included. Neither complete monotonicity in the squared argument nor smoothness is required. For any common nonnegative outer weight W with nonzero integral, the corresponding complete averaged amplitudes satisfy the same strict comparison in their common orientation.

## Exact fold and order

Prior to folding, the old-terminal profile occurs only as b(R|v/u|) in the normalized active integral. The simultaneous reversal, v-sign pairing, and h-to-1/h change all preserve |v/u|. They therefore give precisely the folded formula in the width-ratio note with Gaussian marker exp(-R²(v/u)²) replaced by b(Rv/u); boundedness and the absolute R=0 Gaussian/Wick envelope justify these changes also for measurable b. On h in (0,1) and u,v>0 the common positive density is
  c0 w(h) sqrt(h) exp(-(1+h)(u²+v²)) dp_Gamma4 dh du dv,
where c0=10/(9π), w(h)=3/(1+h)^4, and f(q)=q/sqrt(p/(1+h)+q²).
The respective NN and DD multipliers before applying the marker are
  (1+h²) cosh(2(1-h)uv) [f(u+v)+f(u-v)],
  (1-h²) sinh(2(1-h)uv) [f(u+v)-f(u-v)].
Each multiplier is strictly positive in the interior. Nontrivial b gives a positive-measure region of strict positivity for finite R, even with compact support. At fixed h,p pair (u,v) and (v,u), now u>=v. Write A=f(u+v), B=f(u-v)>=0, m_+=b(Rv/u), m_-=b(Ru/v). The bracket difference NN minus DD is exactly 2B(m_+-m_-), which is nonnegative by monotonicity; the DD hyperbolic/shape prefactor is strictly smaller than NN. This proves strict order without a Gaussian or width-series approximation. If monotonicity is dropped the fold and separate positivity still hold for any bounded nonnegative even marker nonzero on a ratio interval; only this comparison step loses its sign. No counterexample to the integrated comparison is inferred from that loss.

## Narrow law is controlled by two profile moments

If M2=∫_0^∞ z² b(z) dz is finite, so is M0=∫_0^∞ b(z) dz, and both are positive. Then
  N_b(R) ~ (10/189) M0/R,
  D_b(R) ~ (320/9009) M2/R³,
  D_b(R)/N_b(R) ~ (96/143)(M2/M0) R^(-2).
In the v<=u/2 wedge put v=uz/R and apply the same Gaussian envelope exp(-u²/4) as in the Gaussian proof. The NN majorant has b(z) and the DD majorant z²b(z), times integrable polynomial-Gaussian u factors and a finite Gamma negative-half moment. In the complementary wedge b(Rv/u)<=b(R/2)=o(R^(-3)), since for s>0, (7/24)s³ b(s)<=∫_(s/2)^s z²b(z)dz→0; the remaining folded mass is finite. All shape integrals are unchanged. Gaussian M0=sqrt(π)/2 and M2=sqrt(π)/4 fix the displayed normalization from the already evaluated Gaussian shape constants. For a box b(z)=1 on [0,1] and zero outside, the ratio constant is 32/143. For the unit tent max(1-z,0), it is 16/143. The convention at the box endpoint is immaterial.

## Broad law is not universally Gaussian

Write F_N,F_D for the nonnegative densities in t=u/v before application of the marker. The Gaussian calculation established F_N(t)/t→80/2079 and F_D(t)/t→40/693 at zero, and finite total mass. They are unchanged by b. If 1-b(s)=κs²+o(s²) at zero with κ>0, the identical broad proof gives
  D_b(R)/N_b(R)=1/2 − (16κ/33) R² log(1/R) + o(R² log(1/R)).
To justify this without a Taylor remainder, split at t=R/δ and t=t0; the first contribution is O(R²) at fixed δ, on the middle interval both defects are uniformly approximable by κR²/t² and F(t) by Lt after reducing δ and t0, and the last contribution is O(R²).
If b is flat near zero (including the box), let J=∫_0^∞ (1-b(s))s^(-3)ds; it is finite. Substitution t=R/s and dominated convergence, using F(t)=O(t) near zero, now give for each projection defect L J R²+o(R²). Thus the leading ratio correction is −(16/33)J R², with no logarithm; for the unit box J=1/2 and the coefficient is −8/33. These distinct broad laws do not assert global monotonicity of the ratio.
