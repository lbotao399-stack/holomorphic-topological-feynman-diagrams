# Separate stronger optimization (design only, not part of half-shift patch)

Given exact rational per-mode native Bernstein rows, elevate every
retained V,B to degree d=86 with nonnegative coefficient weights.
Their derivatives may naturally use degree d−1=85: if rows reach
degree d, the exact derivative row is d*(v_(i+1)−v_i). Prefer
differentiate per mode before interval λ weight summation rather
than subtracting two already public interval-weighted coefficients
of the same mode (which would weaken enclosures). Elevate as needed
using E_ik=binom(e,k) binom(d−e,i−k)/binom(d,i) positive exact
normalized integers. The existing absolute native tail bounds apply
pointwise to V,V′,B,B′ and may be added in both signs to the
retained row intervals.

For p degree d−1, q degree d, coefficient k of product pq in
degree m=2d−1=171 is
  r_k = [Σ_(i+j=k) binom(d−1,i) binom(d,j) p_i q_j]/binom(m,k).
For each k, precompute sparse antidiagonal integer weights w_ij
and exact denominator D_k. In units 1/S, product interval bounds
for p_i q_j are signed four integer extrema scaled by 1/S².
Form C=V'B−VB' directly in one signed integer accumulator for
each coefficient, combining the appropriate product extrema with
positive w_ij. Round once, outward, by integer division through
S*D_k. This avoids rounding every summand, normalizes no float,
and preserves polynomial X dependence within each product.
The coefficient level λ dependency may still overbound; narrow
λ subdivision only if a certified cell genuinely remains unresolved.

Only V and C then need subdivision, with leaf acceptance V>0 or C<0.
C is degree 171, so full de Casteljau is quadratic per split with a
larger degree; compare certified throughput before replacing baseline.
One further exact acceleration is to precompute dyadic child matrices:
 left coefficient k=2^-k Σ_i≤k binom(k,i) b_i;
 right coefficient k analogous on reversed row.
Weights nonnegative, do one outward rounding per output after the
integer weighted sum. This is semantically safe and potentially
tighter than sequential rounded de Casteljau, but it is NOT
bit-identical to that sequential process, and remains a separate
variant. Cache immutable kernels and confirm a small exact interval
equivalence/soundness test before any resource-bounded run.
No executable software or benchmark for this separate variant is
included in the current patch.
