# Exact elementary constants for the Bessel comparison step

In the moving right and left proofs the reference posterior has
  w_j(t) proportional to (t²/4)^j/[j!(j+2)!], t>0.
Its integral Z(t)=4/(3π)∫_(−1)^1 e^(ts)(1−s²)^(3/2)ds gives,
with r=t(1−s), the probability density proportional to
  e^-r r^(3/2) f_t(r), f_t(r)=(1−r/(2t))_+^(3/2).
Unlike a plain normalization bound, notice that f_t is decreasing
on r≥0. This is an exact monotone likelihood tilt of Gamma(5/2,1).
For any increasing integrable test φ(r), the covariance
Cov_Gamma(φ,f_t)≤0 (independent-copy product inequality).
Therefore
  E[r]≤5/2, E[r²]≤35/4, and more generally E[r^k]≤(5/2)_k.
The derivative identities for the unconditional Bessel weights
are exact:
  μ(t)=E[j]=(t−E[r])/2,
  σ²(t)=Var(j)=(t−E[r]+Var(r))/4.
The resulting effective bounds are, for all t>0,
  t/2−5/4 ≤ μ(t) ≤ t/2,
  t/4−5/8 ≤ σ²(t) ≤ t/4+35/16.
This replaces unspecified O(1) constants in the reference
cumulants, notably including the moving right comparison.
It does not itself bound the covariance after the native
A_j(X) tilt, the mode-derivative constants, or the C² overlap
errors. Those still require quantitative estimates.

An immediately computable Chernoff prefactor is also available
for t≥1. In the r integral its multiplier is at least
(1/3)*(1/3)*∫_0^1 r^(3/2)dr=2/45, by e^-1>1/3 and
(1/2)^(3/2)>1/3. Upper is Γ(5/2)=3√π/4<3/2.
Thus for t≥1 and t'=t exp(s/2)≥1,
  E[e^(s j)]=Z(t')/Z(t)
  ≤ (135/4) exp(t'−t) (t/t')^(5/2).
For example s=−log 2 at the lower-tail cutoff j=t/4 yields
 P(j≤t/4)≤(135/4) 2^(5/4)
   * exp(−t[1−1/√2−(log2)/4]),  t≥√2,
and s=log 2 at the upper cutoff j=t yields
 P(j≥t)≤(135/4) 2^(−5/4)
   * exp(−t[log2−(√2−1)]), t≥1.
Both exponents in brackets are strictly positive. For polynomial
tails, retaining a positive fraction of the Chernoff tilt absorbs
fixed powers with elementary sup x^m e^-c x=(m/(e c))^m.
No numerical experiment or finite-source run.
