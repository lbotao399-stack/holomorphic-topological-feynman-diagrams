# A stronger purely analytic local height gap from the active Beta tangent

This strengthens the grid-free local-height certificate without changing its mixed reciprocal bound. It concerns the actual uncut named DD equal-ratio height, not the total constant-profile O(0).

Let F(a)=E[(1+a p/Z)^(-1/2)] as before, p~Gamma(4,1), Z~Gamma(1,1) independent. The ratio B=p/(p+Z) has law Beta(4,1). On 0≤a≤1,
  F(a)=E[√(1−B)(1−(1−a)B)^(-1/2)].
Its expansion in powers of 1−a has all coefficients nonnegative; the omitted tail after any finite degree is thus a nonnegative decreasing function of a, including the endpoint by monotone convergence. The degree two expansion has coefficients
  c0=128/315, c1=(4/11)c0, c2=(30/143)c0,
because weighting the Beta(4,1) density by √(1−B) gives a Beta(4,3/2) moment law, and the first terms of (1−u)^(-1/2) are 1+u/2+3u²/8.

The active scalar is
  d_E(0)=(5/(6π))∫₀¹ w(a) F(a) da,
  w(a)=(1−2a)√[(1−a)/a].
If R(a) is nonnegative decreasing, then ∫w(a)R(a)da≥0: pair a and 1−a for a<1/2, where w(1−a)=−[a/(1−a)]w(a), and use R(a)≥R(1−a)≥0. This is the missing sign justification for applying a pointwise Taylor lower inside a signed weight. Thus the first three expansion terms give an actual integrated lower, not an illicit substitution under a sign-changing density. All integrals converge at the endpoints.

The exact monomial integrals are
  ∫₀¹ w(a)(1−a)^n da=B(1/2,n+3/2)(n+1)/(n+2).
For n=0,1,2 their ratios to π/4 are 1,1,15/16. Therefore
  d_E(0)/2 ≥ (5/48)(128/315)[1+4/11+(30/143)(15/16)] = 85/1287.
Combining with the wholly grid-free mixed upper d_J(0)<159/3200 yields
  d_E(0)−2d_J(0)> 67367/2059200 >327/10000.
This improves the previous grid-free named height gap >67/100000 by more than a factor of 48. The former 1024-box bound is also unnecessary for this much stronger result.

A practical implication using the verified even curvature estimate of DD_UNCUT_EVEN_CURVATURE_ENLARGED_RADIUS.md is
  D(v)≥D(0)−(5/6)v−2.5·10^7 v².
With the stronger D(0) bound this gives D(v)>0.0101 for 0≤v≤3·10^(-5), so g_even(u)=(1/4)sech²(u/2)D(tanh(|u|/2))>1/500 for |u|≤6·10^(-5). Thus nonnegative old and effective exterior profiles that are both even in log-radius about the same center can use log half-width 3·10^(-5) and have explicitly positive response. This is six times the prior even radius with a tenfold density margin, using the same coarse curvature constants. The unsymmetrized odd part, broad Gaussian probes, original natural tents, and the total mass O(0) are not signed by this argument.
