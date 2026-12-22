# No right dilation limit level through the equality collar

For the physical a=-1 Gaussian use \(\mathcal A=(96\sqrt\pi/5)xF_H\), \(F(w)=w^2\mathcal A(w)\) and \(c_R=-1283\pi/17920<-.224\). The already-published immutable bounded-root equality replay at commit fc682a3b86d54a8ca668e15edd8865a1171dfd80, `explore/ht-frontiers/mixed_two_odd_boundary/gaussian_radius_covariance/MIXED_EAR_DN_GAUSSIAN_BOUNDED_ROOT_SIGNS_REPLAY.js eqone`, gives the two directed endpoints recorded below. One run, 15+1s wall and 160 MiB Node heap; no changes in the proof data; EXIT0.

The enclosed original equality amplitude satisfies A(1)>−.202596. The immutable explicit equality-collar proof at the same commit gives |A(1+s)−A(1)|<.003211 for |s|≤.00013. Thus for 1≤w≤1.00013, \(F(w)>-(1.00013)^2(.202596+.003211)>-.207>c_R\). This proves no equality-level solution on that interval. On (w*,1), prior whole-width derivative and analytic shoulder bounds give A′<0, and A<0 by the independently established unique crossing. Both terms in \(F'=2wA+w^2A'\) are negative there; hence \(F(w)>F(1)>c_R\) and there are **zero level crossings on \((w_*,1.00013]\)**.

The far expansion \(F(w)=c_R+c_1/w+o(w^{-1})\), with \(c_1<0\), gives strict negative relative sign eventually. Compactness and analyticity on the remaining right region prove that the number of sign-changing finite level crossings is odd. In particular at least one strict downward crossing lies beyond 1.00013. A strict crossing may have higher odd multiplicity; the existing far error and equality value pins do not certify the derivative at any such crossing or an exact global count. The conditional equality-level case in the prior large-r note does not apply to this source.


```text
{
  w: 1,
  a: [ -1.00000000002, -0.99999999998 ],
  integral: [ -0.05816551675501809, 0.057943130013294666 ],
  lo: -0.20259544476702845,
  hi: -0.003396896907481477,
  Pinf: 0.5283013597651359,
  ends0: [ 1.3521525615794328, 1.406894755616787 ],
  endsLast: [ -0.42331383239788395, -0.3407779828932008 ],
  tail: 0.2733854746772161
}
WALL=13.423

```
