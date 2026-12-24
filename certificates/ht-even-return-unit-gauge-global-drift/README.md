# Global integer-count monotonicity of the unit-gauge upper physical source root

For the pinned definite graph family at g=1, let xi_r be the unique positive source zero at integer r≥1 (loop count 8+2r). Then xi_r is strictly increasing, while xi_r/r is strictly decreasing. This is for the given exterior and source family only, at g=1. It neither compares arbitrary gauges nor interprets noninteger r as a graph.

Use t=1/r, w=xi/r, and normalized P_r(z)=sum c_k(t) z^k from the exact all-count degree argument, with the correlation-preserving O5 substitution J=O5+4824*T1/15625. The physical unit-gauge polynomial is H(t,w)=sum c_k(t) sum_j binom(k,j) (w+1)^(k-j) mu_j(t) at positive integer r. Here mu_j are the central moments of X_r=sum_{i=1}^{2r} U_i/r, with standard uniform U_i:
  mu0=1; mu2=t/6; mu4=t²/12−t³/60; mu6=5 t³/72−t⁴/24+t⁵/126;
odd mu vanish. Indeed, Uniform centered cumulants κ2,κ4,κ6 are 1/12,−1/120,1/252; independence and the factor 2r/r^n give t/6,−t³/60,t⁵/126. The moment-cumulant identities are mu4=3κ2²+κ4 and mu6=15κ2³+15κ2κ4+κ6. The checker independently validates raw moments through degree 7 at r=1..12 by binomial convolution. H extends as an ordinary two-variable polynomial, not a claimed physical integral at noninteger r.

On each of the sixteen rational equal-length t intervals covering [0,1/7], the checker obtains a deterministic rational w bracket from endpoint interval bisection and a 1/32 padding. It proves the brackets overlap on successive cells and checks, by exact tensor Bernstein controls with correlated affine primitives:
- H(t,w_low)>0>H(t,w_high) on the two vertical-in-w faces, and H(t,0)>0;
- H_w<0, H_t>0, and w H_w+t H_t<0 on the entire closed rectangle.
The exact inequalities are applied to rational primitive boxes (outward dyadic rounding), not to center samples. Floating numbers in the transcript are just diagnostics. Adjacent face overlaps plus strict H_w<0 on the union at the common t imply the two identified roots coincide. Thus one C¹ analytic root w(t)>0 on the whole interval, with w_t=−H_t/H_w>0. At integers the root is the physical one by the all-count phase theorem (H(t,0)>0 chooses the unique positive-root phase). The same finite gate gives the signs at r=7 and below t=1/7; earlier exact disjoint brackets in the included frozen windows prove strict monotonicity for r=1..7 and cover the join. Since w(r)=w(1/r), it strictly decreases with r, and the auxiliary continuous raw source satisfies
  d[r w(1/r)]/dr = (w H_w+t H_t)/H_w > 0
for real r≥7. Consequently the claimed signs hold for the full sequence of actual integer counts. Nothing here asserts the analogous derivative signs at any other gauge.

## Independent compact replay

Run:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json windows.json
~~~

The replay computes the physical raw moments from their centered polynomials, checks all 16 closed monotonicity tubes, and verifies the early strict brackets and comparisons directly. The two primary cold logs preserve the original independent proofs; all sign decisions are exact.

In particular, the 22-loop fixture (r=7, 33 retained widths) has its unit-gauge raw root in (32.6784545,34.5865417), and the limiting unit-gauge scaled root of the entire family lies in (2.63151796,2.86285954). These are outward bounds, not fitted centers. No monotonic behavior at another gauge is inferred.
