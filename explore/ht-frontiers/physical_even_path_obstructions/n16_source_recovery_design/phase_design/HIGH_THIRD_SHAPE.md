# Exact high-only shape gate for the provisional sixteen-loop coefficient box

This certificate uses only the verified high preflight c3,…,c7. It does not use a low coefficient, raw data, or predict a physical root count. Put \(P(z)=\sum_{k=0}^7 c_kz^k\) in the same raw-source normalization and let Q=P‴. Uniformly for the declared high boxes:

- Q>0 on [0,7/2] by positive lower Bernstein controls on 14 intervals of width 1/4.
- Every shifted power coefficient of Q′(7/2+z) is strictly negative, so Q strictly decreases on [7/2,∞).
- Q(4)>0 and Q(9/2)<0. Thus Q has one simple positive zero, in (4,9/2), and no other positive real zeros even counted with multiplicity.

Use high_third_replay.py; it checks the small rounded-out rational high box against the exact preflight and then checks the inequalities without NumPy or root proposals.

For physical heating at fixed y>0 put G(w)=E P(w+yV_8/4) and H(w)=G‴(w). The translate density is K_w(z)=f(z-w), where f is a scaled sum-of-Uniform density on (0,2y), positive and strictly log concave on that interval by the established translate-score theorem. If two translates w1<w2 both straddle the pure zero ρ, then K_w2/K_w1 strictly increases on the common support. Comparing the ratio to its value at ρ, the difference K_w2−q K_w1 is negative below ρ and positive above ρ there; the signs continue on any nonoverlap segments, because the supports are ordered. Multiplying by Q gives a strictly negative integral. Hence H(w2)<q H(w1). If a translate is entirely on one side, H has the corresponding strict sign directly. This rules out negative-to-positive turns and multiple zeros: H is either strictly negative on w>0, or has a single positive-to-negative zero. For y=0 the pure result applies. H(0)=0 is an origin-only crossing, not a positive one. We do not need a claim about the multiplicity of the heated zero.

This gives a small ordered exact test after the low boxes arrive, at each fixed y:

1. Determine H(0); if positive there is a single H-zero v, otherwise no positive one. H needs no low input.
2. K=G″ is either strictly decreasing, or strictly increases to v then decreases; it tends to −∞. If H has no positive zero, K has one positive zero exactly when K(0)>0. Otherwise K has no positive zero if K(v)<0, a single tangent zero if K(v)=0, two if K(v)>0 and K(0)<0, and one if K(v)>0 and K(0)≥0. A tangent K-zero is not a change of monotonicity of G′. The only unknown low coefficient in this step is c2, adding constant 2c2 to K.
3. Split the positive axis at the sign-changing K-zeros. On each open arc G′ is strictly monotone. Its signs at endpoints and at infinity (negative) determine its single zero or absence there; an exact zero at a joint endpoint is counted once and is separately detectable. This step uses c1 in addition to c2; c0 still cannot matter. A sufficiently sharp directed bracket on a previous split point suffices to bound the next endpoint value. If zeros cannot be separated from endpoints, this is an unresolved certificate, not a phase conclusion.
4. Split again at the sign-changing G′-zeros and apply the same test to G, now including c0. Check any stationary point with zero value separately, and exclude w=0. This also identifies why a proposed two-root gate can fail: either a low-jet sign ambiguity at the origin or an extra turning-point pair with certified alternating extremal signs. Since there are at most two sign-changing K-zeros and at most three sign-changing G′-zeros, there are at most four distinct positive zeros of G (the same bound also follows by three applications of Rolle to five hypothetical distinct roots). No global phase theorem or universal all-y subdivision follows from an isolated y calculation.

For a uniform y-cell apply the existing rational Bernstein machinery to interval enclosures of the critical curves or test the high-only quartic transformed by exact eight-Uniform moments; do not use continuum sampling in y as a substitute.
