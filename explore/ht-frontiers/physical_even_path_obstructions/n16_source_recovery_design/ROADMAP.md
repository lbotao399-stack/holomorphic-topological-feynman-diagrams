# Sixteen-loop r=4 source recovery (design only)

Use t=1/r, z=ξ/r and P_r(z)=10^28 r^-7 Q(r,rz,0), with Q=-F. The pure coefficient c_k(t) has t-degree at most 7−k. Write R_k=c_k(0), and use S_k=c'_k(0), the **pure** jet, equal to B_k−k(k−1)R_k/12 if B_k is the first *boundary* jet. These must be in the same raw-z and Q sign convention as all finite counts. The limiting tensors supplied in the z/1000 convention require 1000^-k before common old-measure alignment; do not apply that conversion twice to already aligned B_j. Directed normalization applies after signed tensor combination; diagnostic floating-point values are not inputs.

Exact k=3,…,7 reconstruction at t=1/4 (entries are weights on R, S, r=1, r=2, r=3; omitted tails are zero):

| k | R | S | r=1 | r=2 | r=3 |
|---|---:|---:|---:|---:|---:|
| 7 | 1 | 0 | 0 | 0 | 0 |
| 6 | 1 | 1/4 | 0 | 0 | 0 |
| 5 | 15/16 | 3/16 | 1/16 | 0 | 0 |
| 4 | 21/32 | 3/32 | −1/32 | 3/8 | 0 |
| 3 | 15/64 | 3/128 | 1/256 | −3/16 | 243/256 |

A monomial check through degree 7−k proves each formula (see check.py). An alternate minimal formula using exact finite polynomials may be helpful if the signed coefficient tensor or quadrature bounds are tighter; any replacement must also pass the monomial check. High data are identified mathematically; this does not authorize substituting directed integrated intervals for the exact unreduced numerator tensors needed for a coefficientwise fixed-source closure.

At the exact fixed anchor ξ=1000, g=1, divide Q(4,1000,1) by 4^7 and multiply by 10^28. The anchor is the functional L(P_4)=E[P_4(250+X)] with X=V_8/4 (sum of eight independent U[0,1], divided by four), mean 1 and variance 1/24. Thus with m=251, subtract high contributions from the anchor and one obtains

    c0 + 251 c1 + (251²+1/24)c2 = exact low residual.

Three low unknowns have exactly one anchor constraint. To prove minimality even with the fixed-source data at *every* integer count, use
    D(t)=t²(t−1)(t−1/2)(t−1/3), h=z−1−1000t.
The two polynomial perturbations D(t)h and D(t)[h²−t/6] have total degree at most seven in (t,z); preserve the r=1,2,3, limiting value, and limiting jet; and vanish under the heat average at ξ=1000, g=1 for every integer r>0 because E[X]=1 and Var(X)=t/6. Since D(1/4)≠0 and the resulting low (c1,c2) matrix is triangular and nonsingular, the prior data cannot identify either independent low direction. Any two low coefficients with the anchor suffice (all three heat weights are nonzero), but a robust future scorer directly emits all three for a genuinely independent coefficientwise closure. Reconstructing one low channel from the anchor and then checking only the same anchor is not an independent test. A candidate alternative if one omits c0 is to verify an additional independently scored off-anchor pure/physical source channel, including the same denominator and sign conventions and several independent old points, rather than calling the tautological closure sufficient.

Fail-closed order for eventual production, not started:
1. Pin degree proof, two jets, same Gram/determinant/coordinate chart, tensors and source scaling; check both signed normalizations using known r=1 datasets and r=3 independent closure. New grouped stencil factors for l=0,...,4 are 1,8,48,192,384. New 16-mark exact evaluator must cross-check a genuinely independent ungrouped reference at each of two good primes, including selected high old coordinates and off-grid points, plus exact integer b-divisibility and original fixed-source anchor b0+3b1+3b2+b3.
2. Future grid needs separate raw degree≤10 (hence 11^4) before transport to common compact coordinate/denominator. Independently review this degree bound in new code rather than inferring it from numerical agreement; fit/merge deterministically, retain held-out raw old points not used to recover tensors. No runtime budget inferred without a separately authorized pilot.
3. On the full common compact basis, compare reconstructed eight channels heated at ξ=1000,g=1 to independently assembled fixed-source data coefficientwise, restoring Q=-F and all degree/scale factors. Require all hashes, exact zeros, and both good-prime off-grid checks before directed integration.
4. Directed integration enclosure must use positive envelopes on the final signed tensors and rigorous node, quadrature and contraction budgets. Pass independent exact root/phase gates only after all eight coefficients have directed bounds. No phase count, monotonicity, or thresholds can be inferred simply by substituting r=4 into asymptotic/r≤3 phase summaries. If applying a variation-diminishing mechanism rather than a direct exact semialgebraic proof, require an independent strict score theorem for eight uniforms (or a verified general theorem that covers eight), tail exclusion, and all y/w gate coverage.

The replay performs only exact, finite symbolic checks. No source grid, postprocess, pilot, or producer is launched by this design.
