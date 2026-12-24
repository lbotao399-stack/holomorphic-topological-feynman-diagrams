# Second-order shifted H-zero boundary and certified escape coefficients

For the actual near-collision real-zero threshold b_*(t) in the named middle matched normalized source, let ε=1−t. In the existing analytic curve,
b_*(1−ε) = b_C + γ ε + η ε² + O(ε³).
The first coefficient was certified before. The second is strictly positive, with exact enclosure
54.6687772493 < η < 54.6687772504.
The actual stripped source mathcalH and its negative-tail expansion use the exact constants specified below. All inequalities here are certified by rational interval arithmetic, not floating elliptic evaluation.

## Second derivative and actual normalization

Set F=m(q)−r with q=(b+1)t/[b(1+t)], r=−A/B from the finite-part reduction. Evaluate all derivatives on the right at (b_C,1). Taylor expansion in (b,t) with t=1−ε gives
γ=F_t/F_b,
η=−(F_bb γ²−2F_bt γ+F_tt)/(2F_b).
For m derivatives with respect to q,
F_i=m_q q_i−r_i,
F_ij=m_qq q_i q_j+m_q q_ij−r_ij.
The replay computes the exact rational derivatives of q and r, specializes to t=1, then bounds them on the previously certified rational b_C interval.

For mathcalH=E_arc∫ e^(ξxv)Σ_j U_j√L(2ξv/(1+b))^j dv, with the normalized arcsine expectation including 1/π, let D0=−∂b mathcalC(b_C,1), where mathcalC is the actual 1/s tail coefficient; this D0 is called D in the uniform transition proof. Let L0=2b_C/(b_C−1) and S(q)=Σ_n [(1/2)_n/n!]^2 q^n be the arcsine normalizer with its common π and L0 scale removed. The exact collision finite-part row gives, at b=b_C,
D0=−[(b_C+1)² S(q_C)/(24√L0)] F_b,
K1c=b_C(b_C−1)√L0/(6√π),
K2c=(b_C²−1)√L0/(96√π).
The K expressions use the exact endpoint Taylor weights from the previous actual-H collision proof. Their certified enclosures in this normalization are
.03691152461560 < D0 < .03691152461568,
.18434622250870 < K1c < .18434622250883,
.01903639205849 < K2c < .01903639205852.
Thus the earlier physical escape scale at the fixed critical ratio b=b_C has κ=−∂t mathcalC=D0 γ, and its coefficient satisfies
.127374928452 < (K2c/κ)^(2/3) < .127374928454.
This last comparison is made after cubing, so no numeric power operation enters the exact test. The normalization matters for D0,K1c,K2c individually, while the zero-phase scale is normalization independent.

## Reproducible error control

Use the positive sums S(q) and E(q), whose coefficients are a_n=[(1/2)_n/n!]^2 q^n and e_n=a_n(2n+1)/(2n+2). Sum through N=170 and bound the ordinary, first- and second-q-derivative tails. Setting p=N+1, their respective uniform upper bounds at a fixed q are
a_p/(1−q),
(a_p/q)[p/(1−q)+q/(1−q)²],
(a_p/q²)[p(p−1)/(1−q)+2p q/(1−q)²+2q²/(1−q)³].
These follow from a_(n+1)/a_n≤q, with the geometric moments of n and n(n−1); the bounds also apply to E since its termwise weight is ≤1. Series and derivatives have nonnegative coefficients so q-interval endpoint evaluations enclose all six moments. Propagate the exact intervals via m=E/S, m_q=(E_q−mS_q)/S, m_qq=(E_qq−mS_qq−2m_q S_q)/S. The replay uses outward rational square-root bounds (scaled integer square roots) and Machin alternating-series bounds for π, then checks all inequalities without floating reliance. This is a local analytic threshold expansion, not a statement for h-monodromy or pin ratios far from collision.
