# Exact projective IBP relations for the prism second source

In the existing orientation take h to be the unnormalized signed automorphism sum of z_y² z_x(z_w−z_y). The contact is −iπ^(15/2)/2 times the integral of Q_h with positive projective weight (Π λ_e^(1/2))/T^(11/2), where T is the 75-term spanning-tree polynomial. The exact forest quotient has mixed coefficients, and ordinary coefficientwise positivity is not a valid sign argument for h.

For a nonnegative integer exponent β with Σβ=9, and an edge index i, define 

    D_i(β) = λ^β [(2β_i+3) T −9 λ_i ∂_i T].

This is a homogeneous numerator of degree 14, and its integral under the above weight is zero whenever

    2 Σ_(e∈I) β_e < 9 rank(I) −3 |I|

for every nonempty rank-deficient high-rate set I. Here rank is the maximum forest edge count in I, and rank-deficient means rank<5. The test is sufficient and checked exactly, not a dimensional-regulator instruction. Proof: use positive projective chart λ_j=1 for j≠i, and differentiate λ_i^(1+β_i)(Π λ_(e≠i)^(1/2+β_e)) T^(−9/2) with respect to λ_i. This gives D_i(β)/2 times the degree-14 integral weight. Sorted-rate maximum-tree coordinates bound T below by the product of the tree rates. The nonnegative primitive projective density λ^β Πλ^(1/2) T^(−9/2) has split exponent plus one equal to [9 rank(I)−3|I|−2 Σ_I β]/2 in that bound, and for full-rank cuts it is manifestly positive. Thus the density is integrable by the strict test. A compact cutoff in log λ_i removes both endpoints uniformly: the cutoff derivative is bounded after multiplying by λ_i, and the tail goes to zero by this integrability. The differentiated integrand is also dominated by the same density since 0≤λ_i T_i≤T. This proves the zero integral without dropping boundary terms.

The positive weight is invariant under the graph's 12 automorphisms (separate from the sign character already imposed on h). We may fold both Q_h and every D_i into orbit coefficients by summing monomial coefficients in each exponent orbit, since rates in the same orbit have identical moments. It is then sufficient to make the folded coefficient residual nonnegative with at least one strictly positive coefficient using a rational linear combination of allowed D_i. Each D_i is zero before the orbit fold as well. This is a directed period certificate and differs from claiming the original unregularized density is positive pointwise. The lower bound on the h period obtained this way concerns the physically normalized exterior sum, not an arbitrary marked or weighted graph.

## Certified directed answer

For the fixed numerator Q_h (10,011 positive and 6,894 negative unfurled nonzero coefficients), the allowed β are constructed with every β_e∈{0,1,2}, Σβ=9, exact strict high-rate margin, and then reduced by the rate automorphism group. For each β stabilizer choose one representative per edge orbit and omit one as the sum of its Euler derivatives is redundant. There are 1,600 relation columns and 1,763 exponent orbit rows. The exact integer correction to **ten times** Q_h yields 1,763 strictly positive folded coefficients; the smallest is 3,135 and their sum is 7,883,220. The fixed correction certificate is verified with integer arithmetic, independent of the search solver, in [the exact replay](worldline_l4_prism_second_quartic_exact_ibp_replay.py). Every column is checked by the explicit β face test at construction. This proves `Λ(h)∈−i R_{>0}`. It does not assert positivity of the original Q_h pointwise or evaluate its closed period. Since the source projection here is an unnormalized signed sum of 12 automorphisms, the original single test z_y² z_x(z_w−z_y) has the same sign and 1/12 the magnitude.

For one coarse explicit normalized bound, take the projective subsimplex λ_e≥1/18. Its measure is 2^−8/8!, every representative monomial of degree 14 is at least 18^−14 there, the folded corrected coefficient sum is 788,322, T≤75, and Π λ_e^(1/2)≥18^−9/2. It follows that `−Im Λ(h) ≥ (π^(15/2)/2)·788322·18^(−37/2)·75^(−11/2)·2^(−8)/8!`. The actual period is not approximated by this bound; its purpose is a strict absolute-scale certificate. The positive orbit representative after adding zero-integral terms is a computationally exact analytical certificate, not a numerical integration comparison.

### General reusable certificate form

For any connected graph projective master with positive weight `Π λ^{a−1} T^(−b)` and homogeneous numerator degree bN−aE, the same cutoff proof gives exact zero-numerator relations

    λ^β [(a+β_i)T − (b−1)λ_i T_i],
    Σβ=(b−1)N−aE,
    Σ_(e∈I) β_e < (b−1) rank(I) − a |I|

for every nonempty rank-deficient high-rate subset I. Here assume nonnegative integer β, a>0, and the first degree constraint is an integer ≥0. Full-rank cuts have positive exponent automatically. The derivative proof works identically with a replaced exponent; if no β satisfies the inequalities the criterion makes no relation claim. Folding by any verified positive-measure rate symmetry and combining exact rational columns is an implementable directed-period proof method, not a universal period positivity assertion.