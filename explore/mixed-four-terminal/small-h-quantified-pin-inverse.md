# Quantified small-h pin inverse through α=1/40 (phase fence still separate)

This establishes an explicit inversion and left phase scale window needed for an actual overlap. Let α=1−z, D=(1−2k)/α and 0<α≤1/40. Let q=(1+z)k, ε=1−q, and let K_e and E_e be the two complete unnormalized elliptic beta integrals of the exact localized source. Write γ=1−m=(E_e/K_e−ε)/q. The verified elliptic reduction gives
π C = K_e (1−k)² (2−α) α² F(α,D,γ),
where F is the cubic-in-α polynomial in the replay. The exact positive leading Watson coefficient is K_a=32(1−k)² α² D ε/√π, and the exact phase scale is
s0=−3g1/2=(3/32)[(12−2/D)/α−12+1/D+α(26D−36)−13Dα²].
In the explicit rail 0≤F≤α/2, D∈[1/6,13/50], we prove s0>11.45. There is a unique smooth D for each normalized height χ=C√s0/K_a∈[0,1], uniformly for every α in this range, with ∂Dχ<0. The interval contains the expected saddle-height regime. This is not yet a phase-root or branch-overlap theorem.

## Elementary rigorous elliptic bounds

For ε≤.019 put L=log(16/ε). In r=1−x the K_e integral has kernel [r(ε+q r)(1−r)]^(−1/2). Split off I0=∫[r(ε+r)]^(−1/2)dr=2 asinh(1/√ε). At ε=0 the integrable correction is ∫[(1−r)^(−1/2)−1]/r dr=2 log 2. The correction is decreased by at most ε[3+log(1/ε)]: use 1−√[r/(ε+r)]≤min(1,ε/(2r)), ((1−r)^(−1/2)−1)/r≤(1−r)^(−1/2), and split at ε and 1/2. Consequently L−ε[3+log(1/ε)]≤K_e≤(L+ε)/q, since q^(−1/2)≤1/q. Also 2≤E_e≤2+ε[2/q+log(1/ε)/2]: for r≤ε bound the root difference by √ε and for r≥ε rationalize it. These give explicit lower/upper gamma values as used in the replay, and monotonicity m_q>0 implies gamma increases in ε. All logarithms needed in the checks are enclosed by rational log2 scaling and the exact atanh-series positive remainder; neither floating-point elliptic values nor fitted trends enter.

Across D∈[1/6,13/50], we have .66α≤ε≤.76α≤.019 and 0<γ<.31. The exact derivative identity with covariance bound gives 0≤γ_D≤.17. Exact tensor Bernstein gives the partial F_D<−2, F_D>−11, 0<F_γ<2.6; hence the actual D derivative is between −11 and −3/2. It also gives F(13/50)<0 and F(1/6)≥2γ/3>α/2. The latter inequality uses γ>.19 for α≥.001 and γ≥5√α for α≤.001. To check the small-α inequality, γ≥2/[log(16/(.66α))+.66α]−α and √α log(16/(.66α)) is increasing on this interval, so check just the rational endpoint. Thus the rail is one nonempty D interval, and all its points automatically lie below the exact lower C=0 curve, toward positive C.

## Explicit phase scale and normalized height inverse

For α≤.001, the D derivative lower bound and F(1/6)≥2γ/3 imply D−1/6≥.30√α on the rail; directly s0>39 there. On [.001,.025], 24 adjacent rational panels bound gamma from below at the left endpoint and obtain an exact Bernstein-verified D lower wall by testing F(α,D_wall,γ_lower)>α/2. The displayed s0 is strictly increasing in D and decreasing in α on D≥1/6. Evaluating at panel corners gives the exact minimum lower bound 134397890721/11724800000>11.45. No approximate panel decisions.

Write χ=F/W, W=32√π D ε/[(2−α)K_e√s0]. Here W<.30α by K_e>6.5 and s0>11.45, so χ at F=α/2 is >1. Since D,ε increase and K_e decreases with D, ∂D log W≥−s0_D/(2s0). The exact s0 derivative is at most 27/(4α)+1/10, and therefore F s0_D/(2s0)<.15 on the rail. Thus ∂Dχ=(F_D−F ∂D log W)/W<0, with nonzero derivative. This proves the inverse claimed above. To finish an actual overlap one still has to certify the minimum/curvature fences and the minimum height signs uniformly in χ.