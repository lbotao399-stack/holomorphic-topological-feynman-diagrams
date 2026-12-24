# Explicit huge-source closure, no finite computation

Claim: for the positive even-Poisson linked fixed-source DN ratio, the native activating-branch gate and hence the strict confluent TP3 simple-maximum theorem hold for all λ ≥ 2 exp(50000). This is deliberately enormous and does not prove the finite source corridor. Proof below quantifies the sole remaining bounded-left convergence and splices independently certified left-moving and right-half guards.

Put L=λ/2, R=513, S=2048. On |z|≤R use exact normalized linked rλ(z)=Σ u_j ρ_j(z/L)/Σ u_j ρ_j(0), u_j=λ^(2j)/(2j)!. Establish sup |rλ(z)−φ(z)|≤exp(20000)/√L for φ(z)=exp(−z)(1+2z), L≥exp(50000).

## Uniform native mode estimate on a fixed large complex disk

For |w|≤S, X=w/j, κ=w/(2j−w), and j≥1024(S+1)^2, one has |κ|≤S/j. The exact positive real Laplace formula for g_j extends analytically here, since |κ|<1 and the Laplace integrals converge absolutely. Under the normalized L_m(0) law, s=2√(A B) with independent A~Gamma(j+(m+1)/2) and B~Gamma(m/2), m=2,3,4; this follows by integrating the actual Gamma mixture. With β=|κ|, η=1/(j+1), Young gives 2βs≤η A+4β² B/η. The Gamma mgfs yield E exp(2βs)≤exp(5): the A exponent is bounded by (j+5/2)/j≤4, and 4β²/η≤1/128 makes the B log contribution <1. Also E[s²]≤28j. Thus Cauchy–Schwarz on |exp(−κs)−1|≤βs exp(βs) gives |L_m(κ)/L_m(0)−1|≤100 S/√j <4. Exact Gamma ratios give L3(0)/L4(0)≤2/√j, L2(0)/L4(0)≤2/j.

Use the verified exact mode expression
ρ_j(w/j)/ρ_j(0)=(1−w/j)^(j+2)(1+κ)^2 [a0 L4+a1 L3+a2 L2]/[L4(0)+2L3(0)].
Here a0=(1−κ)(1−κ²)(1+2Nκ), a1=(1−κ)(2+(2N+1)κ+4Nκ²), a2=2Nκ², N=2j+3. Since |2Nκ−2w|≤2S(S+3)/j and |(1−κ)(1−κ²)−1|≤2|κ|, direct triangle bounds give |a0−(1+2w)|≤40(S+1)²/j, |a0|≤33(S+1), |a1|≤40(S+1)^2, |a2|≤10(S+1)^2. Normalize by L4(0); the denominator is in [1,1+4/√j]. The stated relative L_m bounds imply numerator error against 1+2w of at most 4000(S+1)^2/√j; including denominator and (1+κ)^2 costs less than 20000(S+1)^3/√j. Finally |(j+2)log(1−w/j)+w|≤8(S+1)^2/j≤1 by the ordinary power series remainder (branch at w=0), hence |(1−w/j)^(j+2)−exp(−w)|≤8(S+1)^2 exp(S+1)/j. Combining gives
  |ρ_j(w/j)/ρ_j(0)−φ(w)| ≤10^6(S+1)^4 exp(S+1)/√j < exp(10000)/√j.
Each bound uses fixed S=2048; no numerical sign scan.

## Exact origin weight and mixture tails

The normalized Gamma formula gives L4(0)=(2/(3√π)) Γ(j+5/2)/Γ(j+1), and ρ_j(0)=C_j[L4(0)+2L3(0)] with C_j=(48/5)/[(2j+1)(2j+2)(2j+3)]. The elementary Gamma bounds √(j+1/2)≤Γ(j+3/2)/Γ(j+1)≤√(j+1) follow by Jensen and applying Jensen to the reciprocal neighboring ratio. Thus
  (1/20)(j+1)^(-3/2) ≤ ρ_j(0) ≤40(j+1)^(-3/2).
For instance L4 lower ≥(j+1)^(3/2)/6 and upper ≤(j+1)^(3/2), while L3/L4≤3/2 by the inverse half-moment Gamma ratio. These include j=0, or its exact 12/5 checks directly.

Let ν be Poisson(2L) conditioned on even N=2j. Exact elementary Chernoff with shifts ±log2 gives ν(j outside [L/2,2L])≤4 exp(−L/4) (the even conditioning costs at most two), and Eν[(j−L)^2]≤L for L≥1 by the even-Poisson formula. Thus A=Eνρ_j(0)≥1/(240 L^(3/2)); on the good interval the reweighting ρ_j(0)/A≤30000. For good j, w=jz/L has |w|≤2R≤S and j≥L/2. The native mode approximation contributes ≤√2 exp(10000)/√L. Also |φ(jz/L)−φ(z)|≤R exp(S)(1+2S)|j/L−1| by complex line integration. Cauchy–Schwarz and the reweighting bound give expectation ≤30000/√L for the absolute fractional deviation on the good set.

For bad indices use ambient positive Bernstein and mass ≤1: |ρ_j(z/L)|≤(N+4) exp((2N+6)R/L). Cauchy–Schwarz against the Chernoff event bounds its normalized aggregate by 7200 L^(5/2) exp(8R+6−L/8). In detail the even-conditioned square moment of (N+4) exp((2N+6)R/L) has square root ≤15 L exp(8R+6) by the exact Poisson mgf at s=4R/L≤1, e^s−1≤2s, and the polynomial second-moment identity; use conditioning penalty ≤2. The bad event square root is ≤2 exp(−L/8), and A^-1≤240 L^(3/2). Now exp(L/8)≥(L/8)^3/6 bounds this by a constant times exp(8R+6)/√L. The subtracted target φ(z) times omitted normalized origin weight is bounded the same way, since ρ_j(0)≤40. The sum of these constants is <exp(20000), giving the claimed disk bound.

## Derivatives, activating branch and all seams

On [0,512] the circles of radius 1 lie in the disk |z|≤513. Cauchy yields each ordinary derivative error through order two <exp(−4096) at L≥exp(50000); include factor 2 for the second derivative. On this interval φ≥exp(−512), |φ′|≤3, |φ″|≤5 and |φ′/φ|≤1. The disk error therefore gives relative log-derivative errors bounded by 10 exp(1024) exp(−4096) for the first and 42 exp(1024) exp(−4096) for the second (use r≥φ/2 and sum of first log-derivative magnitudes ≤3). Consequently both the slope 1+z(log rλ)′ and curvature z(log rλ)′+z²(log rλ)″ differ from their limits by less than 1/10. Limit slope ≥2/3 on [0,1], so native V>0 there. Limit curvature ≤−7/9 on [1,512], so C<0 there as needed.

For X≤1/2 and z=λX/2≥512, t=λ√(1−X)≥10000 and tX≥1024/√2>512. The entirely analytic moving-left Gamma ratio bound in [the effective moving-left proof](EFFECTIVE_MOVING_LEFT.md) therefore gives strict curvature, including the seam z=512. For X≥1/2 use the effective entire right-half result in [the effective bounded-right proof](EFFECTIVE_BOUNDED_RIGHT.md), which applies already at λ≥10^28. Thus all X∈(0,1) are covered; V has strict opposite endpoints by the positive zero mode, and Δ≥13λ²/200 by mode 1. The audited native two-switch integration factor and physical confluent TP3 transfer complete the stated huge-source result. No finite numerical experiment or public write.