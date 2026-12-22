# Weighted relative left disks: sufficient for full λ≥10^16

For the positive linked fixed-source physical elasticity, the explicit sufficient full-source threshold is λ≥10^16. This combines the [existing moving-left guard](EFFECTIVE_MOVING_LEFT.md) with the present left endpoint estimate and the [weighted right-half bound](EFFECTIVE_WEIGHTED_RIGHT_1E16.md). All constants below are analytic. The finite corridor above the separately verified compact range remains open.

Let L=λ/2≥5·10^15, φ(z)=exp(−z)(1+2z), and rλ(z)=Σ u_jρ_j(z/L)/Σ u_jρ_j(0) as in the earlier relative proof. For each center x0∈[0,512] take the disk radius d=(1+x0)/4. Throughout these disks |z|≤641 and Re z≥−1/4, with |1+2z|≥1/2+(3/2)x0. For good j∈[L/2,2L], w=jz/L satisfies |w|≤1282, B=1+|w|≤1283, B/|1+2z|≤3, and √j≥5·10^7. The nonzero range excludes the pole at z=−1/2 and z² times Cauchy factors will now be uniformly bounded.

## Sharper relative mode bound

In the authenticated exact left Laplace formula set κ=w/(2j−w), β=|κ|≤|w|/j. Under the normalized L_m(0) law s_L=2√(A B_gamma) with independent Gamma shapes j+(m+1)/2 and m/2. Use the more economical Young parameter η=1/[10(j+1)]:
 2β s_L ≤ η A+4β² B_gamma/η.
For these j and w the first Gamma mgf log is <1/8 because (j+5/2)η/(1−η)<1/8; the second is <1/8 because 4β²/η≤80·1282²/j and the Gamma shape ≤2. Thus E exp(2β s_L)<e^(1/4)<2. Also E[s_L²]≤8(j+5/2)≤9j. Cauchy–Schwarz then gives |L_m(κ)/L_m(0)−1|≤5|w|/√j<1/100, a factor 20 better than the earlier sufficient constant.

Write the mode numerator normalized by L4(0) as
 U=a0 L4(κ)/L4(0)+a1 L3(κ)/L4(0)+a2 L2(κ)/L4(0).
Use |a0−(1+2w)|≤40B²/j≤B/√j, |a0|≤3B, |a1|≤12B, |a2|≤10B, all by the exact polynomial formulas (for the a1 bound 4N|κ|²≤|w| and (2N+1)|κ|≤5|w|). With L3(0)/L4(0)≤2/√j and L2(0)/L4(0)≤2/j, this gives |U−(1+2w)|≤(50+15|w|) B/√j: the a2 cost 40B/j is at most B/√j. Dividing by 1+2L3(0)/L4(0) costs at most another 8B/√j. Define E=(j+2)log(1−w/j)+w by its analytic germ. The fixed series bound |E|≤8B²/j implies |(1+κ)²e^E|≤101/100 and |(1+κ)²e^E−1|≤12B²/j. The latter applied to 1+2w costs at most B²/√j since √j≥24B. Therefore
  |ρ_j(w/j)/ρ_j(0)−exp(−w)(1+2w)| ≤ 60 B² |exp(−w)|/√j.

## Exact source tilt and good/bad mixture errors

Use ν the even-conditioned Poisson(2L) in N=2j, π its exact native origin tilt by ρ_j(0), δ=1−j/L, x=Re z. The previously checked origin and Chernoff bounds give dπ/dν≤30000 on good [L/2,2L] and E_good δ²≤30000/L, so sqrt≤2.5·10^-6. For every |s|≤2564 the exact ν mgf is e^s cosh(λe^(−s/λ))/coshλ<2, using e^(−s/λ)−1+s/λ≤(s/λ)^2. Hence E_good exp(4xδ)≤60000. The real exponential straight-line difference and Cauchy–Schwarz give
 E_good exp(2xδ) ≤1+2|x| sqrt(E_good δ²) sqrt(1+E_good exp(4xδ))<2.
Consequently E_good exp(xδ)<1.5 and E_good[|δ|max(1,exp(xδ))]<5·10^-6.

Divide the native mode bound by |φ(z)| and sum. Since B/|1+2z|≤3, its error is ≤180·1283·1.5/(5·10^7)<.007. For replacement of φ(w) by φ(z), use exact φ(w)/φ(z)=exp(zδ)[1−(2z/(1+2z))δ], |2z/(1+2z)|≤3, and straight-line exp bound. This gives at most (641+3)·5·10^-6<.0033. Bad index contributions are <2·10^-10 exactly as in the earlier relative note, using R=641 in the positive Bernstein bound (N+4)exp((2N+6)R/L), even-Poisson Chernoff, and |φ(z)|≥(1/2)e^-641. L≥5·10^15 already makes the remaining exp(8R+6+641−L/16) smaller than e^-100; the other exp(−L/16) absorbs the polynomial by the cubic Taylor bound. Thus |rλ/φ−1|<.011 on every disk.

## Relative Cauchy eliminates the z² loss and closes the seams

Let E_rel=rλ/φ−1. At its disk center x=x0, Cauchy yields x|E'_rel|≤4·.011, x²|E''_rel|≤32·.011, since x/d≤4. Consequently each log-slope error is bounded by (4·.011)/(1−.011)<.045 and the log-curvature error by
 [4·.011+32·.011]/(1−.011)+[(4·.011)/(1−.011)]² < .41.
The limiting slope is ≥2/3 on 0≤z≤1, so the true V>0 there and curvature is irrelevant. The limiting curvature is ≤−7/9 for 1≤z≤512, so the true C<0 there. The limiting formulas are S=1+z(1−2z)/(1+2z), T=z(1−4z−4z²)/(1+2z)^2, exact ordinary relative log derivative formulas as in the previous note.

For X≤1/2 and z=λX/2≥512, t=λ√(1−X)≥10000 and tX≥1024/√2>512, so the effective moving-left guard overlaps. For X≥1/2, the improved weighted-right proof gives strict curvature already at λ≥10^16 (moving t≥10^8, bounded y=t²≤10^16). Hence every X∈(0,1) is covered at λ≥10^16, with strict V endpoint signs and Δ>0. By the audited native integrating factor and physical confluent TP3, there is exactly one global simple fixed-source peak. No conclusion for the finite (24,10^16) gap or full signed carrier.