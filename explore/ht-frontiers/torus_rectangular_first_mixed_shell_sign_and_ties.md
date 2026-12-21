# Exact first mixed-shell sign for every rectangular aspect, including axial ties

Fix Q=diag(1,b), b>0. The first mixed reciprocal shell consists of the four vectors (±1,±1), at λ=√(1+1/b). Its own physical-minus-real-Laplace-average coefficient is exactly
(π/(4√λ)) S_mix(b) ρ^(5/2)e^(−2πλ/ρ),   S_mix(b)=4(15+110b−61b²)/[27b(b+1)].
A zero coefficient means the term at this power vanishes; no next power is inferred there. The coefficient is positive for 0<b<b_* and negative for b>b_*, with the unique algebraic zero
b_*=(55+2√985)/61 ∈(1,3).
At b=1 this gives the independently known positive square coefficient, and b=4 recovers the negative √5/2 shell. The current conclusion is for the **entire first mixed shell** (two reciprocal pairs), not for all mixed shells.

## Exact two-pair algebra
For k=(1,1), labels (2,1), use orthonormal a=(2√b,b−1)/√(b+1), b_source=(√b,b)/√(b+1), d′=((b−1)/√b,−2)/√(b+1). The distinct-label second formula gives, after adding m2,
S_21=(10b/9+12b²−110b³/9)/[b²(b+1)].
Exact rational replay `torus_rectangular_mixed_shell_sign_replay.cjs` scales out all square roots and computes the numerator, known to have degree≤5 (quadratic distances, multiplier derivatives of degree≤2 and quartic variance). Six exact rational nodes certify all coefficients; the degrees 4 and 5 vanish identically. For k=(−1,1), labels (0,1), take active b=(t,α), transverse a=(0,β), d′=(−1/t,0), with t=√b/√(b+1), α=b/√(b+1), β=√(b+1). The zero-label formula including m2 is 38/27+(10β²−6α²−4αβ)/(9t²)=86/27+10/(9b), always positive. Their sum is S_mix as displayed. The offaxis (2,1) pair can be negative even when the two-pair sum is positive; summing both is essential. Ordinary Abel center, modewise real lateral-average subtraction, and strict farther-shell contour estimates are the same as in earlier exact shell calculations.

## Exact ties with a short-axis multiple
The first mixed length ties a short multiple at b=N²−1 or b=1/(N²−1), N≥2. For b=N²−1≥3, the tied vertical multiple is positive at lower ρ power (ρ^1.5), while the mixed coefficient is negative at ρ^2.5, so the combined leading sign is positive. For b=1/(N²−1)≤1/3, the tied horizontal multiple is negative at the same ρ^2.5 power, but the mixed contribution outweighs it. Indeed the relative combined coefficient equals
S_mix−122/27 = [60+318b−366b²]/[27b(b+1)] >0 on 0<b≤1/3.
No other reciprocal vectors share those radii: any nonunit mixed indices are strictly longer and the mixed length is below twice the long-axis unit length. The root b_* is not an axial tie, so at b=b_* it is a genuine first mixed-shell prefactor cancellation after exact subtraction of shorter shells, not interference with another mode.

## Controlled detuning near each tie (optional local consequence)
For a fixed upper tie B*=N²−1 retain the Nth vertical multiple and first mixed shell after exact removal of the same finite set of shorter pairs at neighboring shapes. Let λ_*=N/√B*, C_v=5π²√λ_*/9 and C_m=−π S_mix(B*)/(4√λ_*)>0. Uniformity of the retained two-shell estimates and strict farther gap give a unique simple correction crossover near this tie with
b_crit=B*−(N√B*/π)ρ[log(1/ρ)+log(C_v/C_m)]+O(ρ²log²(1/ρ)).
Indeed λ_v−λ_mix=(N−√(b+1))/√b and its derivative at B* is −1/(2N√B*); the positive vertical mode has the lower algebraic power, explaining log detuning. Correction negative below and positive above for small ρ in a fixed local interval.

For a fixed lower tie B*=1/(N²−1), retain horizontal N and mixed shell. Both have the same algebraic power. At the tie their magnitudes satisfy C_m/C_h=S_mix(B*)/(122/27)>1. The unique simple crossover is instead
b_crit=B*−(N B*²/π)ρ log(C_m/C_h)+O(ρ²),
because λ_mix′(B*)=−1/(2B*²N) and one solves (2π/ρ)(λ_mix−N)=log(C_m/C_h). The correction is negative below and positive above. These are local results for each fixed N, not uniform as N→∞ or assertions about later mixed shells. At either tie any originally shorter pair is subtracted exactly (all its circle modes and thresholds), and the two retained saddle expansions have smooth factored O_C¹(ρ) errors, as in the earlier shell transition analysis.

The corrected horizontal-axis relative constant is −122/27. The zero-label mixed pair is unchanged: its transverse source is a, so the potentially omitted term is proportional to d·a=0.
