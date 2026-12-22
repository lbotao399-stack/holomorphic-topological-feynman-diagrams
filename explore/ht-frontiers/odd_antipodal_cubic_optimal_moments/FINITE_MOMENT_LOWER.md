# Positive-moment convexity obstruction for the odd antipodal cubic tune

Work in the same actual finite-scale odd antipodal d=1 tree as [the max-slope check](../ODD_ANTIPODAL_CUBIC_SLOPE_RATIO_OBSTRUCTION.md). Let slopes have K₁=0 and both signs, weighted total shape A, common weighted magnitude m>0, negative shape n and negative mean magnitude N=m/n. Write
P₂=S_(2,+)/m, P₃=S_(3,+)/m, r=P₂/N, q=P₃/N²,
where the positive moments are weighted sums S_(j,+)=Σ_+ α_i t_i^j, t_i>0. (The ratio q here is not the simplex quadratic.) The exact raw signed cubic is
(A)_3 K₃=(A+2)S_u + (S_(m²)−2S_(um))S_u+2S_(u m²)−3S_(m³),
u_i=√(1+m_i²). This note strengthens the previous maximum-slope criterion and gives a distinct physical N15 obstruction it did not detect.

## A moment-only angular region

Use the size-biased positive probability weights α_i t_i/m. Under them E[t]=P₂ and E[t²]=P₃. Concavity of √(1+s) implies E_+[√(1+t²)]≤√(1+P₃). The negative convex function f_−(w)=w²+2w√(1+w²) gives the same Jensen lower bound as before, m[N+2√(1+N²)], at the ordinary negative weighted mean. Therefore
S_(m²)−2S_(um) ≥ m L_c,
L_c=P₂+N+2(√(1+N²)−√(1+P₃)).
Using 1-Lipschitz continuity of s↦√(1+s²) on nonnegative s gives L_c≥N Λ, where
Λ=r+1−2(√q−1)_+.
The final cubic term is at least mN²(5−q): use u≥|m_i| on each sign and Jensen for the negative third moment. If Λ≥0, multiply the middle bound by S_u≥2m; hence
(A)_3 K₃ ≥ (A+2)S_u + m N²[5−q+2 n Λ].
In particular if Λ≥0 and the final bracket is nonnegative there is no finite cubic tune, regardless of absolute slope scale or negative-level spacing.

This criterion contains the older maximum-only obstruction. For R=max_positive t/N, one has q≤R² and r≥q/R. If q>1, putting v=√q≤R gives Λ≥v²/R+3−2v ≥3−R (the function decreases on v≤R); if q≤1 then Λ≥1. Thus whenever the former R-only criterion applies, the moment conditions also hold. The refinement can exclude points that pass the former necessary max test.

## Finite curvature margins and equality

The preceding proof has useful strict margins. Let P=max_positive t. Since f(s)=√(1+s) has f″(s)≤−1/[4(1+P²)^(3/2)] on [0,P²], its size-biased Jensen upper bound improves by Var_+(t²)/[8(1+P²)^(3/2)]. Moreover E_+[t⁴]≥P₃³/P₂² from two applications of moment log-convexity. On the negative side f_−″≥2 everywhere, so the Jensen lower bound improves by the ordinary weighted negative variance Σ_− α_i(w_i−N)². Therefore the exact middle coefficient is bounded below by
D_c=m L_c + m P₃²(P₃/P₂²−1)/[4(1+P²)^(3/2)] + Σ_− α_i(w_i−N)².
For the last coefficient use convexity of w²√(1+w²) and w³ for the negative expectation and of t√(1+t²) for the positive size-biased expectation; also t√(1+t²)≥t². This gives the stronger signed lower bound
T_c=m[N(2√(1+N²)+3N)+2 max(P₃,P₂√(1+P₂²))−3P₃].
The convexities follow directly by differentiation; w²√(1+w²) has positive second derivative for w≥0. Thus a practical finite-scale lower bound valid even if Λ<0 is
(A)_3 K₃ ≥ T_c + (A+2+D_c)·[ max(A,2m) if A+2+D_c≥0; A+2m otherwise ],
using max(A,2m)≤S_u≤A+2m. A positive right side rules out cubic tuning.

The unrefined positive Jensen equality requires all positive slopes equal on the positive support, and the negative Jensen equality all negative magnitudes equal. The displayed variance gains are strictly positive on either corresponding nonconstant support. Also √(1+s²) is strictly 1-Lipschitz between different finite nonnegative arguments, and u>|m_i| for every finite slope; the simpler nonnegative-bracket condition never gives a borderline zero because (A+2)S_u>0. These facts distinguish equality in the inequalities from actual K₃=0.

## Exact distinct N15 point outside the old excluded region

Take four positive subdivided slopes 3,11/5,23/10,5/2, all of shape 1/2. Their common weighted positive mass is m=5. For negative magnitude mean N=1, use the inactive direct slope −1 (shape 3/2) and seven subdivided slopes −(1+j/100), j=−4,−3,−2,−1,1,3,6. These offsets sum to zero, so n=5 and exact balance holds. All twelve inactive pins are distinct and on the requisite open semicircle in circle coordinates; exposed +i is direct and −i subdivided. The exact normalized ratios are r=1269/500, q=818/125, while R=3 exceeds the former maximum threshold √60−5. Since √q<64/25,
Λ>209/500,   5−q+2nΛ>659/250.
The new moment criterion therefore certifies K₃>0 at this actual finite point, and in a balanced open neighborhood by strictness. The odd physical height factor and direct chord remain nonzero; with K₁=0 the ensuing nonzero cubic term produces a physical pole, not a leading log. No claim of universal N15 obstruction, fifth sign, or differential rank is made.
