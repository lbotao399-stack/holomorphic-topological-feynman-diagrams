# Sharp positive-moment envelope for the finite odd antipodal cubic

Use the actual finite odd antipodal d=1 tree and exact raw cubic identity of [the earlier finite curvature bound](FINITE_MOMENT_LOWER.md). This note optimizes the two positive angular expectations over their first two size-biased moments, and constructs a distinct N15 configuration newly excluded by the sharper bound. Negative levels may be arbitrarily distinct. This is a cubic obstruction, not a fifth theorem.

## Exact two-atom moment dual

On the positive size-biased probability law α_i t_i/m let T=t_i, μ=E T=P₂, ν=E T²=P₃. Define f(t)=√(1+t²) and g(t)=t√(1+t²). Then f'''(t)=−3t/(1+t²)^(5/2) and g'''(t)=3/(1+t²)^(5/2). With b=ν/μ and ρ=μ²/ν, the auxiliary law with masses 1−ρ at zero and ρ at b has the same μ,ν. Let H_F be the quadratic Hermite interpolant to F through F(0) and tangent at b. For t≥0, the Hermite remainder is F'''(ξ)·t(t−b)²/6. Thus f≤H_f and g≥H_g throughout that half-line. Averaging the quadratics over the two laws gives the simultaneous optimal bounds
E_+ f(T) ≤ 1+ρ(f(b)−1),    E_+ g(T) ≥ μ f(b).
They are optimal among laws on [0,∞) with those moments, since both attained by the same auxiliary law. For actual strictly positive size-biased support they are strict unless that support is constant: the auxiliary zero atom is not an actual positive slope. The first bound sharpens concavity in T² (its right side is ≤√(1+ν) by concavity on the two-atom law), and the second improves both lower bounds ν and μf(μ) when variance is positive.

A further exact refinement is available if all positive slopes are known at least L>0. Replace the touchpoint zero by L, set b=(ν−Lμ)/(μ−L) and ρ=(μ−L)/(b−L), and use the same Hermite remainder (t−L)(t−b)². Then the respective upper/lower are (1−ρ) f(L)+ρ f(b) and (1−ρ) g(L)+ρ g(b), with the same optimality on [L,∞). If μ=L the distribution is constant. No maximum-slope assumption is needed for these optimal moment envelopes.

## Signed cubic lower bound

On K₁ balance let m denote the common weighted positive/negative magnitude, negative total shape n, negative mean N=m/n, and let V_−=Σ_− α_i(w_i−N)². The convex negative contribution estimates from the preceding note remain:
S_(m²)−2S_(um) ≥
m[P₂+N+2(f(N)−1−ρ(f(b)−1))]+V_−;
2S_(u m²)−3S_(m³) ≥
m[N(2f(N)+3N)+2P₂ f(b)−3P₃].
Indeed the positive terms are respectively m[P₂−2E f(T)] and m[2E g(T)−3P₃]. For the negative terms use f_−(w)=w²+2w f(w), f_−″≥2 for the variance gain, and convexity of w² f(w),w³ for the other Jensen bound. Add A+2 to the first right side to form B_new and call the second T_new. Then the exact raw cubic obeys
(A)_3 K₃ ≥ B_new S_u + T_new.
If only a magnitude-free estimate on S_u is wanted, replace it with max(A,2m) when B_new≥0 and A+2m when B_new<0. This uses the actual signed finite formula and the exact balance; it makes no asymptotic high-slope assumption.

## Exact distinct configuration separated by the two bounds

Take N15,A=7, four positive slopes [11/2,149/100,3/2,151/100] with shape 1/2 each; their weighted first mass is m=5. Negative slopes are −1 with direct shape 3/2 and −(1+j/100), j=−4,−3,−2,−1,1,3,6 with subdivided shape 1/2. They are all distinct, n=5,N=1 and exact balance holds. Exposed +i is direct and −i subdivided. The positive data are μ=185001/50000, ν=1765009/100000 and V_−=19/5000.

For comparison, compute B_old,T_old from the full earlier finite curvature bound in [the earlier finite curvature bound](FINITE_MOMENT_LOWER.md) (including its positive variance gain, max(P₃,P₂u(P₂)), and negative variance). Even using the exact actual S_u rather than a coarse lower bound, B_old S_u+T_old∈(−8,−7), so that certificate does not decide the sign. In contrast B_new>0, and **10 B_new+T_new∈(10,11)** by exact rational intervals; 10≤S_u. To replay use the fractions above, b=ν/μ, ρ=μ²/ν, and 96-bit outward rational sqrt intervals as in the earlier exact certificates. For the old positive variance use max slope P=11/2, so its denominator is 4u(P)^3, and S_u is the direct sum over the twelve displayed slopes. Exact rational comparisons also certify P₂u(P₂)<P₃ for the old max. Approximate diagnostics (not decisions) are old −7.50361 and new +10.70819. Hence actual K₃>0, independently of any bounded-scale numerical tune search.

The physical odd ℓ and direct chord are nonzero, so after K₁ balance this cubic obstruction leaves a preceding physical pole rather than a leading log. The result concerns optimized positive-moment bounds and an explicit strict enlargement of the certified excluded region, not a global N15, fifth-moment, or differential-rank claim.
