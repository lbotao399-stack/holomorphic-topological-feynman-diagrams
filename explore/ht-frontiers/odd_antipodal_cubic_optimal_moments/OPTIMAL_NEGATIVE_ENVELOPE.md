# Optimal negative finite-moment envelope for the odd antipodal cubic

Use the actual finite odd antipodal d=1 tree and the exact signed cubic identity in [the finite moment lower bound](FINITE_MOMENT_LOWER.md). This note gives the exact simultaneous lower envelope of both negative angular kernels from mean, variance, and a support floor, and a physically distinct N15 example that the prior negative variance estimate could not certify. It is not a fifth or homogeneous sign theorem.

## Exact negative moment problem

Let the negative magnitudes W be distributed with ordinary Dirichlet shape weights α_i/n, where n is total negative shape. Write μ=E W, ν=E W² and assume known support W≥L≥0. For μ>L set
b=(ν−Lμ)/(μ−L),   ρ=(μ−L)/(b−L).
The auxiliary two-point law with masses 1−ρ at L and ρ at b has exactly the same μ and ν, and b≥μ. If μ=L the law is constant. If an upper cap H is also known, feasibility gives E[(W−L)(W−H)]≤0, so b≤H and the extremizer remains admissible.

The two exact negative angular kernels are
f_−(w)=w²+2w√(1+w²),   g_−(w)=2w²√(1+w²)+3w³.
Let u=√(1+w²), r=w/u. Direct differentiation gives
f_−'''(w)=6/u⁵>0,
g_−'''(w)=18+6r(4−3r²+r⁴)>0
for w≥0. For either kernel F, interpolate quadratically through F(L) and tangent at b. The Hermite remainder is F'''(ξ)(w−L)(w−b)²/6≥0. Thus the interpolating quadratic is a global lower bound on the support, and averaging gives the simultaneous exact envelopes
E f_−(W) ≥ (1−ρ) f_−(L)+ρ f_−(b),
E g_−(W) ≥ (1−ρ) g_−(L)+ρ g_−(b).
They are optimal from the stated moments/support, even with a feasible upper cap, because the same auxiliary law attains both. For nonzero variance equality requires all actual negative magnitudes belong to {L,b}; a third distinct negative level makes both inequalities strict.

This improves the prior negative f_− lower bound f_−(μ)+Var(W) (strong convexity f_−″≥2) and g_− Jensen lower bound g_−(μ): apply those bounds directly to the auxiliary two-point extremizer. Both improvements are strict for positive variance, since f_−″>2 away from zero and g_− is strictly convex on nontrivial nonnegative intervals.

## How it enters the physical cubic

Retain m as the common weighted first magnitude at exact K₁ balance, A as total inactive shape, and P₂,P₃ as the positive size-biased first and second moments. Let P_f be the optimal upper of E_+√(1+T²), P_g the optimal lower of E_+[T√(1+T²)] from [the positive envelope](OPTIMAL_POSITIVE_ENVELOPE.md), using the actual positive support floor if known. Then the exact raw cubic obeys
(A)_3 K₃ ≥ B S_u+T,
B=A+2+m(P₂−2P_f)+n[(1−ρ)f_−(L)+ρ f_−(b)],
T=m(2P_g−3P₃)+n[(1−ρ)g_−(L)+ρ g_−(b)].
The sign-aware lower substitution for S_u is max(A,2m) for B≥0, and A+2m for B<0. This algebra is entirely at the original finite slopes, with no high-scale limiting argument.

## Exact distinct N15 point beyond the former negative variance test

Use the four positive subdivided slopes [123/20,191/150,77/60,97/75], all of shape 1/2. Their sum is ten, so m=5. Use one inactive direct negative magnitude 1/5 (shape 3/2) and seven subdivided negative magnitudes 47/35+j/1000, j=−3,…,3. They give n=5, μ=1 exactly, and all twelve inactive circle pins are distinct. Exposed +i is direct and −i subdivided. The signed physical odd prefactor and direct chord are nonzero.

The exact positive moments are P₂=641453/150000 and P₃=215054893/9000000. Using their actual positive floor 191/150, the positive Hermite second atom and its weight are 276746473/45045300 and 22545322801/36564798500. The negative second moment is ν=22300049/17500000; with floor 1/5 its second atom and weight are 18800049/14000000 and 11200000/16000049.

Here are strict directed comparisons. Keep the optimized positive **floor-aware** bounds fixed in both calculations. In the old calculation substitute f_−(μ)+Var(W) and g_−(μ) on the negative side and even use the exact S_u of the twelve actual slopes. That lower bound lies in (−4,−3), so it does not decide the sign. In the new one use the exact optimal negative bounds above, B>0, and only S_u≥10; then 10B+T lies in (17,18). Reproduce the comparisons using 96-bit outward rational sqrt brackets for f,g evaluated only at the given rational atoms/slopes; use integer cross products for the interval signs. Independent exact rational [replay](check_negative.py) passed the directed example and verified both symbolic derivative identities; readable diagnostics were former −3.9254584 and new +17.1532329. Thus actual K₃ is strictly positive in this distinct balanced example, and the d=1 signed cut retains its preceding physical pole, not a leading logarithm.

This is a strict enlargement of the previously certified finite obstruction region and a sharp moment-dual result for the two negative kernels. It does not constrain arbitrary N15 geometry or assert a rank or fifth-moment theorem.
