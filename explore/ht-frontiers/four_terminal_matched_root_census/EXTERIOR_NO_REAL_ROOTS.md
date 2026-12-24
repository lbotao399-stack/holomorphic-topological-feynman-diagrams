# No real roots at late time for width ratio at least twenty

For every finite width ratio \(b\ge20\), the pinned physical four-terminal amplitude is strictly negative on the whole real phase axis when time approaches 1 from below. One time cutoff works uniformly in this ratio range. The proof gives existence, not a numerical cutoff, and does not cover intermediate times. The \(t=1\) limiting angular kernel is used only as a comparison.

## Nonnegative compact and uniform far right
At k=1/2 write q_0=(1+z)/2, u=q_0x and F=(1−z)^2(1+z). The exact pinned polynomial coefficients reduce to
U0=F x²(x−1)(35u²−60u+24)/4,
U1=F x³(x−1)(u−1)(7u−6),
U2=F x⁴(x−1)(u−1)²,
U3=0.
For z∈[0,1/20], u≤21/40; the first quadratic is positive throughout, and all three nonzero coefficients are negative on 0<x<1. Hence H(ξ)<0 for every ξ≥0 at the limiting k, and for any fixed compact interval of nonnegative ξ this strict sign persists uniformly by compactness for k close to 1/2.

For uniform far right put e=1−2k≥0, λ=1/ξ and q=(1+z)k (uniformly bounded below one). Transform x=1−λu, xs=1−λv in G=e^−ξH; the kernel is e^−v, measure λ^(3/2)du dv/[π√u (1−λu)^(3/2)(1−qx)^(3/2)]. Exact U3 factorization gives U3(1)=−8e(1−k)²(1−z)³(1−q)², with O(eλu) variation. Its leading coefficient after multiplication by (ξs)^3 is −A e λ^−3/2, A=8(1−k)²(1−z)³√(1−q)/√π>0 uniformly. At k=1/2, U2 has endpoint expansion −(1−z)^4(1+z)(1−x)/4+O((1−x)²), so its leading contribution is −C(z) λ^1/2, C(z)=(1−z)^4(1+z)/[8√π(1−q_0)^(3/2)]>0 uniformly. Changing k in U2 costs O(eλ^−1/2); the same bound absorbs denominator changes. U1 is O(e+1−x) near x=1 and contributes O(eλ^1/2+λ^3/2); U0 contributes O(λ^3/2). Angular weights and s factors admit uniform first-order bounds on x≥1/2 by polynomial wedge moments, and x<1/2 contributes exponentially small. Thus
G=−A e λ^−3/2−C(z) λ^1/2+O(eλ^−1/2+λ^3/2).
The remainder is o of the sum of the two positive leading magnitudes uniformly for λ small, even when e is arbitrarily small or zero. Combine with the compact-phase sign to cover all ξ≥0.

## Far negative
At k=1/2, write ξ=−S, F_j(y)=∫₀¹(ys)^j exp(−ys)ds, V_j=(−1)^jU_j/x^j. Then S F_j(Sx)→ j!/x, dominated by that same bound. All V_j are O(x²) at this limiting k, uniformly in z in the box. Uniform dominated convergence (e.g. split at small x) gives
−lim_{S→∞} S H(−S) = (F/π)∫₀¹ x^(1/2)(1−x)^(1/2)(1−q_0 x)^−3/2 L(q_0x)dx,
L(u)=(15u²−24u+8)/4≥2−6u,
using exact sum of the j=0,1,2 endpoint moments. With the normalized probability weight on this last integral, h=E[x] satisfies 2h−1=q_0 E[x(1−x)/(1−q_0x)] by integrating the derivative of x(1−x) times its density. The quotient is ≤3/8 since (1+3q_0/8)²<3/2 when q_0≤21/40. Hence E[L]≥2−3q_0−9q_0²/8≥1471/12800>0 uniformly. All other factors stay bounded away from zero on the compact z interval, so the limiting far negative amplitude coefficient is strictly negative.

For k near 1/2, compare uniformly at all S≥1 by the globally exact pinned identities V0(0)=a_0,V1(0)=−2a_0,V2(0)=V3(0)=0, a_0=−32(k−1)²(2k−1)(z−1)=O(e). The constant pair a_0(F0−2F1) cancels in the angular-origin model x^−1/2 integrated on (0,∞), since ∫ y^−1/2 F_j(y)dy=2Γ(j+1/2). Actual angular weight minus this model is O(√x) near zero, integrable elsewhere; truncating the model at x=1 costs O(1/S). So the constant pair contributes O(e/S). The remaining V_j(x)−V_j(0) differ from their k=1/2 values by O(e x), and the angular weight changes relatively O(e) since q stays away from one; the universal F_j≤j!/(Sx) similarly bounds their changes by O(e/S). Thus S[H(−S;k,z)−H(−S;1/2,z)]=O(e) uniformly. The already strict limiting sign persists for S≥S_* and t>t_* after choosing the common parameters. The next step controls the intervening compact negative phases as well.


## Exact negative phase integral at the t=1 limiting angular gauge
Let z=1/b∈[0,1/20], k=1/2, q=(1+z)/2≤21/40, F=(1−z)^2(1+z)>0 and ξ=−S with S>0. Use the previously pinned exact boundary U0,U1,U2 factors (U3=0). Write u=qx, Y=Sx, W0=x^(1/2)(1−x)^(1/2)(1−qx)^−3/2, and
a=(35u²−60u+24)/4, b1=(1−u)(6−7u), c1=(1−u)^2,
L=a−b1+2c1=(15u²−24u+8)/4, R=(b1−2c1)/c1=(4−5u)/(1−u).
Integrating the uniform Schwinger parameter s exactly gives
S(−H)/(F/π)=∫₀¹ W0 [ L(1−e^−Y)+c1 e^−Y Y(R−Y)] dx.
This follows by integrating (a−b1 y+c1 y²)e^−y from 0 to Y after y=Sxs, with the original arcsine and x factors giving W0 after multiplication by S. No sign is taken before this integration.

For u≤21/40, R≥5/2 and 0<c1≤1. Pointwise,
c1 e^−Y Y(R−Y) ≥ −(1/4)(1−e^−Y).
It is nonnegative for Y≤5/2. For Y=5/2+w≥5/2 use e^(5/2)>10 (first five positive Taylor terms), so e^Y−1≥9+10w+5w²≥4Yw. This proves the bound even when the polynomial term is negative. The integral is therefore bounded below by ∫W_S (L−1/4), with W_S=W0(1−e^−Sx).

## Weighted mean bound gives a strict uniform margin
Write h=E_S[x] under normalized W_S. Integrate (x(1−x)W_S)' with its vanishing endpoint terms:
2h−1=q E_S[x(1−x)/(1−qx)]+(2/3) E_S[x(1−x) S/(e^(Sx)−1)].
The first quotient is at most 3/8 because x²−(1+3q/8)x+3/8 has negative discriminant for q≤21/40. The second is at most 1−x, using Sx/(e^(Sx)−1)≤1. Hence h≤5/8+9q/64, so qh≤37569/102400. The polynomial L is convex and decreasing on u∈[0,21/40]. Jensen gives E_S L(qx)≥L(qh)≥2545590403/8388608000, exceeding 1/4 by the exact uniform margin 448438403/8388608000. Thus
S(−H) ≥ c₀ ∫₀¹ W0(1−e^−Sx)dx ≥ c₁ min(S,1).
The last inequality follows by restricting x∈[1/4,1/2], where W0 has uniform positive lower bound and 1−e^−Sx≥(1−e^−1/4)min(S,1). Therefore −H(−S;k=1/2,z)≥c₂/(1+S) uniformly, including S=0 by continuity.

## Uniform physical perturbation
The exterior comparison above establishes |H(−S;k,z)−H(−S;1/2,z)|≤C e/S for S≥1, e=1−2k, uniformly z∈[0,1/20], via the exact paired constant cancellation against x^-1/2. This bound used no prior phase sign and holds on the entire S≥1 half-line. For 0≤S≤1 the angular kernel and its k derivative are uniformly dominated because q≤21/40, so error is O(e) by compact analytic comparison. Hence the strict uniform negative margin persists for all negative phases when t approaches 1 from below with a common cutoff t_*. The positive-phase proof above uses compact sign and uniform far-right asymptotics, and is unchanged. Both gauges differ from physical by positive factors only. No real zeros occur in the specified region; no exact numerical t_* asserted.


## Exact replay

From the repository root, install SymPy and run:

```sh
python explore/ht-frontiers/four_terminal_matched_root_census/check_exterior_no_real_roots.py certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json
```

The checker pins the source coefficients and verifies the exact polynomial factorizations, the moment bound, and the rational Jensen margin. The uniform comparisons and amplitude sign follow from the analytic inequalities above, not from sampling the real phases.
