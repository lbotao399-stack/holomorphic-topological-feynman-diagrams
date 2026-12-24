# Exact second left endpoint coefficient and finite-pin escape correction

Use the same regularly normalized corrected physical source F_s, z=1/b, k=t/(1+t), q=(1+z)k, s=−ξ, and S(s)=sF_s(−s). The exact second differentiated coefficient on the full separated domain is

`K_2 = 6 (1−k)^2 (1−q) W(z,k)/√π,`
`W(z,k) = 13k²(z²−1) + k(−31z²+42z−5) + 12z²−21z+6.`

This follows by expanding the corrected x-integrands through two Taylor orders at x=0 in the incomplete-exponential derivative formula. In the notation of the normalized pin-boundary proof, the coefficient is the exact signed sum of Γ(j+5/2)/π times the x² Taylor coefficient of A_j. The standalone symbolic replay reconstructs all physical contact weights and verifies the displayed factorization. No phase chart or prior numerical asymptotics are needed.

## Exact sign boundary on the entire physical pin domain

The prefactor is strictly positive. At fixed z<1, W is strictly concave in k and has endpoint values

`W(z,0)=3(4z²−7z+2),   W(z,1/2)=(1−z²)/4>0.`

Write z_*=(7−√17)/8 and b_*=(7+√17)/4. For b≥b_*, the endpoint values are nonnegative and strict concavity gives K_2>0 at every separated pin. For 1<b<b_*, the k=0 value is negative; strict concavity with the positive k=1/2 value gives exactly one simple threshold k_*(z), negative below it and positive above it. The threshold is strictly increasing in z, hence strictly decreasing in b after the t conversion: at any fixed 0<k<1/2, W is at most quadratic in z, with W(0,k)=−13k²−5k+6>0 and W(1,k)=6k−3<0, so its in-interval crossing has W_z<0. At the threshold W_k>0 by the preceding concavity. These signs also give analytic dependence and the endpoint limits k_*→0 as z↓z_* and k_*→1/2 as z↑1.

At the latter endpoint, let α=1−z, β=1−2k. The polynomial expansion is
`W = α/2−3β−α²/4+3αβ + O((|α|+|β|)^3)`
on the zero branch; the missing β² coefficient vanishes exactly. Hence β_*=α/6+α²/12+O(α³). In terms of h=b−1, the actual pin threshold obeys
`(1−t_*(b))/(b−1) = 1/3−2h/9+O(h²).`
This threshold is for the second left endpoint coefficient alone, not C=0 or a finite-phase multiple root. In particular the independently known exact lower C=0 crossing, whose ratio is 1/3+1/(3 log(1/h))+O(log(1/h)^(−2)), lies strictly on the K_2<0 side for small h.

## Uniform next correction to an actual isolated escaping root

Over a compact subset of separated pins, approach C=0 on the C>0 side. The unique sufficiently far negative root, if written s=−ξ, obeys the uniform exact-gauge expansion

`s = (2K_1/C)^2 + W(z,k)/[4(1−z)(1−2k)] + O(C²).`

Indeed K_1 is uniformly positive there. With u=s^(−1/2), d=C/(2K_1), and β=−K_2/(3K_1), the established endpoint equation S=0 reads u=d+βu³+O(u⁵), uniformly. The known u/d→1 and one substitution into this identity give u=d+βd³+O(d⁵), then s=d^(−2)−2β+O(d²). The displayed correction is exactly 2K_2/(3K_1). This includes the vanishing correction when W=0 and does not claim uniformity through the collision pin where K_1 vanishes. The separate joint small-h result handles its degenerating K_1 on the appropriate scaled chart.

The exact symbolic replay requires only Python/SymPy, with no numerical root sample.

## Strict positive finite escape correction along the entire upper C=0 curve

For b>b_C, let t_C^+(b) denote the exact upper crossing from C>0 to C<0. Then W and K_2 are strictly positive at this crossing. If b≥b_* this holds at every physical pin by the preceding polynomial sign classification. For the remaining ratios, b_C<b<b_*<3, use the single exact witness k=9/20, equivalently t=9/11, on the fixed compact interval z∈[1/3,2/3] containing all these z. At its right edge W(2/3,9/20)=1/48, and W_z(z,9/20)=(273/200)z−21/10<0 throughout [0,2/3]. Thus W is positive for the entire witness, and its unique k crossing, when present, is earlier.

The independent rational witness replay proves C>0 at k=9/20 for every z∈[1/3,2/3]. In the normalized C expression it expands the (1−qx)^(−5/2) factor through degree 110 (q≤3/4), computes the resulting arcsine moments exactly, and checks four contiguous univariate Bernstein charts. The minimum rational lower margin exceeds .06654683 and the uniform remainder is below 1.675×10⁻⁶. Since the upper C crossing is unique and oriented downward, it occurs strictly after this witness. There W remains positive, which proves the claimed strict sign on the entire upper curve, with no chart required beyond b=b_*.

Consequently the additive rational shift in the actual finite-pin escape formula is strictly positive at every finite point of that upper crossing. This does not identify the shift's sign on the entire lower C curve, or claim uniformity at its pin collision endpoint.

## Opposite strict signs on both complete C=0 curves; tiny exact verifier

For the lower exact crossing (every 1<b<7/5), K_2 is strictly **negative**. Use h=b−1 and the explicit witness rail t=T(h)=1−h/3−h²/8. The short symbolic Bernstein verifier shows W/h²<0 along this rail, so it lies before the unique K_2 crossing. To show C>0 on the same rail without resolving its logarithm numerically, use the [established exact row](../../../subject/foundations/nonlaman/mixed_four_terminal_all_ratio_constant_classification.md) sign(C)=−sign(A+B m(q)). Let K and E be the complete elliptic integrals of first and second kind in parameter q; E/K=1−q m(q). There is a simple strict inequality E/K>√(1−q) for 0<q<1. To see it, pair angles θ and π/2−θ; the two values u=1−q sin²θ and v=1−q cos²θ satisfy uv≥1−q, with strict inequality in the interior. The pointwise identity √u+√v=√(uv)(1/√u+1/√v) and positive integration prove the bound.

The short verifier then gives simultaneously B/h²>0, (1−q)/h>1/3, and (qA+B)/B<9h/10 on every 0<h≤2/5 of the witness rail. The first two and 81·(2/5)/100<1/3 imply E/K>9h/10. Therefore q(A+B m)=qA+B−B E/K<0, so C>0. The lower C crossing rises from negative to positive, hence is strictly earlier than the rail and has W<0, as asserted. This argument covers arbitrary small h with no explicit asymptotic cutoff needed.

The positive upper sign also admits a shortcut independent of the optional rational degree-110 witness. The previously proved upper C crossing always has t>4/5, i.e. k>4/9. For b_C<b<b_* we have z<2/3, and the short verifier gives W(2/3,4/9)=4/729 and monotone decrease of W(z,4/9) on [0,2/3]. Thus W already is positive at k=4/9 and remains so after its unique threshold. For b≥b_* its sign was positive at every physical pin. Consequently the exact finite-pin escaping phase correction is negative on the whole lower curve and positive on the whole upper curve. The two signs are strict at every separated pin on the corresponding curve; neither statement overrides the different powers at collided boundaries.

[Exact physical coefficient replay](verify_full_second_left_tail_coefficient.py), [short exact checker of both signs](verify_full_second_left_tail_both_constant_signs.py) and [independent upper witness replay](verify_full_second_left_tail_independent_upper_witness.py).
