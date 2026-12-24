# Sharper rigorous all-center broad onset for the two original opposite-DD labels

For the same actual original opposite DD labels and exterior, the previous all-center sufficient onset 10^20 is reduced to
   L/A ≥ 3·10^10.
The improvement uses direct control of the full native tail by an integrable time factor, not a numerical fit or a sharp cutoff with a conservative complement. This is still only a sufficient threshold. It neither claims a sign for every displaced moderate-width marker nor improves the NN onset.

## Reciprocal signed remainder, with no time cutoff

Let v=1/w≤1/4, and use previous notation z=√l, t=1−z², y=tR/(1+t²R), c=1−2y, G=4ly/t+4y(1−y), β=P/α=1+4ly/t. Put ζ=βv². Recall exact reciprocal bare coefficient divided by v is 4c√G/(πD), D=(1+ζ)²−4c²v²≥3/4. For ζ≤1 its reciprocal satisfies |1/D−1|≤10ζ because |D−1|≤7ζ, and for ζ>1 use |1/D−1|≤1. In short |1/D−1|≤10 min(1,ζ).

The interpolated precision a ranges through [1+ζ−2|c|v,1+ζ+2|c|v], and every F₂ argument a/(1±v)² is at least (1−2v)/(1+v)²≥8/25. Its distance from 1 is at most 2ζ+10v, by |a−1|≤ζ+2v and (1−v)²≥9/16. Thus |F₂′|≤2 in this interval, and the difference of the summed ear expectation from its pin value 2F₂(1) is bounded by 8 min(1,ζ)+40v (also use absolute difference ≤2 if ζ>1). This retains the true Γ(2) interpolated ear average; the inequality holds for every interpolation parameter. With 4/π<32/25, D≥3/4 and ear ≤2, the normalized bare variation is bounded by √G[40 min(1,ζ)+69v].

The absolute Wick-to-bare *geometric* ratio, prior to multiplying either ear, is at most 4(β−1)v²/(1/2+βv²)≤8 min(1,ζ). It follows from the difference of squared inverse precisions and their a_±≥1/2+βv². The Wick ear itself is bounded by 2 and its pin term is zero. The normalized Wick absolute coefficient is consequently at most 28√G min(1,ζ). Combining these yields the conditional mixed variation bound 70√G[min(1,ζ)+v].

Now β≤5/t, √G≤3/√t, and the exact positive native density K(z,y)≤(5/6)(1−y). Thus ∫K√G≤5/2 and
   ∫K√G min(1,βv²) ≤ (5/4)∫₀^(π/2) min(1, 5v²/sin²θ) dθ
                         ≤ (45/8)v ,
using z=cosθ. For s=√5 v≤1 the integral is exactly arcsin s+s√(1−s²), which is ≤2s (its derivative is 2√(1−s²)); 2√5<9/2. The integrated mixed remainder is therefore ≤70(45/8+5/2)v. The active bare variation uses the same estimate with β=1, √G=√(1−q²)≤1, and q-law total 5/48, hence <10v. Consequently the full signed ratio density, relative to its exact negative cubic coefficient C∈{−52/693,−4/99}, obeys the explicit uniform Lipschitz remainder
   |w³ f(w)−C| ≤1150/w    (w≥4).
The scalar 1150 is rounded up from 2·70(45/8+5/2)+10. This is an explicit bound on the signed coefficient, not a statement about magnitude of an unfurled non-compensated integrand.

## Exact physical tail and uniform drift comparison

For w≥10^5 the bound gives f(w)≤−.028 w^−3 and |f(w)|≤.09 w^−3 using the exact C values. The exact original exterior map r(x)=Aρ(Ax)=(1/4)∫₀^(1/2) p_tent(s) f(|x|/s)ds/s, with ∫s²p_tent(s)ds=7/960, therefore yields for |x|≥R=50000,
   r(x)≤−|x|^−3/20000,  |r(x)|≤|x|^−3/5000.
The previous certified true constant mass ∫r<−1/40000 and the exterior tail bound imply that the compact integral over [−R,R] is <−1/50000 (the absolute omitted mass is at most 1/(5000 R²)). Its total variation is ≤(5/48)(73/120)<1/15.

Write h=L/A, q=ξ/A and γ=10^−9. For h≥3·10^10 and |q|≤γh², factor exp(−q²/h²) from the compact Gaussian contribution. The remaining exponent there has magnitude ≤2γR+R²/h²<.000101, so its exponential differs from 1 by <.000202. The compact error is <.000202/15<1/50000, and the tail is nonpositive, proving strict negativity. This controls centers of order h².

For |q|≥γh², possible positive compact mass contributes at most (1/15)exp(−q²/(4h²)), while the entire interval |x−q|≤h lies in the negative tail and contributes negative magnitude at least 2e^−1 h/[20000(|q|+h)^3]. Using |q|≥h, their ratio is at most
   10^5 |q|³ h^−1 exp(−q²/(4h²))
      ≤10^5 γ³ h^5 exp(−γ²h²/4).
The first expression decreases with |q| for |q|≥√6 h, and the last decreases for γh≥30. At h=3·10^10 it is <10^31 e^−225<1: e^225≥225^75/75!≥3^75>10^35, since 3^15>10^7. This signs the entire complementary center region at every such h. All numerical constants are exact inequalities, no numerical extrapolation was used, and there were no GitHub writes.

## Further strengthening using physical evenness: L/A ≥3·10^5

The explicit DD onset can in fact be reduced again to **L/A ≥300,000**, without changing the ratio-tail calculation. Use evenness of the signed physical density, and the absolute physical first moment bound, instead of bounding the compact Gaussian distortion by its maximum times total mass. From OPPOSITE_DD_NARROW_MARKER_NEGATIVE.md (explicit broad range addendum), ∫|x||r(x)| dx≤97/11520<.0085, so over the same R=50000 compact set, ∫x²|r(x)|dx≤425. Take γ=5·10^−5. For |q|≤γ h², after factoring exp(−q²/h²) the even compact Gaussian is exp(−x²/h²) cosh(2qx/h²). Its deviation from 1 in absolute value is bounded by
   x²/h² + (7/2)(2qx/h²)² ≤ [h^−2+14γ²] x².
Indeed |2qx/h²|≤2γ R=5, the function (cosh t−1)/t² increases for t≥0 by its positive power series, and cosh 5−1<e^5/2<(11/4)^5/2 < (7/2)·25. The first term uses 1−exp(−u)≤u; combining with e^−u≤1 gives the stated sum bound. Thus the compact signed error for h≥300000 is at most 425[h^−2+14γ²]<.000015<1/50000. The negative compact integral still wins and the remainder has negative sign.

For |q|≥γ h² use the identical drift-envelope argument as above: all geometric requirements |q|≥2R, |q|−h≥R and |q|≥h hold already at h=300000. The ratio estimate remains 10^5 γ³ h^5 exp(−γ² h²/4), decreasing from γh=15 onwards. At h=300000 it is smaller than 10^21 e^−56<1. To check the last comparison by small exact integers, e>5/2 gives e^56>(5/2)^55>90^11>10^21. Hence all real centers are covered at this smaller onset. This sharpening uses actual evenness and the exact shifted physical Gaussian, not stronger assumptions on the intermediate density sign.
