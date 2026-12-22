# Quantitative thin-end sign transfer for skewed N4 fixed-aspect rays

For the actual N4 two-direct-pin triangle with a rear subdivided pin, write direct angles θ(q−1), θ(q+1), rear angle π, where q=φ/θ is fixed. Then the physical first-half coefficient A₀ is strictly negative uniformly for |q|≤1/4 and 0<θ≤2^−36. This quantifies the thin endpoint, not the remaining compact portion of the fixed-aspect ray. All normalized factors suppressed below are positive.

## Exact projective form and uncanceled coefficient

Set τ=θ/2, y_±=q±1, ℓ_±=1+cos(2τy_±), and ν_±=tan(τy_±)/τ. Use the exact projective identity for the original simplex, as in the original projective thin chart, with forward shape 3, rear shape 1/2 and probability Dirichlet(3/2,3/2) forward shares ζ. Define Y=Σζ_iν_i, R=Σζ_i/ℓ_i, ρ=R−1/2, P=∏ℓ_i^(−3/2), and
I_L=E FP∫_(−∞)^((1−R)/τ) (1−τu)^(L−7/2)(1−R−τu)^−1/2 (u²+Y²)^−L/2 du
for L=3,5. Thus in fixed common simplex normalization, P^−1τ⁴F=9I₅−τ²I₃, F=9J₅−J₃. This identity holds by the original projective change in the absolute-convergence strip and continuing the same radial exponent. In particular, the bounds below are on the actual signed amplitude.

From ℓ_i^−1=(1+τ²ν_i²)/2 and the two-point affine identity,
ρ=(τ²/2)[(ν_++ν_−)Y−ν_+ν_−].
For |q|≤1/4, τ≤1/64, |ν_i|<1.3 and ν_−≤−3/4<0<3/4≤ν_+. Indeed tan x/x≥1 and tan x/x≤1/cos x<1.04 on |x|≤5/256. The transverse law is an affine semicircle of radius Rad=(ν_+−ν_−)/2 in [1,1.3); the lower bound follows from derivative sec²≥1. Its Stieltjes transform is 2[z−μ−√((z−μ)²−Rad²)]/Rad², with μ the center and the standard upper-boundary branch. Its real boundary part is affine on the support interior. Consequently FP E Y^−2=−2/Rad², FP E Y^−3=FP E Y^−4=0; affine weighting by ρ also annihilates FP E(ρY^−4).

Write v=τu. The analytic weight in I₅ is G₅=(1−v)^(3/2)(1/2−ρ−v)^−1/2; use its weighted Taylor part √2(1−v/2+ρ+3v²/8). In I₃ use the constant √2 of G₃=(1−v)^−1/2(1/2−ρ−v)^−1/2. Extending these polynomials to the whole u line, the odd term vanishes and the two weight-constant L5 terms vanish by the semicircle identities (the u integral of the bare L5 kernel is (4/3)|Y|^−4). The u² and L3 constant integrals are respectively (2/3)|Y|^−2 and 2|Y|^−2. Thus their combined exact retained result is −√2 τ²/(2Rad²), which is ≤−τ²/8. The whole-line beta integrations use the same analytic-continuation finite parts; the local exponents L=3,5 are regular for the signed two-dimensional analytic densities here.

## Explicit remainder on the actual chart

Take the common intermediate cutoff |τu|≤1/32, wholly inside the upper u boundary. The polydisk |v|,|ρ|≤1/8 bounds each G_L/√2 by 3, giving coefficient absolute bounds 3·8^(m+n). On the physical support and also on complex |Y|≤1/4, |ρ|≤2τ² from the formula above. Put a=8|v|≤1/4 and b=8|ρ|≤1/256. The weighted Taylor omissions in G₅ (monomials v^mρ^n with m+2n≥3) are bounded by 8(a³+ab+b²), hence by 8000τ³(1+|u|)^3. The constant omission in G₃ is bounded by 8(a+b)≤256τ(1+|u|). These bounds hold as well on the local complex polydisk |u|,|Y|≤1/4. The semicircle density has holomorphic extension there with modulus <3 and real density ≤1, uniformly. The first assertion follows by taking the two separate square roots of ν_+−Y and Y−ν_− (both in the right half-plane), and the second from Rad≥1.

In the disk u²+Y²≤(1/8)^2, use polar radial Taylor subtraction. For an analytic coefficient with modulus M in the local complex polydisk, each radial power coefficient is at most M 4^j. The only potentially resonant degree j=L−2 is odd and integrates to zero over the circle. At every other degree the radial finite-part factor has magnitude at most (1/8)^(2−L+j), since its nonzero denominator is an integer. The integrated absolute bound is therefore 16 M (1/8)^(2−L). Taking M=50000τ³ and M=1000τ respectively for the weighted L5 and L3 omissions gives local errors bounded by 409600000τ³ and 128000τ.

Outside this disk but still |τu|≤1/32, the integral is ordinary. On |u|≤2 use the real density ≤1 and polar area integration: for L5, bound (1+|u|)^3 by 27 and ∫_(r≥1/8) r^−5 d²r by 8·512/3; for L3 use multiplier 3 and bound ∫_(r≥1/8) r^−3 d²r by 64. Thus these omission errors are at most 294912000τ³ and 49152τ. On |u|>2 use the probability density in Y and comparisons (1+|u|)^3 |u|^−5≤(27/8)|u|^−2 and (1+|u|)|u|^−3≤(3/2)|u|^−2. Their error bounds are 27000τ³ and 384τ.

For the actual omitted exterior |τu|≥1/32, the original Cartesian position X satisfies X=τu/(1−τu), hence |X|≥1/33. Going back to the original fixed simplex bounds the whole exterior I_L by 10·33^L τ^(L−1): the beta mass is B(3,1/2)=16/15 and P^−1≤8. Finally the difference between integrating the retained polynomials on the cutoff and the whole u line is also absolute: for U=1/(32τ), bound the L5 weight by 3(1+τ|u|+τ²u²) on |u|>U and the L3 weight by 2. The resulting whole-line extension errors are below 2·10^6 τ⁴ and 3000τ², respectively.

Adding all these bounds with weights 9 and τ² gives |[9I₅−τ²I₃]+√2 τ²/(2Rad²)|<10^10 τ³ for 0<τ≤1/64. In particular τ≤2^−37 ensures 10^10 τ<1/8. It follows that F<0 as claimed for θ=2τ≤2^−36, uniformly for |q|≤1/4.

The guard intentionally has a tiny θ radius. Together with the explicit open-antipodal skew transfer it leaves only quantitative two-angle derivative/sign margins on the compact middle region before one can state a numerical whole-ray aspect interval. It does not modify the previously proved qualitative whole-ray persistence.
