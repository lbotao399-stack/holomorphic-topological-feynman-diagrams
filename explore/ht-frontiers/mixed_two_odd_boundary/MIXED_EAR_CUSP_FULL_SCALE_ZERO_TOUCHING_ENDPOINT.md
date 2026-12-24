# Full-scale endpoint inverse on zero-touching compact supports

This improves the arbitrary-[0,S] result of MIXED_EAR_CUSP_FULL_SCALE_POWER_INVERSE.md from every exponent below 1/3 to the **exact endpoint**. It concerns the full cusp coefficient/master, not other amplitudes. Normalize S=1 and use absolute cusp data errors in the convention F=40c. For all probability cut laws on [0,1], including accumulation and atoms at zero, the full-scale deterministic coarse W₁ modulus is Θ(δ^(1/3)). The previous smooth annular examples give the matching lower. The upper follows from a direct coercive rational multiplier and an integrable inverse kernel, without a tilted Wiener argument or annulus assumption.

## Real-part coercivity from the exact rational cusp law

Use K(u)=A(e^u), where A is the exact radial CDF. Set
  L(r)=32/(63r²)−41/(126r³)+1/(12r⁴)−1/(126r⁵),   f0=65/252.
The exact density gives A′(r)=L(r+1)+f0·1_(r<1)+L(r)·1_(r>1). In the standard Fourier convention Khat′(ξ)=M(iξ), where M(s)=∫₀∞r^(−s) A′(r)dr for |Re s|<1. The last two terms of A′ give
  Q(s)=f0/(1−s)+32/[63(1+s)]−41/[126(2+s)]+1/[12(3+s)]−1/[126(4+s)].
Writing Y=ξ², Re Q(iξ)≥1/[12(1+Y)]: drop the positive 3/[12(9+Y)] term and replace negative denominators by 1+Y, then use 65/252+32/63−82/126−4/126=1/12.

The translated L(r+1) term gives Gamma(1−s)Gamma(1+s) times
  32/63−41(1+s)/252+(1+s)(2+s)/72−(1+s)(2+s)(3+s)/3024.
On the imaginary axis its real part is exactly [πξ/sinh(πξ)](187/504−Y/84). This is nonnegative when Y≤187/6. Otherwise sinh t≥t⁵/120 and π>3 bound its negative magnitude by 120/(84π⁴Y)<1/(48Y)≤1/[24(1+Y)] since Y≥1. Hence at every real frequency,
  Re[(1+ξ²) Khat′(ξ)] ≥ 1/24.
There are no real-frequency holes. This coercivity is a feature of the exact rational cusp law, not a general one-kink principle.

## Direct integrable inverse and endpoint bound

Let S=(1−D²)K′, whose Fourier symbol is the preceding coercive multiplier. The jump of K″ is −1/3, so S=(1/3)δ₀+R0, where R0 is regular piecewise rational in e^u with two-sided exponential tails. In particular R0∈L¹∩L² and u R0∈L². Define
  m(ξ)=1/Shat(ξ)−3=−3 R0hat(ξ)/Shat(ξ).
Coercivity gives ||m||₂≤72||R0hat||₂ and ||m′||₂≤576||(u R0)hat||₂. By Plancherel and Cauchy–Schwarz against (1+u²)^(-1/2), the inverse transform k lies in L¹ with
  ||k||₁≤√π [72²||R0||₂²+576²||u R0||₂²]^(1/2).
Thus S^(-1)=3δ₀+k du is a finite convolution measure (Fourier uniqueness for finite measures), with an explicit norm bound from the kernel. This construction needs neither a weighted character argument nor compact support of the logarithmic cumulative.

For two cut laws, let G(y) be their log cumulative difference, vanishing for y<0 and with total variation ≤2. It need not be integrable: atom-at-zero differences can leave a nonzero limit at y→+∞. Nevertheless F=K′*G and every finite-measure convolution with bounded G are legitimate. Let φ_η be a smooth unit-mass mollifier supported in [−η,η]. Since S*G_η=F*(φ_η−φ_η″), the exact inverse gives
  ||G_η||∞ ≤ C δ η^(-2)
for η≤1 whenever two entire full-scale traces differ by at most δ (take twice the noise tolerance for two compatible candidates). Independently the BV translation estimate gives ||G−G_η||₁≤2η even though G itself need not be L¹. Therefore the exact physical coarse metric obeys
  W₁=∫₀∞ e^(−y)|G(y)|dy ≤ 2η+||G_η||∞.
Choose η≈δ^(1/3). This proves the endpoint bound uniformly over the full cut support, including zero. The annular lower examples are a subclass and still sharp. There is no logarithmic loss at the full-scale endpoint. The earlier logarithmic modulus is specific to measurements that never see cut crossings.

## Optional localization of the same inverse

The identity also yields an inverse kernel exponentially localized in the log coordinate. Indeed R0 has exponential decay and finite weighted variation for each small fixed exponent. The difference between Shat(ξ+iγ) and Shat(ξ) is at most |γ|∫|u||R0(u)|e^(|u|/2)du for |γ|≤1/2. Choose a fixed smaller γ so this is below 1/48. The multiplier stays separated from zero throughout that strip and the preceding H¹ bounds apply on both shifted lines. Contour shifting against smooth compact test functions identifies the shifted inverse transforms with e^(±γu)k(u); the regular transform is O(1/|ξ|) uniformly in the strip from integration by parts in the weighted piecewise-smooth R0, so the vertical contributions disappear. Thus ∫e^(γ|u|)|k(u)|du<∞. It follows that reconstructing the weighted cumulative on 0≤y≤Y needs data only in a log interval with a controllable buffer: inputs outside [−W,Y+W] cost at most their global uniform envelope times C e^(−γ W). The main endpoint estimate does not require this refinement.

## Explicit norm bound and finite acquisition window

One may make the previous constants numerical without optimizing. The absolute coefficient sum of L is <1 and its powers are 2 through 5. Hence on r≥1 the two terms of A′ give |A′|≤2/r², |A″|≤10/r³, |A‴|≤60/r⁴. On r≤1 the regular derivatives have the same constant upper bounds without the r denominators. Since the regular R0=K′−K‴ is −3r² A″−r³ A‴, this yields |R0(u)|≤96 e^(−|u|) uniformly. In the H¹ inverse estimate both ||R0||₂ and ||uR0||₂ are ≤96. Using √π<2 gives (|mathcal S^{-1}|_{m TV}<2^{17}). The triangular unit-mass mollifier Λ_η=(η−|u|)_+/η² is valid in the derivation; its distributional second derivative is a signed measure of TV 4η^(-2). Thus one has the conservative explicit bound
  W₁≤min(1,2^9 δ^(1/3))
for pair discrepancy δ (divide out the known support scale and the 40 factor as above). Indeed use 2η+2^20 δ η^(-2), η=(2^20δ)^(1/3) when that is at most one, and the trivial bound otherwise.

The same explicit R0 control gives a safe exponential localization parameter γ=2^-16: the weighted derivative bound in the previous section is at most 96∫|u|e^(−|u|/2)du=768, and 768γ<1/48. It suffices to observe on a **finite noise-dependent log window**, with a finite stable design. To see this, write Q_η=S*G_η for the triangular smoothing. At mesh centers u_j measured with spacing η,
  Q_η(u_j)=F_η(u_j)−[F(u_j+η)−2F(u_j)+F(u_j−η)]/η².
The exact F has globally Lipschitz first derivative, with Lipschitz constant bounded by 2||K″||∞. Thus replacing F_η(u_j) by F(u_j) costs O(η²). Compatible noisy traces bound the displayed node values by O(δ η^(-2)+η²). On the chosen window, approximate Q_η by its piecewise constant center samples. Its L¹ residual is O(η) because TV(Q_η)≤||S||_TV TV(G) independently of η. Feeding this residual through the L¹ inverse costs O(η) in the final weighted metric, while the bounded sample-value step function costs O(δ η^(-2)+η²). Away from the window, ||Q_η||∞≤||S||_TV because G_η is bounded by one. For y∈[0,Y], a margin W beyond both ends therefore costs O(e^(−γ W)) by the localized inverse. The unexamined y>Y part of physical W₁ costs ≤e^(−Y) since |G|≤1. Choose η comparable to δ^(1/3), Y=(1/3)log(1/δ), W=(1/(3γ))log(1/δ) and include the two extra second-difference nodes. This obtains the same asymptotic endpoint using O(δ^(−1/3)log(1/δ)) uniform log probes on a window of length O(log(1/δ)). No optimality is claimed for this sample-count logarithm when the cut support touches zero. The full-continuum endpoint itself has no logarithmic error loss.
