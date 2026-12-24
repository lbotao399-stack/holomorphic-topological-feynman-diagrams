# Both actual original opposite-DD labels are strictly negative for every centered Gaussian width

In the established directed original orientations, both `(D,N,N,N,D,N)` and `(D,D,D,D,N,N)` with DD ears, N,N,D exterior and γ=+ have strictly negative actual centered Gaussian amplitudes for every L/A>0. The former was proved in OPPOSITE_DD_ONE_LABEL_ALL_CENTERED.md. Here we close the latter's entire remaining [1/9,19/50] interval; the prior narrow and broad theorems cover the complement. Equivalently both Fourier choices −E±2H are controlled in the calibrated pairing. This is a statement of the real centered complete physical response only. No off-center or signed exterior result is implied.

## Keep the mandatory Wick subtraction in each positive-covariance angle

Use the canonical swapped mixed H, with X=old0,Y=old1, real covariance b=α c, c=1−2y, β=P/α≥1, G=β−c²=4R/α². The adverse positive side of H consists of the positive-b shape sector and the negative-b sector. In the latter retain only absolute Wick and keep the older whole-shape cap. In the positive-b sector, the Gaussian sign-folded angular bare measure has positive radial precision interpolation, so its radial measure has Γ(2) shape before the ear. In direct v=w=|Y/X|, fix radial X; normalized interpolated precision lies between β+v²−2cv and β+v²+2cv, and actual precision is α/R times this. In reciprocal v=1/w use radial Y; interval endpoints are 1+βv²±2cv and X²=v²Y².

For direct v, the positive compensated ear is g(X)=f_Λ((1+v)X)−f_Λ((1−v)X). Its r²-weighted version X²g(X) is increasing, because it is the integral of X³f'_Λ(sX) on s∈[1−v,1+v], and X³ f'_Λ(sX)=Λ X³/(Λ+s²X²)^(3/2) is increasing. In the reciprocal chart the plus-ear sum is already increasing in Y, so Y²g(Y) also is. Thus tilt the Γ(2) radial density by g and regard it as the Γ(1) law tilted by increasing Zg(√(8Z/k)); the two-copy covariance inequality gives radial squared mean at least 8/k. Therefore at each angle, after mandatory Wick subtraction, an upper for the positive portion of the mixed is the bare upper times
   [1−8lR/(α(β+v²+2cv))]_+ (direct),
   [1−8lRv²/(α(1+βv²+2cv))]_+ (reciprocal).
This is used before integrating the Gaussian attenuation. It is valid at every p, so it also holds after Γ(4) mixing. In particular the bias from discarding the Wick term entirely has been removed in the only sector where it was too large.

## Explicit outward angle and attenuation bounds

The exact bare folded densities in v (after radial integration, before the ear) are
   B_dir(v)=4cv√G/[π((β+v²)²−4c²v²)],
   B_rec(v)=4cv√G/[π((1+βv²)²−4c²v²)].
For verification, split Y=±wX in the normalized density (4π√R)^−1 exp(−k X²/8), integrate radial X, and take the difference. The reciprocal expression includes the Jacobian w=v^−1. Lower denominator corners use both the factorization into the two precisions and the identity (β−v²)²+4Gv² (direct) or (1−βv²)²+4Gv² (reciprocal). The mixed ear cap is min of the universal bound v (direct) or 2 (reciprocal), and the linear-Λ bound averaged in Γ(2),Γ(4):
   (15π/32)·v/√(β+v²−2cv) (direct),  (15π/32)/√(1+βv²−2cv) (reciprocal).
This follows using |f'_Λ|≤1/√Λ or f_Λ(X)≤X/√Λ on X≥0, E[√Z]=3√π/4 for Z~Γ(2,1), and E[p^−1/2]=5√π/16 for p~Γ(4,1). The scalar direct bound v can be seen exactly: rescale Λ to one, write k=(1+v)/(1−v), and maximize f(k u)−f(u). The unique interior maximum has value (r−1)/√(r²+r+1), r=k^(2/3); this is ≤v=(r^(3/2)−1)/(r^(3/2)+1). On squaring and putting z=√r, the nonnegative difference of cross-multiplied sides factors as z²(z−1)²(3+2z+z²+2z³+3z⁴). At v=0,1 use the direct limits. All these bounds refer to the actual compensated ear.

Use 64 v intervals in each half, giving outward upper bounds on bare times ear times the Wick factor above. Multiply by an upper attenuation for the original tent. For each 16-cell exterior interval in x use its exact p_tent mass and the smallest exponent argument, then upper-bound exp(−X) by (1+X/256)^−256 with repeated upward rounding. The active lower uses the previous exact 1024 angle and 32 exterior boxes with (1−X/256)^256 where positive, rounded down. Each mixed positive-b native shape box uses the minimum of this angular bound and its earlier whole-shape cap (both valid uppers). On degenerate angle corners it uses the fallback ≤1 for the positive bare DD mass, already proved from the sign-correlation bound. Negative-b adverse Wick boxes use the previous whole-shape cap. Native integration itself uses the established positive 16-cell phase upper and 96×192 native grid. The ratio and shape calculations use verified outward IEEE successor rounding on arithmetic and square-root enclosures; integer exterior, native and final comparisons use BigInt. No uncontrolled floating sampling is used.

## Exact finite cover of the previous gap

At each interval lower endpoint use active monotonicity in d and the active lower; at its upper endpoint use monotonicity of the positive adverse bound in d (all g≥0 comparisons, including the positive bare-minus mandatory-Wick cap). Directed floors on active and ceilings on mixed in units of 10⁻⁶ are:
   [1/9,.12]: (9384,4647);
   [.12,.13]: (10035,4900);
   [.13,.145]: (10741,5267);
   [.145,.16]: (11747,5616);
   [.16,.18]: (12693,6045);
   [.18,.205]: (13868,6491);
   [.205,.23]: (15211,6858);
   [.23,.26]: (16425,7232);
   [.26,.29]: (17732,7556);
   [.29,.33]: (18893,7927);
   [.33,.38]: (20245,8311).
Every active floor is strictly greater than twice the mixed ceiling; the smallest displayed difference is 90·10⁻⁶. This covers the complete actual physical centered width, not a broad-limit-subtracted observable. The companion checked-in-private replay is direct Node JavaScript without dependencies and can take on the order of one minute; no Github writes were made.