# One actual reset displacement, with a strict directed bracket

Set the target to the physical center w=0 and take the real reference s=sqrt(999/1001)−1, so its cut label g(s)=.001 exactly and the reference 0 has g=0. Then the full (both halves) analytic reference-transport amplitudes satisfy
Re(F^[s](0)−F^[0](0)) ∈ (16π/1287000)·[.043349659290,.107575464656].
The result is strictly positive. This is one actual reset difference, not the derivative alone, and not a claim of contour homology or off-real matched continuation. Any common finite tangent term at the target cancels on the left.

## One-target simplification of the stable cut primitive

Use the two cut corner charts t=1−n, λ with t=r or λ=r, and denote X*=1+(1−r)j, L*=λ/r (j or 1). At target w=0, f=1,a=i. The products of normalized cut star factors reduce exactly to the one complex factor
Z_g=(1−ig)(X*+g L*−i(L*+g X*))=(1−g²)X*−i[(1+g²)L*+2gX*].
For 0≤g≤1/1000, the two factors have arguments in a combined interval strictly inside (−π/2,0], since X*≥L*≥0. Thus this multiplication respects the analytic cut branches; no splitting a principal half-power across its cut occurs. With τ=1+gλ, the two inverse powers supply τ^11 and the moving boundary contributes τ^-2. Clear the already available center lower source in m,D,E using (1+λ)^6 τ^12 (its degrees m≤6,E≤12), substitute m=n/(1+λ), D=−λ, E=−λ(λ+g)/τ, then divide λ^10(1−λ)^5 and radial r^8 exactly. Let C_g be the resulting cleared sector polynomial, before the common 64 denominator. The cut derivative can be written −8i J00 M_g, with
M_g=Σ_sectors ∫ r^(7/2)n^(7/2)sqrt(1−λ) · C_g / [64(1+λ)^15 τ³ Z_g^(11/2)] dr dj.
The denominator τ³ follows from the exact cancellation above. At g=0, the source polynomial after the first two divisions independently reproduces 64 λ²(1+λ)^7(1−n)Q(n,λ), with Q the separately certified normalized center cut source, so M_0 is exactly the earlier full cut coefficient, not a similarly normalized surrogate.

## Uniform perturbation bound without a new center sign integration

On g∈[0,.001], |Z_g/Z_0−1|≤2g+g²≤.002001. Since this ratio log is the analytic near-one log and τ≥1,
|τ⁻³ (Z_g/Z_0)^−11/2|≤1.013,
|τ⁻³ (Z_g/Z_0)^−11/2−1|≤.016.
For instance, use the absolute binomial majorant (1−.002001)^−6 and |τ⁻³−1|≤.003. The part of M_g−M_0 from its denominator is bounded by .016 times the weighted frozen integral of |C_0|; the numerator difference contributes at most 1.013 times the same frozen norm of |C_g−C_0|.

The modest integer compiler uses the preexisting 903-term normalized lower source and produces 1813 exact sparse terms after polynomial cut normalization, then 1364 after the t=1−n substitution, of g-degree 12 and corner order eight. No general parameter source is compiled. At each sector mesh cell convert the shape variables r,j to exact Bernstein coefficients and keep the Gaussian coefficients of each g power separately, scaling the k-th component by .001^k. For any g in the closed interval bound |C_g−C_0| by the maximum Bernstein-index sum of the weighted norms over k≥1; for center use only k=0. The rigorous norm majorant for a pair is (12 max+5 min)/12. Weigh these by the positive frozen reference denominator lower and the explicit positive shape weights; r^(7/2) is integrated with outward exact square roots. This solver integrates only positive norm envelopes: it does not recompute the old signed center cut certificate. Depth eight uses 256 shape cells per sector, 512 total. Integer upward sums in units 10^-12 give
- frozen weighted |C_0| norm ≤209373309784,
- frozen weighted |C_g−C_0| norm ≤1280758890 uniformly,
- therefore |M_g−M_0| ≤4647381713·10^-12 (single upward rounding).
These include both corner sectors, with no omitted cells. The exact one-thread run including the modest source compilation took 3.845 s.

The earlier independently verified signed center bracket is Im M_0∈[47997041003,102928082943]·10^-12. Subtract/add the uniform perturbation to obtain Im M_g∈[43349659290,107575464656]·10^-12 everywhere in the actual cut displacement. Finally the signed cut cocycle gives the real reset component 8 J00 ∫₀^.001 Im M_g dg with J00=2π/1287; the strict bracket stated above follows. In particular this does not rely on a small-shift first derivative estimate extrapolated without a certified remainder.

Replay: `OPENBLAS_NUM_THREADS=1 python3 finite_reset_replay.py source.tsv cut_coefficients.tsv 8`. Input SHA256 values 1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833 and 006c5ba8df2073f308756b924861fbd1e5a0afbe1beb3cd1b814ae18c38fe7e3. The exact byte-level equivalent center polynomial identity and all final directed integers are hard-asserted. A fresh independent cold run reproduced all directed integers. No large grid was needed.

The same envelope arithmetic additionally covers all signed real shifts |g|≤.001 without any new cells: the coefficient perturbation used |g| powers, and on the negative side replace the positive τ⁻³ cap by (1−.001)^−3. Exact bounds then give |τ⁻³(Z_g/Z_0)^−11/2|<1.016 and difference from 1 still <.016. The uniform perturbation ceiling is 4651223989·10^-12, so for 0<|g|≤.001 the ratio Re[𝒯(g,0)−𝒯(0,0)]/g lies in 8J00·[.043345817014,.107579306932]. This optional slightly wider estimate is hard-asserted by the same replay. It does not assert this sign at other complex targets.