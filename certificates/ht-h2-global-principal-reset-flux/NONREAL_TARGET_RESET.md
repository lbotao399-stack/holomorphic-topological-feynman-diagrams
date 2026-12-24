# A directed reset at a nonreal target and a genuine joint target neighborhood

Let 𝒯(g,w) be the prescribed reference-transport amplitude seeded by cut label g, analytically evaluated at target w. This packet concerns its exact signed cut correction, not a fresh principal target rebranch, a matched off-real ε-asymptotic, or a contour deformation. At the fixed nonreal target w₀=i/1000, for every real 0<|g|≤.001,
Re[(𝒯(g,w₀)−𝒯(0,w₀))/g] ∈8 J00·[.030408941962,.120516181984], J00=2π/1287.
In particular for the actual g=.001 reference s=sqrt(999/1001)−1, the component of its reset is (16π/1287000) times the displayed bracket, strictly positive. A useful joint consequence, with no additional cells: on the explicit domain .0005≤|g|≤.001, |w−i/1000|≤10^-8,
Re[(𝒯(g,w)−𝒯(0,w))/(8J00 g)] >.0087.

## Stable generalized ratio and joint bound

In the exact two shape corner charts use W*=X*−iλ*, X*=1+(1−r)j≥1, 0≤λ*≤1. Put τ=1+gλ, χ=f(w)−a(w)g, ψ=f(w)g−a(w), target a=i+w. After the common reference cut factors are stripped, the two inverse powers combine through
Z(g,w)=χ[χ X*+ψ λ*], Z(0,0)=W*.
This is an equality of the analytic ratio powers, seeded at the common reference; near-one products keep the same log and no fresh principal reset is assumed. The two ratios contain τ⁻¹; after the derivative strip's τ⁻² and source clearing τ^e, the total scalar is τ^(9−e). At the present target e=12; e≤14 suffices for the uniform comparison below.

For |w|≤.001, |g|≤.001, |f−1|≤1.5|w| (use f(w)−1=w[−1+2/(C₀ C_w)] and f'(0)=−1−i). Thus |χ−1|≤.002501, |ψ+i|≤.0020015. With |X*/W*|≤1, |λ*/W*|<3/4 obtain |Z/W*−1|<.0085 from the exact quadratic product. Hence the normalized target denominator factor τ^(9−e)(Z/W*)^(−11/2) has modulus <1.06 and differs from one by <.06, whenever real |g|≤.001 and 9≤e≤14. These are just rational comparisons using τ≥.999 and a sixth-power majorant. If A(w) is a rigorously known upper bound on the frozen absolute norm of the appropriately cleared source perturbation, uniformly in |g|≤.001, then the full normalized cut primitive M(g,w) satisfies
|M(g,w)−M(0,0)| ≤ .06·.209373309784 + 1.06·A(w).
In particular A(w)≤.03 suffices for the entire signed g interval at any such w, since this is less than the prior strict center Im M lower .047997041003. This is a joint inequality, not an unconditional assertion that all near targets satisfy its source budget.

## Bounded exact nonreal-slice certificate

Compile the actual normalized lower source at a=1001i/1000 from the original 718 signed rows. Use common real scale D=1000(1000²+1001²) for the a,b,1 color factors; the two stars use D², and every row has raw rate degree 28. Sparse Gaussian integer Horner with common denominator D^28 takes the actual source to 903 nonzero terms (degrees 6,24,12), with exact normal degree ≥10. This is one fixed target, not a target polynomial array over four variables. The shared nonreal normalized TSV has SHA256 cfd6fb5ce2190db86ad3809d5e173aa1c6b00df051846130d9694f52834ee405.

Combine the true target source and true lower center source with one common denominator, clear (1+λ)^6 τ^12 after cut substitution, and divide exact λ^10(1−λ)^5 and corner r^8. The center coefficient independently agrees exactly with the prior normalized Q. The nonreal cleared-numerator difference has 1364 sparse terms after transform and g-degree 12. Use a directed depth8 mesh on the two compact corner shapes (512 cells total) and pack each signed g coefficient multiplied by (.001)^k. Exact Gaussian-rational Bernstein and outward interval powers give uniform over signed g frozen source difference ≤.004741226843; the corresponding frozen center absolute norm is ≤.209373309784. Therefore |M(g,w₀)−M(0,0)|≤.017588099041. The previously independent Im M(0,0) bracket then gives the strict slice interval above after integration in g; there is no extrapolation of the center derivative alone. The comparison replay took 5.67 s one thread. No large mesh.

## Actual joint g/w domain from analytic transport

For |w|≤.005 the prior complete complex analytic-source variation bound G(.005)<.734 and complex transport ratio |Z_w/Z₀−1|≤4|w| give ∫|H_w|<13 (with angular factor removed): use (50/49)^11(9.506936726019+.734)<13. This absolute bound applies to every reference-seeded branch (same modulus). Consequently the *holomorphic in w* normalized correction [𝒯(g,w)−𝒯(0,w)]/(8 J00 g) has modulus ≤6500 on that disk when .0005≤|g|≤.001. Around any |w−w₀|≤10^-8 use Cauchy radius .003, still inside the .005 target disk. Variation from w₀ is then at most 6500·10^-8/.003=.021666..., smaller than the proven lower .030408941962 and leaving >.0087. This explicitly covers the full tiny complex target disk × the two real g bands without a new source computation or mesh. No larger uniform target rectangle is inferred from the conditional bound.


## Reproduction

From this directory, run:

    python3 nonreal_compile.py ../ht-h2-complex-coefficient-local-branches/source_rows.tsv target.tsv
    OPENBLAS_NUM_THREADS=1 python3 nonreal_replay.py source.tsv target.tsv cut_coefficients.tsv 8
    python3 nonreal_arithmetic.py

The target source reproduces SHA-256 cfd6fb5ce2190db86ad3809d5e173aa1c6b00df051846130d9694f52834ee405. The center sources are the two pinned inputs already included in the [whole-cube flux certificate](README.md). A fresh independent exact run reproduced the target coefficients, every directed bound and the Cauchy margin. No large mesh is required.
