# Global strictly negative physical density for the original opposite NN cubic label

For the original NN core (N,D,D,D,N,N), NN ears, N,N,D exterior, calibrated γ=+ orientation with Fourier expression −E−2K, the **complete physical old1 density is strictly negative at every nonzero real coordinate**. Its integrable logarithmic pin is also negative on approach to zero. In particular every nonzero nonnegative bounded Borel old1 marker (nonzero on a positive-measure set) has a strictly negative actual amplitude, including every Gaussian width and real center. This does not yet establish the same global density sign for the quartic-cancellation partner, other labels, or altered exterior profiles.

The previously replayed displaced-density proof (OPPOSITE_NN_DISPLACED_DENSITY_EXTENDED_REGION.md) covers all 0<|u|/A≤5/4 for this label. We now prove strict negative ratio density for **all w≥2**, which by the exact exterior tent support covers **all |u|/A≥1**. These ranges overlap.

## Positive adverse Wick pointwise bound on reciprocal angles

Put v=1/w≤1/2 and use the audited swapped canonical chart. Let t=1−z², l=z², y=tR/(1+t²R), β=P/α=1+4ly/t, G=β−c², c=|1−2y|. At each of the two sign rays the radial Y precision is (α/R) a_σ with a_σ=1+βv²±2cv. In the reciprocal wedge the nonnegative scalar ear difference is at most v, as established in NN_RANK5_OPPOSITE_CHORD_FAR_COEFFICIENT.md. Its ratio to the radial variable is decreasing, since it is an integral of decreasing f_Λ′ along the two radial scalings. Tilt the Γ(1) radial squared law by this ear and compare to the Γ(3/2) law tilted by the decreasing ear divided by radius. The ear-weighted mean squared radius is at most 12R/(α a_σ). Since X=vY on the reciprocal ray, the Wick-to-bare ratio is at most 3(β−1)v²/a_σ. The bare ray density divided by v is at most √G/(π a_σ); this uses the exact ray prefactor and the ear/v≤1 cap. The desired negative-direction adverse K quotient is therefore bounded raywise by
   (√G/π) [3(β−1)v²/a_σ−1]_+ / a_σ.
This leaves the compulsory bare subtraction in place. It compares the native **actual** Gaussian angle before any positive mixture, rather than combining previously known pin and tail signs.

There is a universal bound that also controls the extreme native β corner. Set x=βv², d₀=1−2v≥0. Since a_σ≥x+d₀, on the positive part above the rational factor is at most
   [2x−d₀−3v²]_+/(x+d₀)^2 ≤ [3(1−v)^2]^−1 .
The first bound follows by the decrease in a of [M/a−1]_+/a at fixed M. The rational maximum occurs at x=2d₀+3v², with the formula holding also at limiting endpoints. The sum of both adverse rays is therefore ≤2√G/[3π(1−v)^2]≤√G on v≤1/2. This gives a uniform, integrable explicit strip control.

## Directed native control on the full reciprocal interval

Use exact native K(z,y) and 16-cell phase upper as in OPPOSITE_NN_BROAD_MARKER_NEGATIVE_REPLAY.js, now on variable dyadic z cells reaching z=1−2⁻³⁰ and ordinary y cells. The replay uses common integer denominator 2³⁰; its phase upper on nonuniform boxes evaluates the same exact monotone corners and multiplies by exact rectangle volume. Within each v interval take the minimum of the universal variance bound above and the direct positive rational-corner upper of the ray expression. This keeps the huge β cells from inflating the finite integral. On the omitted final strip t=1−z²≤2⁻²⁹, the bound K≤(5/6)(1−y), √G≤3/√t gives ∫K√G≤(5/2)√(2⁻²⁹)<1/8000. This explicit complement is included in the comparison, not discarded.

The stand-alone BigInt replay gives upper floors for the retained adverse K quotient on successive v intervals [0,.05],[.05,.10],…,[.45,.50], in units 10⁻⁶:
   725, 1505, 2166, 2823, 3519, 4255, 4998, 5624, 5896, 5994.
Thus the whole adverse magnitude is <.0063 on the complete v∈[0,1/2], after omitted strip. By the established active NN reciprocal Jensen lower,
   E*(v)≥(80/2079)/(1+(11/13)v²)^(3/2)
         ≥(80/2079)/(63/52)^(3/2) >.027.
The last inequality follows from (63/52)^(3/2)<7/5. Therefore the physical ratio quotient satisfies −E*(v)−2K*(v)<−.027+2(.0063)<−.0144. In ratio form f(w)<−.0144 w⁻³ for every w≥2. This directly includes the intermediate ratios between the old finite offset windows and asymptotic tail estimates.

Finally the exact physical tent density is (1/(4A))∫p_tent(|u|/(Aw)) f(w)dw/w. For |u|≥A its support lies entirely at w≥2, and it is strictly positive as a weight on a set of positive measure. Combined with the earlier finite signed density interval this completes the global density sign for this one named cubic label. The original density is finite as a signed measure, so every bounded nonnegative nonzero physical marker integrates strictly negatively. For unbounded nonnegative markers the same holds whenever the integral against its negative density is finite, and otherwise the resolved truncated amplitude diverges negatively; no unfurled absolute convergence statement for those profiles is intended. 
## Finite displacement certificate

### Larger certified finite negative displacement regions for both actual opposite NN labels

Use the original NN ears, N,N,D exterior tents, calibrated γ=+ orientations and actual complete physical old1 pushforward. The cancellation branch (N,N,N,N,D,N)=−E+2K has strictly negative physical density for 0<|u|/A≤.155; the negative-cubic branch (N,D,D,D,N,N)=−E−2K for 0<|u|/A≤1.25. The earlier analytic interval was only 0<|u|/A≤1/35. These are finite exact regions; they are not a claim about the unresolved region between them and the independently negative far tails. No positive witness was found or is claimed.

## Directed inverse-tent comparison

For s=|u|/A, sign 4Aρ(u)=∫ f(w)p_tent(s/w)dw/w in the exact physical normalization of OPPOSITE_NN_SHIFTED_DENSITY_AND_NEGATIVE_NEIGHBORHOODS.md. Use the verified angular positive/negative adverse comparisons of OPPOSITE_NN_CUBIC_ALL_CENTERED_CANCELLATION_PARTIAL.md, but replace Gaussian attenuation by p_tent(s/w)/w. This nonnegative weight decreases with s at each w. Active lower on a displacement slab is evaluated at its upper s boundary, and adverse mixed upper at its lower boundary. The exact positive active direct and reciprocal inverse lower densities are weighted using endpoint lower of p_tent(s/w) and endpoint lower of 1/w separately. Positive direct cell through w=0 is omitted, since any s>0 already applies a finite lower ratio cut.

The mixed upper places the ratio weight pointwise inside the same 64-angle outward comparison and the same 64×128 native phase bounds. For stable weights near the compact cutoff, write p_tent(s/w)/w=g(s/w)/s, where g(x)=x(1−2x)(1−x) for 0≤x≤1/2, zero outside. The positive cubic g has unique maximum √3/18<97/1000 at x₀=(3−√3)/6∈(.211,.212), as follows by its quadratic derivative. On an angle box with x entirely below .211 use its upper x endpoint; entirely above .212 use the lower x endpoint (or zero if already beyond 1/2). On remaining crossing boxes use 97/1000. The same global 97/(1000s) weight cap multiplies the independent whole-shape pure bare or Wick fallback, which always bounds the relevant adverse sign. Geometry and angular arithmetic are outward enclosures; polynomial weights, native phase and final assertions are checked with BigInt. No numerical sign sampled from the actual full integrand is used.

## Exact finite slabs

Every listed active floor A and adverse mixed upper M is in units 10⁻⁹ and satisfies A>2M. The two canonical Fourier signs differ in which mixed adverse side they use. Prior proof covers the entire 0<s≤1/35 interval with margin 10⁻⁵ in 4Aρ.

Cancellation −E+2K, positive adverse mixed:
   [1/35,.035] 85231736 / 35674856;
   [.035,.045] 73468256 / 32271092;
   [.045,.055] 64347110 / 28231109;
   [.055,.070] 53785605 / 25144232;
   [.070,.085] 45670137 / 21617239;
   [.085,.100] 39195074 / 18913063;
   [.100,.115] 33894098 / 16745008;
   [.115,.125] 30862605 / 14953974;
   [.125,.135] 28158941 / 13916612;
   [.135,.140] 26914471 / 12989086;
   [.140,.145] 25734628 / 12556263;
   [.145,.150] 24614916 / 12147259;
   [.150,.155] 23551182 / 11754140.

Negative cubic −E−2K, negative adverse mixed:
   [1/35,.10] 39195074 / 7816199;
   [.10,.20] 15980624 / 3106909;
   [.20,.35] 4541994 / 1508748;
   [.35,.45] 2080332 / 669092;
   [.45,.55] 1225987 / 413915;
   [.55,.65] 801946 / 263303;
   [.65,.75] 549805 / 185335;
   [.75,.85] 391679 / 140802;
   [.85,.95] 288036 / 112764;
   [.95,1.05] 217539 / 93815;
   [1.05,1.15] 168052 / 80286;
   [1.15,1.20] 148810 / 70183;
   [1.20,1.25] 132364 / 66058.
All inequalities are exact after directed integer floor/ceiling. They sign the unweighted physical density at each listed displacement, not a centered amplitude or a broad-limit-subtracted contrast.

## A finite actual Gaussian consequence

Both tables and the initial signed neighborhood have uniform physical scaled density r(x)=Aρ(Ax)≤−5·10⁻⁸ throughout their corresponding region except at the harmless logarithmic negative pin. For the cancellation branch this bound is conservative by orders of magnitude. For the cubic branch the smallest table margin is 248·10⁻⁹ in 4r, still larger than 4·5·10⁻⁸. As a concrete uniform actual-marker consequence, both amplitudes are strictly negative if 0<L/A≤.001 and the center is at least .01A inside its certified interval (so |ξ|/A≤.145 and ≤1.24 respectively). To prove this, put d=L/A,q=ξ/A and retain the negative Gaussian interval |x−q|≤d, of magnitude ≥2e^−1(5·10⁻⁸)d. Any positive density lies outside the certified interval at distance ≥.01 from q, so its total positive Gaussian contribution is ≤(1/8) exp(−(.01/d)²) by the earlier physical total-variation bound. The ratio of this upper to the retained negative lower increases with d≤.001 (differentiate exp(−δ²/d²)/d). At d=.001 it is <1, using e^100>100^10/10! and the strict displayed constants. Thus there is no narrow centered-density extrapolation hidden in this finite Gaussian claim. For the cubic label, the reciprocal argument above covers the remaining offsets.

The companion standalone BigInt scripts `opposite_nn_finite_displacement_replay.cjs` and `opposite_nn_cubic_reciprocal_replay.cjs` passed all 26 finite intervals and all ten reciprocal intervals, respectively.
