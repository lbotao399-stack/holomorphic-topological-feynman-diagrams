# Direct opposite DD double derivative and exact signed rectangle

This concerns the physical original opposite-chord DD labels `(D,N,N,N,D,N)` and `(D,D,D,D,N,N)`, with DD ears and the audited native calibration. It is distinct from the completed NN result. No DD all-ratio sign is yet asserted.

Let v=w on the direct chart, native b=β−1, signed c=1−2y, G=β−c², precision a=β+v²+2cv t and radial length L=1+v r, with uniform independent t,r∈[−1,1]. The sign-covariance fold is the difference in a across a=β+v²±2cv (with oriented length 4cv); DD direct ear subtraction is the difference in L across L=1±v. For each a,L the signed bare–Wick scalar is F(a,L)=a⁻¹F₁(a/L²)−(2b)a⁻²F₂(a/L²). Put U~Beta(4,3/2), D=(1−U)L²+Ua and A=aU/D. Substituting F₂=F₁−aF₁′ gives
   −∂ₐF=(128/315) E[L/(a²√D)·(1+A/2−(2b/a)(2+A+3A²/4))].
For any smooth polynomial P(A), differentiating L D^(−1/2)P(A) multiplies the bracket by P−2(1−A)P′ and the prefactor by Ua D^−3/2. In this case the polynomial simplifies exactly to (3/2)A−(15/4)(2b/a)A². Hence
   −∂ₐ∂_L F=(3/2)(128/315) E[U² D^−5/2(1−5bU/D)].
With the two signed integration lengths 4cv and 2v and dividing by v², the exact direct mixed ratio coefficient at a native shape is
   (8192/3003)(c√G/π) E[D^−5/2(1−5bU/D)],
where this last U has law Beta(6,3/2). Thus the w² small-ratio scaling is exact at all v∈(0,1), not a difference of near-equal finite samples. Every sign is inside the native integral, including opposite signs of c.

For D=Q+C, Q=(1−U)L²+U(1+v²+2cv t)>0 and C=bU≥0, the net kernel is J(Q,C)=(Q−4C)/(Q+C)^(7/2). Its derivatives have numerators −(15/2)Q+10C in C and −(5/2)Q+15C in Q. On a rectangle the exact upper comes from its two C endpoints, each with Q=6C clamped to the Q interval; the exact lower comes from its two Q endpoints, each with C=(3/4)Q clamped to the C interval. This is an elementary joint bare–Wick comparison rather than independent priors. The entire DD reciprocal branch uses only −∂ₐF and is not covered by this direct proof.

## Exact precision integration without cancellation or a precision mesh

At fixed U,L,v and b, write D_−,D_+ for the two covariance precision endpoints, then x=√D_−, y=√D_+. The average of D^−5/2(1−5bU/D) over precision is exactly P(1−3bU·R), where
   P=(2/3)(x²+xy+y²)/(x³y³(x+y)),
   R=1/x²+1/y²−1/(x²+xy+y²).
This follows by integrating in D and canceling the differences of odd inverse powers with y²−x². It is valid at coalescence by continuity. Both P and R decrease in each D endpoint. For P this follows immediately from its exact positive interpolated D^−5/2 representation. For R, at fixed X=x²,Y=y² the positive derivative of the final subtracted reciprocal is (1+sqrt(Y/X)/2)/(X+sqrt(XY)+Y)²<1/X², hence gives strictly negative total derivative. Thus a pair of positive rectangle endpoints bounds both P and R, and the sign of 1−3bUR chooses the corresponding upper or lower P. This analytical elimination of the precision coordinate avoids repeatedly bounding opposite signed Gaussian rays and promises sharper high-v DD bounds. No sign beyond tested directed slabs is asserted by the identity alone.

## Fully directed physical DD sign through w=.571

The double-derivative rectangle certificate gives actual **f(w)<−.001 w² for 0<w≤571/1000** for both opposite DD cores with their original directed calibration. The 14 adjacent rational slabs (including the 11 initial .05 slabs and smaller final widths) are checked independently, using 32 base native z cells refined dyadically to z=1−2⁻⁴², 64 y cells, 16 exact Beta probability masses after x=√(1−U), and four intervals each in the normalized precision and radial length. It retains signed c√G terms and uses positive native lower mass for negative shape contributions. The active direct coefficient lower is the existing DD Jensen formula; dividing that formula by w² gives a decreasing positive function with \(\bar b=1-w²/3\):
   (5/48)(8/13)(128/231) \bar b / [(1+w²/3)/3+(2/3)/\bar b]^(3/2).
It is evaluated at the upper ratio endpoint by BigInt/square-root rounding.

The omitted z strip has t<2⁻⁴¹ and ∫K√G <1/500000. Since |c|≤1, 8192/(3003π)<1, and |J|≤4/(1−v)^5, the exact omitted adverse mixed coefficient is at most 4/(500000(1−v)^5); the final inequality charges it twice. The retained guarded scalar J is safe: D≥(1−.571)² up to an explicit 2^−30 outward pad, so the magnitude of the signed value is <300 and elementary binary64 arithmetic plus a squared-residual-guarded square root has much smaller absolute error than 2^−30. The code evaluates the exact two corners in each monotonic variable, then uses directed probability and phase weights. The last [570/1000,571/1000] full margin exceeds .00111986; the next reported comparator margin .0009961 fails the chosen .001 floor and is not a physical sign witness.

As one physically distinct consequence, take any nonzero nonnegative integrable even scalar old0 replacement supported radially on x≥B_min>0. For each 0<|u|≤.571 B_min, its exact pushforward density D_h(u) is finite and strictly negative for both named DD labels: every included ratio w=|u|/x belongs to the signed direct interval. Pointwise finiteness follows even for unbounded L¹ such profiles since |f(w)|≤Cw² on the verified direct interval (the same J majorant and finite native √G moment give this, and the active term has an analogous positive bound), yielding |f(|u|/x)|/x≤C|u|²/B_min³. This is a signed family of annular scalar exteriors, not an assertion for the original DD displacement gap or arbitrary DD exteriors. Standalone `node OPPOSITE_DD_DIRECT_DOUBLE_DERIVATIVE_REPLAY.js`; no public writes.

## Sharper direct precision bounds for larger w

A critical correlation survives precision averaging. If x²=G_-+C and y²=G_++C, then C·R(x²,y²)=R(1+G_-/C,1+G_+/C) in the squared-endpoint notation, by homogeneity of degree −1. Thus this expression increases in C (and vanishes continuously at C=0) and decreases in each G endpoint. Bound the Wick bracket using C_low with G_hi for its upper and C_hi with G_lo for its lower; **do not** multiply C_hi by the R bound at C_low. That independent product causes a spurious divergent time corner. The analytic bracket can always be clipped into [−4,1], which also follows from 0≤C/D≤1 in the original average.

The active interval value improves by Jensen only in U: the Beta(6,3/2) mean is 4/5, and D^−5/2 is convex in U. For each active q and L interval, substitute U=4/5, then use the exact P rectangle on upper precision endpoints. The q weight is (5/24)q²√(1−q²) and the common constant is (8192/3003)/π. This is an independent positive lower to maximize with the previous global Jensen lower. It avoids Jensen averaging over the entire angular covariance.

At large direct w, avoid a needlessly inflated omitted z strip. On b<1 one has √G≤√2 and |J|≤4/(1−v)^5. On b≥1, D≥bU and √G≤√(2b), giving √G·E|J|≤4√2 b^−2 E(U^−5/2) < 18, since E(U^−5/2)=2027025π/(1024·2880)<3 for Beta(6,3/2). The bare native upper ∫₀¹K dy≤5/12 then gives absolute omitted mixed coefficient <3·2⁻⁴²[(1−v)^−5+3], before its physical multiplicity. This improves the old square-root time strip estimate uniformly for v<1, without assuming a pointwise sign at large b.

### Certified exact precision continuation

With the factored analytic permission C·R described above, the directed comparison passed 9 additional adjacent rational slabs from .571 through **.811**. Each absolute mixed side and the independent positive active term are checked with the exact strip charge; the final [.810,.811] pre-normalized physical gap after the strip exceeds .00101385. The next width .001 only reached .000754 in this comparator and was not included under its declared .001 target. This yields **f(w)<−.001w² for every 0<w≤.811** for both opposite DD labels, and improves the arbitrary supported annular exterior corollary to |u|≤.811B_min. The precision-conditioned kernel uses decreasing P and R evaluated at paired endpoint bounds and the monotone C·R homogeneity, so there is no precision mesh in this extension. Its length and Beta endpoints retain exact positive weights; elementary guarded scalar roundoff is enveloped by 2^−35 relative pads on positive factors and outward control of the bounded signed bracket. Standalone `node OPPOSITE_DD_DIRECT_EXACT_PRECISION_EXTENSION_REPLAY.js`; no global DD exterior conclusion.

### Closed positive length average after eliminating precision

For positive constants d₋≤d₊ and A₀≥0, put D_±(L)=A₀L²+d_±. The positive P factor above has exact length primitive on any interval [L₀,L₁]:
   ∫P dL=(2/[3(d₊−d₋)]) [L/(d₋sqrt(D₋(L)))−L/(d₊sqrt(D₊(L)))]_(L₀)^(L₁).
At coalescence use the continuous D^−5/2 primitive L(3d+2A₀L²)/(3d²D^(3/2)). Since P is decreasing in both precisions, a cell of U,a,v can first be bounded by the corresponding upper/lower fixed positive quadratic pair, then integrated against the same r length. The signed bracket 1−3CR brackets monotonically in L; retain it while multiplying by the lower or upper **averaged** P, not a near-edge pointwise peak. This eliminates the second positive integration algebraically for each box without needing to assert signed cancellation in the adjacent shape law. No additional displacement interval is asserted from this identity by itself.
