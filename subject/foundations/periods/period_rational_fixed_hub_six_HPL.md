# Exact six-HPL formula for the strict two-star marked graph

Let T(z)=F(z)/(z−bar z), F=4iD_BW(z), be the unit-power normalized Euclidean dimension-four triangle (three-arm star) with anchors 0,1 and common moving point z. Two independent such stars and one unit propagator from the common moving point to a distinct real fixed mark a define G(a)=(T²*k)(a), with k(x)=|x|^(−2) and d^4x/π². The dimension-four angular density relative to d²z/π is −(z−bar z)²/2, thus G=−C/2 where C(a)=∫F²/[(z−a)(bar z−a)] d²z/π. This is a positive strict fixed-external graph; it is not the vacuum integral integrating its mark.

For x∈(0,1) write H_w(x) for ordinary positive-form iterated HPLs on ω0=dx/x, ω1=dx/(1−x), outer letter first, with H_0=log x and tangential basepoint 0. Set
K(x)=8H00011+4H00101+4H00110−4H01001−4H01010−8H01100+4ζ(3)H01,
with all HPLs at x. Then
G(a)=20ζ(5)+2[K(a)+K(1−a)−K(1)],
and K(1)=−30ζ(5)+16ζ(2)ζ(3).

## Derivative by position-space Stokes

Use canonical single-valued positive-form HPLs L_w(z) normalized at 0, write X=log|z|² and Y=log|1−z|², and put H=2(L0110−L0011). The Bloch–Wigner formula gives F=L01−L10 and ∂z F=−Y/z−X/(1−z). The single-valued shuffle identity L1 F=2(L011−L110), L1=−Y, gives ∂z H=FY/z.

Differentiate C in a at a distinct interior real mark; equivalently integration by parts transfers −(∂z+∂bar z) from the moving denominator to F². The omitted disk radius ρ around a gives a vanishing boundary since F=O(ρ); differentiated terms behave as O(1/ρ) and are locally integrable. At anchors logs are integrable (F=O(r|log r|)), and at infinity F=O(log|z|/|z|) by inversion, so transfer is valid. More directly, to justify differentiating the integral one can first change variable to w=z−a, which fixes the possible singularity, and near w=0 use F(a+w)=O(|Im w|) and its derivative along the real a direction also O(|Im w|) uniformly on a compact interior segment. Anchor neighborhoods can be handled in the original coordinate where the denominator and all a derivatives are smooth. Conjugation interchanges the two derivative terms. Partial fractions in z yield
C'(a)=4 I(a)/a−4 I(1−a)/(1−a),
where I(a)=∫FY/[z(bar z−a)] d²z/π. In detail, the terms proportional to ∫FY/|z−a|² and ∫FX/|z−a|² vanish by conjugation oddness; the remaining 1/(1−z) integral equals I(1−a) under z↦1−z, since F and bar z−a both change sign.

By ∂z H=FY/z, circle Stokes gives I(a)=H(∞)−H(a) with the shown signs (use ∂z(1/(bar z−a))=πδ_a in the d²z convention). The limits at anchors of H are zero: at 0 by normalization, and at 1 it is a weight-four Brown single-valued MZV, zero because all ordinary weight-four MZVs are rational multiples of ζ(4), whose single-valued image is zero. For control at infinity first note the exact identity H(z)+H(1−z)=−F(z)²/2: the holomorphic derivatives agree using ∂F and reflection; the remaining antiholomorphic single-valued difference has at most logarithmic growth at 0,1,∞, hence is constant, and its endpoint value vanishes. The single-valued logarithmic expansion at infinity has the same nondecaying polynomial in log|z|² for z and 1−z; the identity and F→0 force that polynomial to vanish. Thus H(∞)=0, and since G=−C/2 we find
G'(a)=2H(a)/a−2H(1−a)/(1−a).
On the real segment H(1−a)=−H(a).

## The six ordinary words

In the fixed alphabet 0,1 the canonical associator representation is L=ordinary HPL(z;e) times the word-reversed ordinary HPL(bar z;Y). The right letters are Y0=e0 and Y1=S1^(−1)e1 S1 where S1 is the single-valued endpoint associator. Its first nontrivial homogeneous correction is degree three, S3=Z3+rev(Z3)=2Z3; degree one vanishes by tangential normalization and degree two by sign reversal. Thus at weight four Y1=e1+[e1,S3], and the coefficient of word 0011 in the correction is −2ζ(3), while that of 0110 is zero. On the real slice the uncorrected coefficient is the deconcatenation sum of HPL(prefix) times HPL(reversed suffix), combined using shuffle. Applying this to 2(0110−0011) gives the coefficients
0011:8, 0101:4, 0110:4, 1001:−4, 1010:−4, 1100:−8.
The right-letter correction adds +4ζ(3)H1. Therefore H(x)=x K'(x). Substitution above and integration prove the six-word formula up to G(0); the endpoint replay period_rational_fixed_hub_six_HPL_endpoint.py reduces K(1) by exact ordinary weight-five shuffle and double shuffle.

## Independent endpoint normalization

At the coalesced endpoint 0, inversion z↦1/z leaves d²z/|z|² invariant and changes D_BW to −D_BW. On the unit disk its exact radial Fourier series is
D_BW(re^{iθ})=sum_{n≥1} r^n sin(nθ) [1/n²−log(r)/n].
Thus Parseval and Tonelli for the sum of squares give
G(0)=16 sum_{n≥1}∫_0^1 r^(2n−1)[1/n²−log(r)/n]² dr
=16 sum_{n≥1} (5/4)n^(−5)=20ζ(5).
The limiting physical G(a) tends to G(0) by local logarithmic integrability of T² against the translated four-dimensional kernel: split a small anchor ball, use a separate ball of scale |a| around the shifted pole there, and dominate on its complement by an integrable multiple of (1+|log r|)^2/r². The full-plane normalization and orientation thereby need no external value from a graph table.

Replays: period_rational_fixed_hub_six_HPL_numerical.py, period_rational_fixed_hub_six_HPL_symbol.py. Endpoint jet, curvature, and the global maximum follow below. The only external special-function input is the standard canonical single-valued HPL construction; for the star normalization see Chakraborty et al., Graphical functions by examples, J. Phys. G 53 (2026) 093002, Eq. (2.17), DOI 10.1088/1361-6471/aea4cc.

### Endpoint jet and strict midpoint local maximum

There is an exact reflection identity for the auxiliary primitive:
\(H(z)+H(1-z)=-F(z)^2/2\). The holomorphic derivative of the left-hand side is
\(F[Y/z+X/(1-z)]=-F\partial_zF\); the remaining antiholomorphic single-valued function has removable logarithmic punctures and zero constant at the endpoints. On the real axis \(F=0\), so \(H(1-x)=-H(x)\) and \(G'(x)=2H(x)/(x(1-x))\). In particular \(H(1/2)=0\).

The leading small-argument HPL series, with \(\ell=\log x\), gives
\[
 K(x)=4\zeta(3)x+x^2[-\ell^2+\tfrac72\ell+\zeta(3)-15/4]
      +O(x^3\operatorname{polylog}x).
\]
Since \(H(x)=xK'(x)\), the reflection identity gives \(H(1-x)=-4\zeta(3)x+O(x^2\operatorname{polylog}x)\) and \(K(1-x)=K(1)+2\zeta(3)x^2+O(x^3\operatorname{polylog}x)\). Thus the exact one-dimensional endpoint jet is
\[
 G(x)=20\zeta(5)+8\zeta(3)x+x^2[-2\ell^2+7\ell+6\zeta(3)-15/2]
      +O(x^3\operatorname{polylog}x),
\]
in agreement with the independent four-dimensional Poisson contact logarithms. The low-weight colored shuffle and distribution calculation at the midpoint gives
\(H'(1/2)=2\zeta(3)-(32/3)\log^3 2\), and therefore
\[
 G''(1/2)=16\zeta(3)-\frac{256}{3}\log^3 2<0.
\]
For the strict bound use \(\zeta(3)<5/4\) from the integral tail and \(\log2>2/3\) from the elementary atanh series. This proves a strict local maximum at the midpoint, not a global monotonicity claim.


## Strict global midpoint maximum, without arithmetic hypotheses

On the real segment put g(x)=L001(x)=2[Li3(x)−log(x) Li2(x)−log²(x) log(1−x)] and H(x)=2(L0110−L0011)(x), so G'(x)=2H(x)/[x(1−x)]. Reflection gives L011(x)=2ζ(3)−g(1−x). Right KZ gives ∂bar L0110 = L011/x and ∂bar L0011 = [g(x)−2ζ(3)]/(1−x) on the real slice; the −2ζ(3) comes from the weight-three associator correction inside the right letter. The holomorphic derivative of H vanishes there (it contains F=0), hence
H'(x)/2=[2ζ(3)−g(x)]/(1−x)−[g(1−x)−2ζ(3)]/x.
The endpoint and reflection give H(0)=H(1/2)=0.

Let a=−log x, b=−log(1−x). Direct differentiation gives g'=2a[a/(1−x)−b/x]. On (0,1/2), a/(1−x) strictly decreases and b/x strictly increases by x a<1−x and (1−x)b<x, respectively (both follow from log t<t−1). Their difference vanishes at 1/2. Thus g' is positive and strictly decreasing there. Reflection of the sign of the bracket gives g'<0 on (1/2,1). In particular B(x)=g(1−x)−2ζ(3)>0 for 0<x<1/2, since g(1)=2ζ(3).

The increasing g crosses 2ζ(3) exactly once, at x0<3/10. For the upper bound on x0, at x=3/10 use a>6/5, b≥sum_{n=1}^4 x^n/n, Li2≥x+x²/4+x³/9 and Li3≥x+x²/8. The resulting rational lower bound for g exceeds 2(sum_{n=1}^5 n^(−3)+1/50), an upper bound for 2ζ(3) by the integral test. Until x0 the first term in H'/2 is strictly decreasing: write its numerator as integral from x to x0 of g', strictly less than (x0−x)g'(x). Its derivative by the quotient rule is strictly negative.

On 0<x≤3/10 the second term B(x)/x strictly increases. Indeed B'=2[ba/(1−x)−b²/x]=2 sum_{n≥1} H_n x^n[a−2/(n+1)], with H_n the nth harmonic number, and termwise integration against B(0)=0 followed by differentiation gives
(B/x)'=2 sum_{n≥1} H_n x^(n−1)/(n+1) [n a−(2n+1)/(n+1)].
These termwise operations converge uniformly on closed interior subintervals and their integrated series converges absolutely down to zero by x^n(1+|log x|). For x≤1/5 every summand is positive since log 5>3/2. For 1/5≤x≤13/50, a>4/3; the first two combined exceed −1/6+x>0 and all later terms are positive. For 13/50≤x≤3/10, a>6/5; the first three combined exceed −3/10+(11/15)(13/50)+(407/240)(13/50)^2>0 and all later terms are positive. The finite rational inequalities and three logarithm estimates by truncated positive atanh series are replayed by period_rational_fixed_hub_midpoint_monotone.py (no dependencies).

Consequently H'/2 strictly decreases from 2ζ(3) at 0 to a negative value at x0, and remains negative on [x0,1/2) since its first term is nonpositive and B>0. In the initial limit B/x→0 follows from B'=O(x |log x|). Thus H has a unique critical point in (0,1/2) and, from its two zero endpoint values, stays strictly positive inside. Therefore G rises strictly to x=1/2 and falls strictly thereafter by reflection. This is a theorem only on the real line segment between the two fixed hubs, not off the segment.


## Extension to parity comparisons in the full physical external space

For the same strict fixed-external graph, let T(z) be its single-star integral on Euclidean four-space with anchors 0 and 1: T=f*k, with f(y)=|y|^(−2)|y−1|^(−2), k(y)=|y|^(−2), and each convolution using d^4y/π². The graph is G=T²*k (pointwise square). These formulas also fix its off-axis definition, independent of a choice of complex plane. All comparisons below concern distinct external marks, with anchor values assigned by the finite continuous endpoint extension of G.

Let σ reflect across a hyperplane putting both anchors in the same closed half-space S; assume they are not both on the plane. For x in the interior of S, polarization gives
T(x)−T(σx)= ∫_S [f(y)−f(σy)] [k(x−y)−k(σx−y)] d^4y/π² >0.
Both brackets are strictly positive almost everywhere: reflection increases distance from any point in S to an interior point of S, and at least one anchor lies in the interior. The same argument with f replaced by T² now gives G(x)>G(σx). At isolated anchor coincidences in this argument one can use the improper integrals: T might diverge at the fixed anchor, but T² is locally integrable, and G is finite there.

For an off-axis external mark x e+u, e the anchored unit axis and u perpendicular, choose the plane midway between x e and x e+u. Both anchors are on the favored side, so G(x e)>G(x e+u). For x<0, comparison of any pair of ordered axial points with midpoint negative similarly favors the one closer to 0; the symmetric conclusion holds for x>1 by reflection. Thus the strict real-segment maximum proved above is also the unique global maximum in real Euclidean four-space, without asserting any complex-analytic extension of the monotonicity claim. More generally the same polarization proves strict decrease in transverse radius at fixed axial projection.


At the unique maximum the Hessian is diagonal in the axial/transverse split by symmetry. On the axis, twice the normal derivative of the Bloch–Wigner dilogarithm gives T(x,0)=−2[log(1−x)/x+log x/(1−x)], hence T(1/2,0)=8 log 2. The distributional Euclidean normalization Δ(k/π²)=−4δ implies ΔG=−4T² and smoothness near the midpoint (elliptic regularity). Thus each of the three transverse eigenvalues of the Hessian is
[−256 log² 2−16ζ(3)+(256/3)log³ 2]/3,
strictly negative since 0<log 2<1. The axial eigenvalue is the separately replayed 16ζ(3)−(256/3)log³ 2<0.
