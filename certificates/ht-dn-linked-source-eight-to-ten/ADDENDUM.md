# Exact linked DN fixed-source certificate: 8 ≤ λ ≤ 10

For each fixed source b=λ/2 in this interval, the positive linked
elasticity Ξ=G/H has one global simple maximum over p>0. Use
u_j=λ^(2j)/(2j)!, ρ=Σu_jρ_j, Δ=Σu_jδ_j and
 H=Δ+∫_0^1ρ(X)A(pX)dX, G=∫_0^1ρ(X)g_scalar(pX)dX,
where T~BetaPrime(3/2,1/2), A(x)=E[1−exp(−xT)], and
g_scalar(x)=E[xT exp(−xT)]. With D=p∂_p put J=H DG−G²,
so DΞ=J/H² and DJ=H D²G−G DG. This is not the full signed
Gaussian DN carrier.

**Early.** Let h=√p, a=(2/√π)∫√Xρ and d=3∫Xρ.
The zero-mode moments 256/525 and 7/25, c_M,j≤17/100
for j≥1, and cosh λ<12500 from (11/4)^10+1<25000 give
12/25<a<2551, d<6376. The exact δ1=13/100 implies
Δ≥δ1λ²/2≥104/25. Scalar comparison yields H≥Δ+2ah−dh²,
G≤ah and DG≥ah/2−dh². Both lower factors are positive
for h≤1/262144. The a²h² term cancels exactly:
 J/h≥Δ(a/2−dh)−(5/2)adh²+d²h³
    >(104/25)*(6/25−6376/262144)
       −(5/2)*2551*6376/(262144²)>0.

**Late.** Retain j≤36. Omitted coefficient tail starts at
10^74/74! with successive ratio ≤100/(75*76), total <2e−18.
For q_j=ρ_j/(1−X)^2, ambient degree N=2j+3 yields absolute
Bernstein bounds M,dM,2d(d−1)M for q_j,q_j',q_j'',
d=N−2 and M=(N+1)N(N−1)/2. Thus the exact
V_j=(1−3X)q_j+X(1−X)q_j' and its derivative both have envelope
(N+1)^5. Both omitted absolute tails start ≤10^74*78^5/74!,
ratio ≤100/(75*76)*(80/78)^5<1/50, total <1e−9.

The successful independent late phase gives strict DG(9)<0
and V(0)>0>V(1) in all 128 whole source boxes. Every X leaf
has strict V+, V−, or V′− (128,256,128 leaves), so all roots
of V are simple downward and exactly one X* exists. No global
radial monotonicity assumption is needed. Integration by parts
gives DG(p)=−∫ g_scalar(pX)W(X)dX with W=(1−X)V.
The kernel g_scalar(e^r) is log-concave by the convolution
argument in PROOF-template.md. For p≥9, g_scalar(pX)/g_scalar(9X)
is nonincreasing in X, so splitting by W sign at X* gives
 ∫g_scalar(pX)W ≥ [g_scalar(pX*)/g_scalar(9X*)]∫g_scalar(9X)W>0.
This proves strict DG<0 and J<0 for p≥9 independently of
the middle computation.

**Repaired middle.** The exact native rows and their signed
finite-difference replay give rational half-moments. On h≤9/8
use degree-60 directed Horner, parity tail <1e−12. Above 9/8
the degree-120 midpoint Taylor rows include actual D³G
rather than a broad slope enclosure; order-four parity tail
also <1e−12. Derivative bounds (14,58,326,2314) times modal
mass / hl² are used for the second-h-derivative remainders.
Exact factorial estimates and the original unresolved cell are
in MIDDLE-REPAIR.md and original-first-unresolved.txt.
The repaired run covers [8,10]×[1/262144,3] in (λ,h); every
accepted closed box has H>0, and strict J+, J− or DJ−.
Hence every critical point is simple downward. The proven
early and late signs give existence; there cannot be two
consecutive downward zeros since they would force a crossing
of opposite orientation between them. Isolated zeros on the
compact strip with strict endpoints are finite. This proves
the unique simple maximum globally.

**Combined portable replay.** Both stages import one common base.py:
the middle-repair version returns five derivative rows. The
unchanged late module uses only row index 2, which is computed
identically to the passed historical late module; the extra row
is needed solely by the repaired middle. Shared memoized native
source tables are not mutated. The first historical middle nonpass
is not read by the checker, nor used in any theorem assertion.

    sha256sum -c SHA256SUMS
    (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py) > local.log 2>&1

Alternatively apply that same cap separately to check.py late
and check.py middle. These execute the same checks, from the
same single base module. This separates time budgets as in the
historical runs. Combined replay has not been rerun in packaging.
