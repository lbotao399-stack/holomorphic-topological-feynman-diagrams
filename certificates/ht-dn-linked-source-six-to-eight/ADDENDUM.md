# Exact fixed-source linked DN certificate for 6 ≤ λ ≤ 8

The positive fixed-source elasticity Ξ=G/H in PROOF-template.md
has precisely one simple global maximum for every source in this
closed interval. This is not a result for the full signed carrier.

**Analytic early cutoff.** Put h=√p, a=(2/√π)∫√Xρ(X)dX and
d=3∫Xρ(X)dX. Since e<11/4, e^-8<1, cosh λ<1700.
Use exact j0 moments 256/525 and 7/25; j≥1 masses ≤17/100,
and 1<2/√π<6/5. This gives a>12/25, a<348, d<868.
The j1 deficit 13/100 gives Δ≥(13/100)*6²/2=117/50.
The two lower factors H≥Δ+2ah−dh² and DG≥ah/2−dh² are
positive for 0<h≤1/16384. With G≤ah the leading a²h² term
cancels exactly in J=H DG−G². Therefore
  J/h ≥ Δ(a/2−dh)−(5/2)adh²+d²h³
      > (117/50)*(6/25−868/16384)−(5/2)*348*868/(16384²)
      > 0.
No tiny-source numerical evaluation is used.

**Absolute omitted mode tails.** Use j≤30, N=2j+3 ambient
degree. Coefficient tail starts with ≤8^62/62!, successive
ratio ≤64/(63*64), sum <2e−18. For q_j=ρ_j/(1−X)^2 use
absolute Bernstein bounds M,dM,2d(d−1)M for q_j,q_j',q_j'',
where d=N−2 and M=(N+1)N(N−1)/2. The general derivation is
the positive coefficient bound from the invariant modal mass,
then first and second exact differences. Define
  V=(1−3X)q+X(1−X)q', q=ρ/(1−X)^2,
whose individual modes V_j and V'_j have absolute bound
(N+1)^5 by the displayed quotient bounds and X(1−X)≤1/4.
So the absolute omitted V,V' tail starts with ≤8^62*66^5/62!,
ratio ≤64/(63*64)*(68/66)^5<1/50, sum <1e−9.
These tails are outward rational enclosures, not favorable signs.

**True regional order, not global radial monotonicity.** The
checker proves V(0)>0>V(1) in each closed source box and
covers X∈[0,1] with closed Bernstein subcells. Each subcell
certifies one of strict V>0, V<0, V'<0 throughout. The executed
certificate actually used 20 V+, 226 V−, and 128 V′− leaves;
therefore no unverified global monotonicity assertion is needed.
Every zero lies in a V′− leaf, so every zero is strictly downward.
Opposite endpoints give existence and prevent multiple all-downward
zeros, by continuity (the simple zeros are isolated on the compact
interval). Thus W=(1−X)V has exactly the wanted +→− switch at X*.
The actual DG(9)<0 has its own Taylor integration certificate in
all 128 source boxes. Apply the log-concavity ratio comparison
from PROOF-template.md to W, yielding DG(p)<0 and J(p)<0 for all p≥9.
This is a TP2 propagation theorem from one certified anchor, not a
scan of large p and not an inference from J(9) alone.

**Middle.** The exact integrated Taylor/Catalan checker covers
[6,8]×[1/16384,3] in (λ,h); same degree-40 and degree-120 factorial
bounds, derivative remainders and 384-bit directed rounding as in
the reference proof. Each leaf certifies H>0 together with one
of J+, J−, DJ− on the whole leaf. The successful replay counts
are in RECEIPT.md. Early J>0 and late J<0 prove a zero exists.
Any middle zero must be in a DJ− leaf and is thereby simple
downward; a second zero would require an intervening crossing
of the opposite orientation. It follows that Ξ has one simple
global maximum with strictly signed slopes. This independently
joins the previous 0<λ≤6 result but makes no claim for λ>8.

**Portable replay.**
  sha256sum -c SHA256SUMS
  (ulimit -v 524288; timeout -k 1s 25s python3 -IB check.py) > local.log 2>&1
Standard library only. The checker stops at first unresolved
guard or cap; acceptance uses whole intervals, no fit/sample.
