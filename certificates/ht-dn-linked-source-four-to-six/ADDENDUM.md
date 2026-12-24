# Portable adjacent source certificate: λ in [4,6]

For the actual scalar-pin response with even Poisson-linked coefficients
u_j=λ^(2j)/(2j)!, intrinsic modal deficit δ_j, and native mode
density ρ_j, define ρ=Σu_j ρ_j and Δ=Σu_j δ_j. Define H(p)=Δ+∫ρ A(pX)
and G(p)=∫ρ g_scalar(pX) as in the attached proof template. X ranges over
[0,1], A(x)=E[1−exp(−xT)] and g_scalar(x)=E[xT exp(−xT)], with
T~BetaPrime(3/2,1/2). Set D=p∂_p, Ξ=G/H and J=H DG−G².
The attached replay establishes exactly one global simple maximum of Ξ
for each λ∈[4,6]. The argument does not replace the full signed DN carrier
by this positive ratio.

**Early**, put h=√p, c=2/√π, a=c∫√Xρ(X)dX, d=3∫Xρ(X)dX.
For λ≤6, cosh λ<256 since (11/4)^6+1<512. The exact zero-mode
moments are 256/525 and 7/25, with c_M,j≤17/100 for j≥1, so
12/25<a<53, d<132. At λ≥4 the j1 deficit yields Δ≥26/25.
For 0<h≤1/1024 the positive lower factors H≥Δ+2ah−dh² and
DG≥ah/2−dh² can be multiplied against G²≤a²h². Leading terms
cancel, yielding
 J/h≥Δ(a/2−dh)−(5/2)adh²+d²h³
   >(26/25)*(6/25−132/1024)−(5/2)*53*132/1024²>0.
The upper/lower specific scalar bounds follow by direct comparison
with the heavy-endpoint beta-prime baseline (see proof template).

**Finite mode cutoff and native shape.** Retain j=0..24. For all λ≤6
the unweighted bound on the first omitted even Poisson coefficient
is 6^50/50!, then ratio ≤36/(51*52); the full discarded coefficient
tail is <2e−18. The native quotient q_j=ρ_j/(1−X)^2 has degree
d=N−2, N=2j+3. In degree N the nonnegative native ρ row coefficient
bound is N+1 from exact mass ≤1. Division by (1−X)^2 multiplies
row positions by N(N−1)/[(N−k)(N−k−1)] for k≤N−2. Thus with
M=(N+1)N(N−1)/2 the absolute bounds for q_j,q_j',q_j'' are
M,dM,2d(d−1)M. In particular bounds are absolute, not positivity
assumptions for derivatives. From
  V_j=(1−3X)q_j+X(1−X)q_j',
  V_j'=−3q_j+(2−5X)q_j'+X(1−X)q_j'',
both absolute envelopes are ≤(N+1)^5. This gives omitted V,V'
tail first term ≤6^50*54^5/50!, decreasing ratio at most
36/(51*52)*(56/54)^5<1/50, and total <1e−9.
The code supplies separate signed interval errors to each of V,V';
an additive pointwise constant error may be added as an interval
to each retained Bernstein coefficient and remains valid after
directed de Casteljau substitution.

**Late anchor/propagation.** Whole-cell exact check gives actual
DG(9)<0 with opposite V endpoints, and V' strictly negative on the
entire [0,1] X interval for each of the 128 closed source cells.
In particular V has one positive-to-negative crossing X*.
With W=(1−X)V=ρ+Xρ' integration by parts gives
DG(p)=−∫g_scalar(pX)W(X)dX. Log-concavity of g_scalar(e^r)
(positive log-concave convolution with the reflected beta-prime
log-density) makes g_scalar(pX)/g_scalar(9X) nonincreasing in X
when p≥9. Splitting at X* gives
∫g_scalar(pX)W ≥ [g_scalar(pX*)/g_scalar(9X*)]∫g_scalar(9X)W>0.
Hence DG<0 and J<0 for every p≥9. This uses the actual DG anchor,
not the weaker J sign.

**Middle.** Whole cells cover [4,6]×[1/1024,3] in (λ,h).
Mode densities come from positive Catalan rows with a signed
finite-difference cross-check, exact independently pinned low
moments, directed Machin π, and integrated erfc/Taylor formulas
with rigorous separate parity tails (<1e−12 per mode). Degree≤40
for h≤1; degree≤120 at midpoints above h=1 with certified
second-derivative remainders. See attached Proof Template for
the exact recurrence and respective uniform tail inequalities.
The retained checker accepts each closed leaf only if H>0 and
one of J>0, J<0, DJ<0 holds throughout. Thus every zero of J
is a simple downward one. A zero exists by the two strict end
signs. There cannot be two, since two consecutive simple downward
zeros would force an intervening opposite crossing. Endpoint signs
and compactness ensure the set of zeros is finite. Since
DΞ=J/H², the unique zero is the claimed ordinary maximum.

**Replay.** Standard-library Python only, from this directory:
  sha256sum -c SHA256SUMS
  (ulimit -v 524288; timeout -k 1s 24s python3 -IB check.py) > local.log 2>&1
Check both terminal PASS lines and the attached compact signed
receipt. The receipt describes the original execution; regenerated
stdout has exact rows with no timing dependency if run as above.
Numerical precision in the proof means directed integer scale
2^384 and exact rational source/tail arithmetic; no fitted peak
or point-sampled sign is accepted.
