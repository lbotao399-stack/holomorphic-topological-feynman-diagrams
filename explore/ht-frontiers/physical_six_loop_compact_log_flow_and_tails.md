# Complete strict six-loop period as compact current × angle integral with certified tails

This continues the exact voltage-potential elimination in [the companion certified reduction](physical_six_loop_voltage_potential_elimination.md) for the fixed source and all 13 max charts. It removes one more continuous dimension and proves a deterministic enclosure scheme with explicit tail constants. It does not execute a full sign-definite numerical enclosure or claim a practical runtime.

**Exact radial removal.** Use integral fundamental cycle coordinates in each chart, so y varies affinely in six chord currents and J=Cᵀ X, X∈R^6. The flow divergence coordinate determinants are unit. At fixed y, triangulate the bounded voltage polytope with chart edge fixed, using the earlier exact incidence rule; if the domain has no full-dimensional simplex its conditional contribution is zero. For one n-dimensional simplex of vertices φ_j (j=0,...,n), put X=r ω with ω∈S^(n−1), and let q_j=Σ_e t_e(φ_j,y)(C_eᵀω)². The odd determinant is a homogeneous polynomial in J of degree n, with all hol factors y and marks independent of φ and r. The Gaussian factor over the voltage simplex becomes
n! Vol·2^n r^(-2n) Σ_j exp(−r² q_j/2)/∏_{i≠j}(q_i−q_j).
Together the top degree r^n and polar measure r^(n−1) leave one r^(-1) factor. For distinct q_j>0, the node coefficients sum to zero, so the grouped radial integral by Frullani is
−2^(n−1) n! Vol Σ_j log(q_j)/∏_{i≠j}(q_i−q_j).
This is a log divided difference. Repeated nodes have the continuous Hermite limit; never integrate individual r^(-1) terms. Positivity of the grouped kernel also follows because it is the integral of a positive simplex exponential with a positive radial measure. The condition q_j>0 holds for a.e. angular direction even in the unclipped chart: t_b=1 in every voltage vertex and C_b≠0 in the biconnected graph. Original absolute convergence permits the grouped radial and voltage integrations almost everywhere in y,ω. The remaining actual complete signed integral has six bounded current coordinates and five angular ones. The only sign factors are the original odd/current polynomial and overall orientation. No claim that twin symmetry renders these nonnegative.

**Time clipping with explicit tail.** In each max chart first clip all 12 positive chart times at t_e≥ε, where 0<ε<1. In the voltage polytope this just replaces each lower hard bound by ε y_e with the appropriate sign. The same log formula is exact for the clipped integral. For a chart basis C_S=I, every clipped vertex now has q_j≥ε on the unit sphere. The absolute error of the time clipping is bounded by V0 √ε, where
V0=13·12!·binom(12,6)·15·8^6·2^12=92670907632228237312000
in the previously specified divided physical normalization. Explanation: in an ordered sector t_j=s_j...s_12 only the singleton first prefix can have slack 1/2; all prefixes of at least two edges have slack at least 1. Indeed a non-singleton component satisfies |P_C|≤2 rank(P_C)−2 by the strict induced-set bound (including the spanning proper case |P|≤12); two singleton components also supply summed gap at least two. Thus the ratio integrand is bounded by s_1^(-1/2), with powers of all other ratios bounded by 1. The event min t=∏_i s_i<ε is the event that the sum of one rate-1/2 exponential and eleven rate-1 exponentials exceeds −log ε under the corresponding normalized bound. Conditioning on the latter sum and using its rate-1/2 mgf gives probability at most 2^11 √ε. Multiply the first coordinate normalization 2 to obtain 2^12 √ε, exactly the displayed all-sector factor. This is substantially sharper than applying a union bound to individual ratios, but constants are still conservative.

**Exact small-current tail on the clipped region.** For each chart b and edge e write N_e(t)=U(t)y_e(t). It is a degree≤6 multiaffine polynomial in the chart times. Its leading degree-six evaluation on the all-ones direction is the sum of y_e^T over the spanning trees T containing b, by the convex spanning-tree expansion: if b is not in T then the cotree monomial loses one degree in the chart t_b=1. Enumerate the actual 720 spanning trees using exact currents for the fixed balanced source scaled by 1000. All 169 such sums are nonzero and the minimum absolute value is 11952 in that integer scaling. The exact replay is below. Also U≤720 over a max cube. Slice the 12D chart in the all-ones direction, taking one coordinate s and the other eleven coordinate differences w. Jacobian is one and each w lies in [-1,1]. On every slice N_e is a degree-six polynomial in s with the same leading coefficient a of modulus≥11952/1000. If |y_e|<η, then |N_e|≤720η. Complex factorization shows that s must lie in one of six real intervals of radius (720η/|a|)^(1/6) about the real parts of the roots: otherwise every complex root is farther and |N_e| is larger. This gives the explicit 12D sublevel volume bound
12·2^11 [720η/(11952/1000)]^(1/6)
per chart and edge. On chart t_e≥ε, the full pointwise physical absolute density is bounded by binom(12,6)·15·8^6 ε^(-12) by M≥ε I and the covariance bound. Multiplying by the above volume and summing 13 charts and 13 edges bounds the lost small-current mass. No current pushforward regularity is assumed.

**Remaining compact certified algorithm, not yet executed.** Exclude both small domains using the explicit tails. In current space all remaining y are bounded by source strength and away from zero. Voltage candidate vertices are affine functions of y for each sign pattern by incidence-tree minors; vertex feasibility, incidences, and a combinatorial pulling triangulation can be subdivided using finitely many linear tests (degenerate faces can be partitioned separately or ignored when null). Formula evaluation on each resulting compact cell is continuous up to grouped limits, because q_j≥ε and the log divided difference has a standard simplex integral of the nth derivative of log (bounded and without apparent node poles). Parameterize the sphere by its 12 maximal-component charts with the remaining direction ratios in [-1,1]^5; their exact angular Jacobians are smooth, and ties are null. Polynomial geometry plus interval subdivision of these compact domains then produces all requested enclosing accuracy in principle. The explicit ε/η exponents make a naive requested-accuracy implementation impractical; no actual complete signed sign threshold or period value is reported. This is a constructive normalized-geometry reduction rather than a closed-form evaluation.

Portable exact tree/current tail replay (standard Python only):

```python

from itertools import combinations
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
lam=[2000,2000,1000,1001,-1001,-2000,-2000,-1000]
N=len(E)
M=[[0]*N for _ in E]
n=0
for T in combinations(range(N),7):
 adj=[[] for _ in range(8)]
 for i in T:
  u,v=E[i];adj[u].append((v,i));adj[v].append((u,i))
 if any(not x for x in adj):continue
 Q=[(0,-1,-1)];seen={0}
 for v,w,i in Q:
  for k,j in adj[v]:
   if k not in seen:seen.add(k);Q.append((k,v,j))
 if len(Q)!=8:continue
 n+=1
 subtotal=lam[:]
 y=[0]*N
 for v,w,i in reversed(Q[1:]):
  y[i]=subtotal[v]*(1 if E[i][0]==v else -1)
  subtotal[w]+=subtotal[v]
 for b in T:
  for e in T:M[b][e]+=y[e]
print('trees',n,'zero top values at all-one v',[(b,e) for b in range(N) for e in range(N) if M[b][e]==0])
print('min abs',min(abs(x) for r in M for x in r if x))

```

The exact replay in this note was independently rerun. No new complete numerical or closed-form evaluation is inferred.
