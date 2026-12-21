# Positive ζ(3)² in the K4 2-sum at q=3, with exact support census

Use the graph H of two copies of K4 with their common edge 34 deleted, edge order ((0,1),(0,3),(0,4),(1,3),(1,4),(2,5),(2,3),(2,4),(3,5),(4,5)). In positive scalar cotree normalization, the following level-three periods occur:
- R=(2,1,2,1,2,1,1,1,2,2): value 1/2.
- M=(1,1,2,2,2,1,1,1,2,2): value ζ3/2−1/6.
- N=(1,1,2,2,2,1,1,2,2,1): value ζ3²/2−ζ3/3+1/18.
All proper nonempty subgraph margins are at least one, and the minimum is one for each source and each of its two completed factors. The exact positive density relation is
   I_R + 6 I_M + 9 I_N = (9/2) ζ(3)².
The integrand is the positive sum t^R+6 t^M+9 t^N over the same U_H³. This is a level-three nontrivial identity, not the pure q2 unit period.

## Factor and support proof

For either block X with the common edge deleted, s_X=sum α_X−2q. At q=3, strict power counting on the blocks gives s_A,s_B>0, and s_A+s_B=3. Complete A with dummy edge s_B and B with dummy edge s_A. The 2-separator position factorization in papers/I_circuits/sections/periods.tex yields exactly Γ(3)/(Γ(s_A)Γ(s_B))=2 times their two K4 periods. The q3 K4 admissible labels are all 1 or 2, with exactly three index-two positions. These three index-two edges form a triangle (value 1/2 by the exact radial residue) or a path (value ζ3/2−1/6). A star of index-two is divergent since its complementary triangle has total weight three. At either fixed dummy-edge index 1 or 2, there are six paths and two triangles. Equivalently, K4 has 12 paths and 4 triangles, and its edge symmetry sends half the labels to each dummy value. Product gives precisely the three entries R,M,N.

The all-labelled q3 sum checked all 252 total-weight choices (edge values 1–2; H is bridgeless), of which 128 converge, with counts R=8,M=48,N=72. These counts also equal two choices of the dummy-index orientation times the product counts above. Since N is the only value with nonzero formal ζ3² coefficient, any positive representation needs it. If the linear ζ3 coefficient is to vanish, the relative M weight is 2/3 of the N weight, and their remaining rational coefficient is −1/18 per unit N weight. The third value R is therefore necessary, giving exact support minimum three in the complete level-three scalar pool. This conclusion concerns formal coefficient cancellation and does not assert numerical independence of ζ3² or ζ3. A useful factorized rule is (positive local linear combinations)^2: replacing either K4 factor P=ζ3/2−1/6 by P+R_K4/3 with R_K4=1/2 removes its rational part positively, then expansion gives the graph identity.

## Replay

Use verify_weighted.py's exact K4 wheel residue, with the __main__ block omitted, from explore/circuit-general/k33e-nonpositive-stars; then append below. It uses the proper-cycle subset screen separately from the factorization. Replayed in 0.92s.
```python

from functools import lru_cache
from collections import Counter
q=3
H=A[:-1]+((2,5),(2,3),(2,4),(3,5),(4,5))
RH=rows(H)
Z=s.Symbol('z3')
@lru_cache(None)
def t(inds):
 return s.expand(tetrahedron(A,inds,3))
pool=Counter()
for aa in powers(10,15,2):
 if not valid(RH,aa,3):continue
 sigmaA=sum(aa[:5])-6
 sigmaB=sum(aa[5:])-6
 assert sigmaA+sigmaB==3 and min(sigmaA,sigmaB)>=1
 assert valid(RA,aa[:5]+(sigmaB,),3) and valid(RA,aa[5:]+(sigmaA,),3)
 v=s.expand(2*t(aa[:5]+(sigmaB,))*t(aa[5:]+(sigmaA,)))
 pool[v]+=1
print(H,'counts',pool)
W=((2,1,2,1,2,1,1,1,2,2),(1,1,2,2,2,1,1,1,2,2),(1,1,2,2,2,1,1,2,2,1))
def m(G,a):
 return min(sum(a[i] for i in ids)-3*h for h,ids in rows(G))
for w in W:
 eA=w[:5]+(3-(sum(w[:5])-6),)
 eB=w[5:]+(3-(sum(w[5:])-6),)
 print(w,eA,eB,t(eA),t(eB),[m(H,w),m(A,eA),m(A,eB)])

```