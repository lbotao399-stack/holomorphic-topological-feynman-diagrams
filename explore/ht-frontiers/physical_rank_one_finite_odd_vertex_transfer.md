# Exact signed physical odd transfer on the canonical four-port chain

This advances the fixed-time ordinary polynomial transfer to the physical odd Pfaffian. All Schwinger times are fixed positive throughout. It does not integrate the remaining many-parameter Schwinger domain.

Use reduced incidence B (edges × grounded vertex coordinates), integral fundamental cycle rows C, and M=C diag(t) Cᵀ with U=det M. On edges e introduce real J_e and anticommuting edge variables a_e,d_e. Enforce the real and two odd conservation laws BᵀJ=Bᵀa=Bᵀd=0. For the real constraint use the ordinary delta measure, and for each odd copy use multiplication by the product (over ungrounded vertices in fixed order) of the components of Bᵀa or Bᵀd, followed by full Berezin integration. Insert the ordered product over all edges except chart b of J_e a_e+y_e d_e, where y is the actual deterministic current at fixed source and t.

To verify equality, choose a tree as pivots in every conservation constraint. The principal reduced tree incidence determinant is ±1. Real elimination rewrites J=CᵀX with unit absolute Jacobian, covariance M⁻¹ after Gaussian normalization, and normalization U^(-1/2). Odd elimination analogously rewrites a,d in cycle coordinates with a fixed orientation per copy; their product sign is one. Expanding the ordered insertions yields exactly the shuffle sign between top edges S and holomorphic edges R. Odd integrals give det C_S det C_R; Wick in the real J factors gives the hafnian of CᵀM⁻¹C restricted to S. Include the pinned universal factor (-1/2)^(n/2), and one remaining scalar U^(-1) if using the unnormalized real Gaussian, to obtain the standard U^(-3/2) physical chart coefficient. This identification is not a replacement of the odd propagator by ordinary covariance; the two independent Berezin determinants enforce its exterior orientation.

**Finite vertex interface.** Represent BᵀJ conservation by grounded vertex Fourier variables q_v, and both odd constraints by grounded odd vertex multipliers ξ_v,η_v. Then the integrals over each edge's J_e,a_e,d_e are local. With the convention exp(aP+dQ) and ordered coefficient a d, where P=(Bξ)_e,Q=(Bη)_e, insertion yields J Q−y P; without insertion (chart b) it gives −P Q. Real J integration against exp(−t_e J²/2+i(Bq)_e J) gives (up to the fixed Gaussian constants) t_e^(-1/2) exp(−(Bq)_e²/(2t_e)); when one J is present it multiplies by i(Bq)_e/t_e. Every edge tensor is consequently a Gaussian on its endpoints times an explicit degree-at-most-one ordinary polynomial and bounded odd polynomial (the marked chart edge has only the odd bilinear). Overall orientation is fixed once by the initial global ordering. Fourier steps can be justified by Gaussian damping on q before removing the damping; B has full reduced column rank so the resulting q Gaussian is nondegenerate.

In the canonical repeated growth, the long u-to-v path has alternating shunts to two fixed old vertices c,d. The naive number of shunt edges crossing an edge cut can grow, but the vertex separator {u,c,d,p}, with frontier p, stays of width four. Retain only q, ξ and η at these vertices; the unprocessed fixed old core is joined after the path transfer. On introducing successor q_var, multiply the edge tensors for the new path edge and its shunt. Integrate the old frontier's two odd coordinates by coefficient extraction and its ordinary Fourier coordinate by completing the square. A Gaussian times a polynomial in the retained coordinates remains in that class: Gaussian moments of the eliminated coordinate have mean affine in the retained ordinary coordinates and variance the inverse local precision. The ordinary degree never increases in an elimination step. Across all factors it is at most n because selecting a full pair of Berezin degrees selects exactly n factors linear in the ordinary Fourier fields (before projection one can use the simpler bound 2n). Thus fixed times admit at most 2^8 odd monomials and binom(2n+4,4) ordinary monomials per completed frontier, together with the effective precision and scalar rational factors. No fixed degree independent of n is asserted. Chart-edge flags and pivot order are discrete. Global Gaussian scalar factors can be tracked by standard determinant identities; U is separately available through cycle or grounded Laplacian determinant. This is an exact finite-interface physical signed evaluator at fixed t, not a claim of finite-dimensional closure after Schwinger integration: each layer transfers nonlinearly through effective precision denominators and the remaining response still ranges over its positive parameter domain.

**First growth check.** Starting with the six-loop seed, replace 01 by 0–8–9–1 and attach 8–5,9–4. Sort E and put b=34 last. At t=(1,…,16,1), λ first nine coordinates (1,…,9), the exact modular data at p=1000003 are U=398672, Ldet=865912, 1240 allowed top/hol tree partitions, cycle and odd incidence-complement signed numerators both 996362, universal Pfaffian factor gives 187273 (before U powers). All 12870 partition products agree term by term, including zeros. The following Python replay uses only the pinned Graph incidence/cycle construction and elementary modular Gaussian elimination. It checks the edge Berezin identity, not an independent integration over the Schwinger domain.

```python

from htk.graph import Graph
from itertools import combinations
from functools import lru_cache
from math import prod
p=1000003
def inv(M):
 n=len(M);A=[[x%p for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(M)]
 D=1
 for j in range(n):
  k=next(i for i in range(j,n) if A[i][j])
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;A[j]=[x*pow(v,-1,p)%p for x in A[j]]
  for i in range(n):
   if i!=j and A[i][j]:
    w=A[i][j];A[i]=[(x-w*y)%p for x,y in zip(A[i],A[j])]
 return [r[n:] for r in A],D%p
def determinant(M):
 A=[[x%p for x in row] for row in M];n=len(A);D=1
 for j in range(n):
  k=next((i for i in range(j,n) if A[i][j]),None)
  if k is None:return 0
  if k!=j:A[k],A[j]=A[j],A[k];D=-D
  v=A[j][j];D=D*v%p;w=pow(v,-1,p)
  for i in range(j+1,n):
   if A[i][j]:
    m=A[i][j]*w%p
    for l in range(j+1,n):A[i][l]=(A[i][l]-m*A[j][l])%p
 return D%p
def tr(A):return list(zip(*A))
def mul(A,B):return [[sum(x*y for x,y in zip(r,c))%p for c in tr(B)] for r in A]

E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
# x=8 in B-matching cell Y, y=9 in X; attach x to 5 and y to 4
g=Graph(10,E); B=g.incidence(); C=g.cycle_matrix(); N=len(E); n=len(C)
assert g.tight(2) and N==17 and n==8
t=list(range(1,N))+[1]
Mi,U=inv(mul([[C[i][e]*t[e] for e in range(N)] for i in range(n)],tr(C)))
K=mul(mul(tr(C),Mi),C)
W=[[B[e][i]*pow(t[e],-1,p)%p for i in range(9)] for e in range(N)]
Li,L=inv(mul(tr(B),W));Y=[r[0] for r in mul(mul(W,Li),[[j+1] for j in range(9)])]
@lru_cache(None)
def H(I):
 if not I:return 1
 a,*J=I
 return sum(K[a][b]*H(tuple(J[:i]+J[i+1:])) for i,b in enumerate(J))%p
def sgn(I,J):return (-1)**sum(i>j for i in I for j in J)
one=two=count=0
for S in combinations(range(N-1),n):
 R=tuple(i for i in range(N-1) if i not in S)
 a=determinant([[r[i] for i in S] for r in C]);b=determinant([[r[i] for i in R] for r in C])
 # Berezin coefficient ordered as a_0...a_last and d_0...d_last:
 aa=sgn(S,R+(N-1,))*determinant([B[i] for i in R+(N-1,)])
 bb=sgn(R,S+(N-1,))*determinant([B[i] for i in S+(N-1,)])
 assert (a*b-aa*bb)%p==0
 if not a or not b:continue
 count+=1
 w=sgn(S,R)*H(S)*prod(Y[i] for i in R)
 one=(one+w*a*b)%p
 two=(two+w*aa*bb)%p
print(U,L,count,one,two,pow(-2,-n//2,p)*one%p)
assert one==two and one

```

# Direct Fourier/Berezin comparison and a finite-moment obstruction

This supplements the four-port construction above with an independent small Gaussian/odd sweep and an exact limitation after averaging a layer. No full Schwinger-integrated physical recurrence is claimed.

**Direct signed sweep.** Use K4 minus an edge with oriented E=(01,02,12,13,23), b=23, t=(2,3,5,7,1), ground vertex 3, and reduced source λ=(1,2,3). The exact deterministic current vector is (-11/105,116/105,74/105,25/21,101/21). Build the edge tensors directly in the vertex Grassmann variables using (i (Bq)_e/t_e)(Bη)_e−y_e(Bξ)_e and the chart tensor −(Bξ)_b(Bη)_b. In fixed ξ-then-η order, expand the vertex Grassmann/Fourier polynomial and integrate each vertex's odd pair by exact coefficient extraction and its ordinary coordinate by the conditional Gaussian mean/variance. Update the precision by ordinary scalar Schur complements. The result is -2/35, equal with sign to a separately computed cycle-matrix Wick sum, in both cases before the common Pfaffian factor and U powers. This check uses no incidence-complement identity in the Fourier/Berezin route.

```python

from fractions import Fraction as F
from itertools import combinations
from itertools import product
from math import prod,comb
from htk.graph import Graph
from htk.linalg import inverse,matmul,transpose
def determinant(A): return A[0][0]*A[1][1]-A[0][1]*A[1][0]
E=[(0,1),(0,2),(1,2),(1,3),(2,3)]
g=Graph(4,E);B=g.incidence();C=g.cycle_matrix()
t=list(map(F,[2,3,5,7,1])); m=3
W=[[F(z)/te for z in r] for r,te in zip(B,t)]
L=matmul(transpose(B),W); Li=inverse(L)
y=[r[0] for r in matmul(matmul(W,Li),[[F(1)],[F(2)],[F(3)]])]
K=matmul(matmul(transpose(C),inverse(matmul([[F(z)*te for z,te in zip(r,t)] for r in C],transpose(C)))),C)
direct=0
for I in combinations(range(4),2):
 J=tuple(i for i in range(4) if i not in I)
 a=determinant([[r[i] for i in I] for r in C]);b=determinant([[r[i] for i in J] for r in C])
 direct+=(-1)**sum(i>j for i in I for j in J)*a*b*K[I[0]][I[1]]*prod(y[j] for j in J)

# Coefficients indexed by odd mask and ordered ordinary q-variable indices.
def plus(A,k,c):
 A[k]=A.get(k,F(0))+c
def mul(A,B):
 T={}
 for (a,I),u in A.items():
  for (b,J),v in B.items():
   if a&b:continue
   s=sum((b&((1<<i)-1)).bit_count() for i in range(6) if a>>i&1)
   plus(T,(a|b,tuple(sorted(I+J))),(-1)**s*u*v)
 return {k:c for k,c in T.items() if c}
pol={(0,()):F(1)}
for e,r in enumerate(B):
 D={}
 if e<4:
  for j,z in enumerate(r):
   if not z:continue
   plus(D,(1<<j,()),-y[e]*z)
   for k,w in enumerate(r):
    if w: plus(D,(1<<(m+j),(k,)),F(z*w)/t[e])
 else:
  for j,z in enumerate(r):
   for k,w in enumerate(r):
    if z*w: plus(D,((1<<j)|(1<<(m+k)),()),-z*w)
 pol=mul(pol,D)
# Top degree here contains exactly two factors i; use i^2=-1 at the end.

def moments(j,var):
 if j%2:return 0
 return prod(range(1,j,2))*var**(j//2)
for v in range(3):
 P={}
 var=1/L[v][v]
 mu={(0,(i,)):-L[v][i] * var for i in range(v+1,3) if L[v][i]}
 for (a,I),cof in pol.items():
  j=I.count(v); R=tuple(i for i in I if i!=v)
  # Integrate q_v by its conditional mean and variance; Berezin pair is removed.
  pair=(1<<v)|(1<<(3+v))
  if a&pair!=pair:continue
  odd_sign=(-1)**sum((a&~pair&((1<<i)-1)).bit_count() for i in (v,3+v))
  M={(0,()):F(1)}
  for k in range(j+1):
   c=cof*odd_sign*comb(j,k)*moments(j-k,var)
   for (_,Q),u in M.items():
    plus(P,(a^pair,tuple(sorted(R+Q))),c*u)
   M=mul(M,mu)
 for i in range(v+1,3):
  for j in range(v+1,3):L[i][j]-=L[i][v]*var*L[v][j]
 pol=P
sweep=-pol[(0,())]
print('y',y,'cycle',direct,'sweep',sweep)
assert direct == sweep == F(-2,35)

```

**No universal fixed finite list of averaged moments.** This concerns arbitrary measures on prior effective response parameters, not the one particular nested measure from a fixed graph integral. It nevertheless blocks a common proposed closure step. Restrict the positive prior network conductances to their common scaling ray s>0, keeping a fixed shape. The effective response on its frontier then has k_pi=s k_i^0, with incident sum s L_0 and L_0>0. Append one edge of positive conductance a to the next frontier and eliminate the old frontier. For k_i^0≠0 the new transfer includes the elementary response entry
F_a(s)=a s k_i^0/(a+s L_0).
As a ranges over distinct positive values, these functions are linearly independent on every positive open s interval: their rational continuations have distinct simple poles at −a/L_0, with nonzero residues. This proves even the scalar average of that response cannot be deduced for all a from a fixed finite list of moments of the prior response. Indeed, restrict any proposed finite moment functions to a compact subinterval of the same ray and include the constant. Select a for which F_a is outside their span. Linear independence of the resulting finite span yields finitely many point evaluations of maximal rank (otherwise a nonzero linear combination would vanish on the interval). Thus a signed atomic measure annihilating all proposed moments but not F_a exists by finite linear algebra. Its positive and negative parts can be rescaled to two probability measures with identical given moments and distinct next response averages.

This is a rigorous obstruction even when allowing arbitrary prior moment functions, rather than just ordinary powers, provided the list is fixed before the next parameter is chosen and is required to work for arbitrary distributions. It does not exclude retaining a full Stieltjes transform, a specially tailored identity for one fixed Schwinger weight, or an exact integrated recurrence using other analytic structure.


Both code blocks were run from the repository with `PYTHONPATH=code`. The first-growth comparison returned `398672 865912 1240 996362 996362 187273`; the separate direct Fourier/Berezin comparison returned `cycle -2/35 sweep -2/35`.
