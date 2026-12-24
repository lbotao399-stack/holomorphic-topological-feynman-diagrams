# Complete strict six-loop graph: exact radial Beta reduction and K4,3 scalar-master pole test

Use the actual nonbipartite strict six-loop graph G and fixed balanced source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1). Set chart b=34. Then G/b is exactly K4,3 (four leaves 0,7,2,5 attached to three central ports 1,6,3=4). This note gives a controlled full beta reduction of the bare or finitely marked graph and shows that the usual K4,3 scalar master integrands cannot absorb one new divisor pointwise. It does not assert failure of IBP or equality of integrated periods, and does not evaluate the final simplex.

**Exact radial formula.** Put t_e=rρ_e for all e≠b, with r>0 and positive projective simplex ρ satisfying Σρ_e=1. Its nonnegative Lebesgue Jacobian is r^(2n−1), n=6. Let `C0` be the cycle columns excluding b, c=C_b, M0=C0 diag(ρ) C0ᵀ, U0=det M0, κ=cᵀM0⁻¹c. M0 is positive definite because a non-loop edge alone cannot support a nonzero circulation, and κ>0 since b is not a bridge. Set v=M0⁻¹c, u=Cᵀv, z=1/(r+κ), and choose any fixed particular edge flow g with Bᵀg=λ (the cut flow used in replay is valid). Let d=C0 diag(ρ) g_{nonb}. Sherman–Morrison yields exactly
U=r^(n−1) U0(r+κ),
CᵀM⁻¹C = r^(-1)(CᵀM0⁻¹C − z u uᵀ),
y=y∞−z y∞_b u,   y∞=g−CᵀM0⁻¹ d.
The last identity follows by solving x=−M⁻¹(r d+c g_b) in cycle coordinates. It supplies the precise homogeneous source factors for bare, quadratic or any fixed marked word.

Let c_j(ρ) be the signed exterior coefficients of the polynomial N_ρ(z) obtained using the covariance CᵀM0⁻¹C−z u uᵀ, the current y∞−z y∞_b u, and any chosen current mark, with the Pf factor either included once or suppressed consistently. These are finite explicit Wick/Grassmann coefficients. In the bare case and mark of total degree m, deg_z N≤n−1+m. For the bare proof, represent the top Gaussian formally as cycle flow J0+αu, with α Wick variance −z, and write the hol row as y∞+βu, β=−z y∞_b. The shifted stacked determinant block [α C diag u; β C diag u] has rank at most n for every α,β, so its terms have total degree≤n. Wick retains only even α powers and replaces α^r by degree r/2 in z. The possible degree-n pure β^n term vanishes: J0 and u both lie in the cycle space, so their two stacked blocks have the row relation (u_coord,−J0_coord). Hence only 0≤j≤n−1, and marking adds at most m. Also c_0=0: at t_b=0, M0 is positive, the complete normalized physical form is analytic and basic (radial hol contraction by stationarity; top by symmetric Wick IBP), hence its coefficient on the wedge of all non-b edges vanishes. More explicitly any horizontal (E−1)-form is locally a scalar multiple of contraction of the full wedge by the radial field, and the coefficient in question contains t_b. Current marks are homogeneous of weight zero, so the same applies to the marked form.

Combining the r powers from volume, determinant and top Wick gives exactly
I = ∫_(ρ simplex) U0^(-3/2) Σ_{j=1}^{n−1+m} c_j(ρ) κ^(-j) B(3/2,j) dρ.
Indeed ∫₀∞ r^(1/2)(r+κ)^(-3/2−j) dr=κ^(-j)B(3/2,j). The five weights for the bare n=6 are 2/3,4/15,16/105,32/315,256/3465. Sign and overall Pf convention are exactly those in c_j. This is a full projective reduction, not a cutoff slice. Each displayed reduced term is individually absolutely convergent: after u=κ/(r+κ), the original absolute radial integral is the finite-dimensional weighted norm ∫₀¹ (1−u)^(1/2) |Σ c_j κ^(-j)u^j| du/u. It is a norm on polynomials of this bounded degree with zero constant. Each coefficient times its Beta weight is bounded by a uniform finite constant times this norm, by finite-dimensional norm equivalence. Integrate the bound over ρ using the already-proved strict sector absolute convergence of the original full physical period. Thus no divergent separated scalar terms are smuggled into this formula.

**Actual extra divisor.** Write K=U0 κ. The deletion–contraction determinant identity gives K=U(G−b), while U0=U(G/b). In G−b the two twin-star branches are K2,3 graphs A,B sharing exactly vertices {1,6}. A spanning tree of their parallel gluing connects the shared ports through exactly one branch, while the other supplies a separating two-forest. Thus K=U_A F_B+F_A U_B, with F_i the cotree polynomial of port-separating spanning two-forests. This describes the new two-port denominator and separates it geometrically from the ordinary K4,3 Kirchhoff denominator U0.

For the actual fixed bare source, K gives a true fifth-order pole. To see it exactly, extend ρ projectively and take its first coordinate x and others 2,3,...,12. Then
K=265473x+2517522, U0=3098583x+16451870,
so K=0 at x=−839174/88491 and U0(root)=−381469287424/29497≠0. All coordinates nonzero, and dK/dx≠0. Reducing this rational fixture mod 1000003 gives x=981404, U0=79495, K=0. Exact signed numerator coefficient vector in degrees 0,...,9 reduces to
(0,36797,457936,132425,468140,442572,0,0,0,0).
Thus c5 is exactly nonzero at this smooth K=0 point; all denominators of c5 and of the listed Beta factor are units. By the exact degree bound, the highest pole κ^(-5) cannot be canceled by the lower terms, which are meromorphic with at most fourth-order poles and whose coefficients use only U0 in their denominators. The square root U0^(-3/2) is nonzero and analytic on a local sheet there. Therefore ordinary scalar K4,3 forms with only coordinate and U0 poles, including finite sums of cotree-numerator index shifts, cannot reproduce this radially integrated density pointwise. This is not an obstruction to identities differing by total derivatives, IBP, or equality of the integrated scalar values; such reductions would have to control this additional divisor.

Exact short rational determinant replay for the K=0 point:

```python

import sympy as S
from htk.graph import Graph
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
C=S.Matrix(Graph(8,E).cycle_matrix()); x=S.symbols('x')
T=[x]+list(range(2,13))
M=C[:,:-1]*S.diag(*T)*C[:,:-1].T;c=C[:,-1]
K=S.expand((M+c*c.T).det()-M.det()); U=S.expand(M.det()); a=S.solve(K,x)[0]
print('K',K,'U',U,'root',a,'U(root)',U.subs(x,a))

```

Exact modular replay (physical universal Pf factor can be restored at the end; its nonzero global value does not affect the pole):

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

from itertools import combinations
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
g=Graph(8,E);C=g.cycle_matrix(); n=len(C);R=[i for i,e in enumerate(E) if e in {(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}]
g0=[int(i in R) for i in range(12)]+[pow(1000,-1,p)]
c=[[r[-1]] for r in C];Cx=[r[:-1] for r in C]
def detpair(t):
 M=mul([[c*te for c,te in zip(r,t)] for r in Cx],tr(Cx));U=determinant(M)
 X=[r[:] for r in M]
 for i in range(n):
  for j in range(n):X[i][j]=(X[i][j]+c[i][0]*c[j][0])%p
 return M,U,(determinant(X)-U)%p
def poly(A,B):
 C=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):C[i+j]=(C[i+j]+a*b)%p
 return C
def run(t):
 M,U,K=detpair(t);Mi,_=inv(M)
 V=mul(Mi,c); v=[x[0] for x in mul(tr(C),V)]
 K0=mul(mul(tr(C),Mi),C)
 d=mul(Cx,[[(te*g0[i])%p] for i,te in enumerate(t)])
 w=[x[0] for x in mul(mul(tr(C),Mi),d)]
 y=[(g0e-we)%p for g0e,we in zip(g0,w)]
 H=[[y[i],-y[-1]*v[i]%p] for i in range(12)]
 @lru_cache(None)
 def haf(I):
  if not I:return [1]
  a,*J=I;out=[0]*(len(I)//2+1)
  for k,b in enumerate(J):
   q=poly([K0[a][b],-v[a]*v[b]%p],haf(tuple(J[:k]+J[k+1:])))
   out=[(a+b)%p for a,b in zip(out,q)]
  return out
 Q=[0]*10
 for I in combinations(range(12),6):
  J=tuple(j for j in range(12) if j not in I)
  a=determinant([[r[i] for i in I] for r in C]);b=determinant([[r[j] for j in J] for r in C])
  if not a*b:continue
  A=((-1)**sum(i>j for i in I for j in J)*a*b)%p
  B=haf(I)
  for j in J:B=poly(B,H[j])
  Q=[(a+A*b)%p for a,b in zip(Q,B)]
 print('tuple',t,'U,K',U,K,'c',Q)
 assert Q[0]==0
 return Q
t=list(range(1,13))
run(t)
for i in range(12):
 t0=t[:];t1=t[:];t0[i]=0;t1[i]=1
 a=detpair(t0)[2];b=detpair(t1)[2]
 if a==b:continue
 t0[i]=-a*pow(b-a,-1,p)%p
 if detpair(t0)[1]:
  run(t0);break

```

The exact replay in this note was independently rerun. No new complete numerical or closed-form evaluation is inferred.
