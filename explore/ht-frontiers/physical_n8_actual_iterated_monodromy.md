# Actual iterated monodromy and the canonical elliptic basis in the eight-loop family

Let G(z,w) be the signed two-time x,y fibre and F(w)=∫₀∞G(z,w) dz its three-time fibre, for the same first-growth n=8 graph and fixed exterior data as [the separated elliptic class](physical_n8_separated_jump_elliptic_derham.md). This note links an exact elliptic differential to the actual analytically continued F, not just to a formally separated jump. It does not claim anything about arithmetic of the complete real endpoint or integration over the other exterior times.

**A clean moving endpoint.** Use the b-divisor of G from [the exact two-time branch divisor](physical_n8_nonzero_arctan_cut.md), and write each a,b,c,d,L as p0(w)+p1(w)z. The exact root of b0 is
w_b=−1521567063519001/1018565573528003000.
At w_b the respective (intercept,slope) sign pairs of (a,b,c,d,L) are (--),(0,+),(-,+),(+,+),(--). In particular G near z=0 has an exact decomposition A_mer(z,w)+J(z,w) log b(z,w), where J is the nonzero algebraic x-residue coefficient from the earlier note (with a fixed nonzero reportable constant depending on log and Pfaffian conventions). J is holomorphic near this b=0 point because d,L≠0; A_mer is meromorphic along b=0 from the rational endpoint pieces and analytic terms in the local log expansion. The only other positive-z singular point at w_b among the explicit two-time formula factors is the simple c-root, strictly interior and disjoint. In the upper-half-plane branch of w, deform the z path around that root on its correct side and keep this detour fixed for a sufficiently small w disk; the deformed tail is holomorphic in w there. Branches of a,d,L can be kept along it since they are nonzero, and the large-z tail is uniformly O(z^(-5/2)): the normalized leading forms a1,b1,c1,d1,L1 and b1c1 are nonzero at w_b, so the definite two-time primitives have locally bounded coefficients after extraction of this power. This justifies using only a z=0 neighborhood to compute the monodromy of the *actual* F around w_b.

On that neighborhood put s=b(z,w), so its lower endpoint is b0(w), its upper endpoint stays nonzero and the Jacobian is 1/b1(w). A meromorphic term contributes only the algebraic simple-residue coefficient times a constant 2πi to the monodromy. A term with analytic coefficient log s has monodromy of its primitive equal to 2πi times the primitive of the analytic coefficient based at s=0; this follows by termwise integration of its convergent Taylor expansion. Consequently the actual monodromy germ is, up to fixed signs/constants,
Δ_{w_b}F(w)=algebraic(w)+2πi ∫₀^{z_b(w)} J(z,w) dz,   z_b(w)=−b0(w)/b1(w).
Here J is defined on the continued local sheet. This derivation does not commute the first discontinuity with the entire positive z ray; the moving upper limit z_b is essential. The algebraic term comes only from the rational endpoint pole residue, since the analytic portion of the arctangent expansion has no meromorphic pole at b=0.

**Second monodromy and genuine elliptic derivative.** The exact partial-fraction calculation in the de Rham note applies to the above finite z interval. On writing r=√d, the z primitive of J consists of rational terms plus f(w)√d* log[(r−√d*)/(r+√d*)], where z*=−L0/L1, d*=d(z*,w), and f is the verified nonzero rational coefficient. Continue the monodromy germ along a path to a neighborhood of
w_*=1498989990499/502509016515503000, the positive simple root of L0.
There d*=d0>0, while
d(z_b,w_*)/d0(w_*)=16244402052712429755163684280640652624016001/64656226092393887759888537996039796437020001
lies strictly between zero and one. Also b1,L1,d1 are nonzero. The lower endpoint r=√d0 therefore hits precisely one simple zero or pole of its log letter (depending on sheet), because d0−d*=d1 L0/L1 has a simple zero. The upper endpoint r=√d(z_b) stays nonzero and its log argument stays away from zero and infinity. Algebraic endpoint terms are analytic or meromorphic on the local sheets: the needed square roots at the endpoints are nonzero (in particular a(z_b)=-L(z_b)^2/d(z_b)≠0) and any vanishing L0 only yields poles in those rational terms. Thus the lower endpoint log cannot be canceled in this actual monodromy. The iterated monodromy Δ_{w_*}Δ_{w_b} F is exactly a nonzero convention constant times f(w)√d*, as an analytic germ. The possible vanishing of f at an isolated w_* does not change nonzero monodromy as a germ. For a variable upper cutoff w primitive of F, differentiation commutes with analytic continuation, so the iterated monodromy has precisely the nonexact elliptic derivative f(w)√d* dw. This does not force a named constant for a completed real endpoint.

**Canonical basis, exact cross-prime.** On Y²=q=gL1 let R=f g. There is a unique reduction
R dw/Y = d(SY)+(A+B w)dw/Y,
with S=N/(L1^7 g^10), deg N≤26. At every simple root of q, subtract the polar principal parts successively through the operator qS'+q'S/2, whose coefficient for a pole of order k is proportional to −k+1/2 and nonzero. The subtraction is Galois-compatible and therefore rational; taking S to be the sum of principal parts gives O(1/w), so the polynomial remainder has degree at most one. Uniqueness follows because any nonzero S solving a polynomial remainder cannot have a finite pole, and polynomial S produces degree at least two. This also explains the deg N≤26 bound. The exact rational linear systems over F_1000003 and F_1000033 each have full coefficient rank 29 (27 numerator coefficients and A,B), yielding respectively
(A,B)=(841091,228911) mod 1000003,
(A,B)=(830726,681570) mod 1000033.
Thus both standard basis coordinates are exactly nonzero, independently of the earlier rank-25/26 test omitting A,B. The finite-field witness is an exact proof of nonzero rational coordinates, not a reconstruction of their large numerator/denominator.

Exact replay below; choose either prime by changing the single assignment P=1000003. The rational endpoint sign and ratio calculations are independent of that choice. The cross-prime run took approximately five seconds total.

```python
from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]
@lru_cache(None)
def N(O):
 M=M0-sum((D*C[:,e]*C[:,e].T for e in O),S.zeros(8))
 # integer-scaled cycle precision
 return Ci.T*(M.inv()*M.det())*Ci

from itertools import product
def times(P,Q):
 out={}
 for a,p in P.items():
  for b,q in Q.items():
   k=tuple(x+y for x,y in zip(a,b));out[k]=out.get(k,0)+p*q
 return out
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
Mbits={}
for bits in product([0,1],repeat=4):
 O=tuple(sorted(e for e,b in zip(A3,bits) if not b))
 Mbits[bits]=N(O)
F={}
for bits in Mbits:
 F[bits]=sum(((-1)**sum(b-k for b,k in zip(bits,K))*v for K,v in Mbits.items() if all(k<=b for k,b in zip(K,bits))),S.zeros(8))
@lru_cache(None)
def h(R):
 if not R:return {(0,0,0,0):1}
 j,*Q=R;out={}
 for l,k in enumerate(Q):
  z=times({b:m[j,k] for b,m in F.items() if m[j,k]},h(tuple(Q[:l]+Q[l+1:])))
  for b,v in z.items():out[b]=out.get(b,0)+v
 return {k:v for k,v in out.items() if v}
H=h(tuple(range(8)))

def val(k,l):
 mz=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(k-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(l-1)*D*C[:,A3[3]]*C[:,A3[3]].T
 wx=D*C[:,A3[0]]*C[:,A3[0]].T;wy=D*C[:,A3[1]]*C[:,A3[1]].T
 a=mz.det();b=(mz+wx).det()-a;c=(mz+wy).det()-a
 d=(mz+wx+wy).det()-a-b-c
 ell=D*a*(C[:,A3[0]].T*mz.inv()*C[:,A3[1]])[0]
 assert b*c-a*d==ell**2
 return a,b,c,d,ell

A=val(0,0);Z=tuple(y-x for x,y in zip(A,val(1,0)));W=tuple(y-x for x,y in zip(A,val(0,1)));ZW=tuple(y-x-i-j for x,i,j,y in zip(A,Z,W,val(1,1)))
print('Hsigns',len(H),sum(1 for v in H.values() if v>0),sum(1 for v in H.values() if v<0))
forms=[(A[0],W[0]),(Z[0],ZW[0]),(A[3],W[3]),(Z[3],ZW[3])]
assert len({-S.Rational(a,b) for a,b in forms})==4
print('a0,a1,d0,d1 as (intercept,slope)',forms)
print('L terms',A[4],Z[4],W[4],ZW[4])

from math import comb
P=1000003
def rat(v):
 q=S.Rational(v);return int(q.p)*pow(int(q.q),-1,P)%P
a,b,c,d,ell=[sum(v) for v in zip(A,Z,W,ZW)]
X=-S.Rational(c,d);Q=a+b*X
assert Q== -S.Rational(ell**2,d) and Q!=0
nu=S.Rational(11,2)
J={}
for (i,j,k,l),v in H.items():J[i,j]=J.get((i,j),0)+v
res=0
for (i,j),v in J.items():
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 delta=sum(comb(i,k)*X**(i-k)*S.binomial(j+1-nu,j-k)*b**(j-k)*Q**k for k in range(min(i,j)+1))
 res=(res+rat(v)*rat(beta)*pow(int(d)%P,-j-1,P)*rat(delta))%P
print('a,b,c,d,L at z=w=1',a,b,c,d,ell)
print('Q-residue normalized',res)
assert res

print('four forms', [tuple(K[i] for K in (A,Z,W,ZW)) for i in range(5)])
for i in (1,2):
 f=[K[i] for K in (A,Z,W,ZW)]
 assert f[0]*f[3]!=f[1]*f[2]
 assert all(S.Matrix([[K[i] for K in (A,Z,W,ZW)],[K[j] for K in (A,Z,W,ZW)]]).rank()==2 for j in range(5) if j!=i)

w=S.symbols('w')
g=S.expand((A[3]+W[3]*w)*(Z[4]+ZW[4]*w)-(Z[3]+ZW[3]*w)*(A[4]+W[4]*w))
print('g factor',S.factor(g))
print('g disc',S.discriminant(g,w))
print('g at d0 root',S.sign(g.subs(w,-S.Rational(A[3],W[3]))))
print('g at L1 root',S.sign(g.subs(w,-S.Rational(Z[4],ZW[4]))))


from math import comb
nu=S.Rational(11,2)
def mk_f(w):
 u=[(int(a)+w*int(b))%P for a,b in zip(A,W)]
 v=[(int(a)+w*int(b))%P for a,b in zip(Z,ZW)]
 Ls=v[4]; z=(-u[4]*pow(Ls,-1,P))%P
 dd=(u[3]+v[3]*z)%P
 bb=(u[1]+v[1]*z)%P
 cc=(u[2]+v[2]*z)%P
 return u,v,Ls,z,dd,bb,cc
const={}
for i,j in product(range(4),repeat=2):
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):const[i,j,k]=rat(beta)*comb(i,k)*rat(S.binomial(j+1-nu,j-k))*(-1)**k%P
dp={(i+j,q):rat(S.binomial(S.Rational(7,2)-i-j,q)) for i,j in product(range(4),repeat=2) for q in range(9)}
def lin(n,a,b,k):
 return comb(n,k)*pow(a,n-k,P)*pow(b,k,P)%P if k<=n else 0
def serprod(*F):
 G=[1]+[0]*8
 for H1 in F:G=[sum(G[j]*H1[i-j] for j in range(i+1))%P for i in range(9)]
 return G
def evaluate(w):
 u,v,Ls,z,dd,bb,cc=mk_f(w)
 H2={}
 for (i,j,k,l),h in H.items():
  q=H2.setdefault((i,j),[0]*4);q[k]=(q[k]+int(h)*pow(w,l,P))%P
 rs=0
 for (i,j),ht in H2.items():
  hs=[sum(ht[k]*comb(k,q)*pow(z,k-q,P) for k in range(q,4))%P for q in range(9)]
  for k in range(min(i,j)+1):
   cs=[lin(i-k,-cc%P,-v[2]%P,q) for q in range(9)]
   bs=[lin(j-k,bb,v[1],q) for q in range(9)]
   ds=[dp[i+j,q]*pow(dd,3-i-j-q,P)*pow(v[3],q,P)%P for q in range(9)]
   rs=(rs+serprod(hs,cs,bs,ds)[8-2*k]*const[i,j,k]*pow(Ls,2*k-9,P))%P
 return rs,(dd*Ls)%P,Ls
if P==1000003: assert evaluate(1)[0]==668068
Q=[]
for w in range(1,34):
 f,g,l= evaluate(w)
 gd=(int(W[3])*l+int(ZW[4])*(int(A[3])+w*int(W[3]))-int(ZW[3])*(int(A[4])+w*int(W[4]))-int(W[4])*(int(Z[3])+w*int(ZW[3])))%P
 ld=int(ZW[4])%P
 q=g*l%P; qp=(gd*l+g*ld)%P
 D=pow(l,7,P)*pow(g,10,P)%P
 logD=(7*ld*pow(l,-1,P)+10*gd*pow(g,-1,P))%P
 row=[]
 for k in range(27):
  S0=pow(w,k,P)*pow(D,-1,P)%P
  Sp=(k*pow(w,k-1,P)*pow(D,-1,P)-S0*logD)%P
  row.append((q*Sp+qp*pow(2,-1,P)*S0)%P)
 Q.append(row+[1,w,f*g%P])
def rank(M):
 M=[r[:] for r in M]; k=0
 for j in range(len(M[0])):
  piv=next((i for i in range(k,len(M)) if M[i][j]%P),None)
  if piv is None:continue
  M[k],M[piv]=M[piv],M[k]
  a=pow(M[k][j],-1,P)
  for i in range(k+1,len(M)):
   if M[i][j]:M[i]=[(x-M[i][j]*a*y)%P for x,y in zip(M[i],M[k])]
  k+=1
 return k

def solve(T):
 T=[r[:] for r in T]; k=0
 for j in range(len(T[0])-1):
  piv=next((i for i in range(k,len(T)) if T[i][j]%P),None)
  if piv is None:continue
  T[k],T[piv]=T[piv],T[k]
  a=pow(T[k][j],-1,P);T[k]=[a*v%P for v in T[k]]
  for i in range(len(T)):
   if i!=k and T[i][j]:
    T[i]=[(x-T[i][j]*y)%P for x,y in zip(T[i],T[k])]
  k+=1
 assert k==len(T[0])-1 and all(not any(row) for row in T[k:])
 return [r[-1] for r in T[:k]]
print('canonical de Rham residues p, rank, A, B',P,rank([r[:-1] for r in Q]),*solve(Q)[-2:])

w0=-S.Rational(A[1],W[1]); ws=-S.Rational(A[4],W[4])
def ds(w):
 return [tuple(K[i]+w*J[i] for K,J in [(A,W),(Z,ZW)]) for i in range(5)]
print('pinch b0',w0, 'signs a,b,c,d,L',[(S.sign(a),S.sign(b)) for a,b in ds(w0)])
print('L0 root',ws,'signs a,b,c,d,L',[(S.sign(a),S.sign(b)) for a,b in ds(ws)])
q=ds(ws); zb=-q[1][0]/q[1][1]; D_b=q[3][0]+q[3][1]*zb
print('at L0 root ratio d(z_b)/d0=',D_b/q[3][0], 'z_b',zb)

```

## Orientation and contour details for cold audit

At the interior c root z_c>0 above, ∂_z c=c1(w_b)>0 and ∂_w c=W_c+ZW_c z_c>0 from the listed positive coefficients. Hence dz_c/dw<0, and on approaching w_b from Im w>0 the root lies below the positive real z line. Choose a sufficiently small semicircular detour *above* its real position, disjoint from the z=0 neighborhood. For small w in the disk its root remains within the detour disk and never meets the contour. Along this fixed detour, all other explicit factors remain nonzero by their verified signs at w_b and continuity, shrinking the disks if needed. The deformed contour agrees with the upper germ by a homotopy in the c-root-free region; it need not agree with the lower principal boundary. There is no other positive interior root and the large-z leading coefficients are all nonzero, giving the uniform holomorphic tail just described.

With counterclockwise monodromy and J defined as the actual coefficient in G=A_mer+J log b, fix z=epsilon sufficiently small and put s=b. Its upper value remains nonzero near w_b and has no winding. The lower value b0 winds once. Write Atilde=A_mer/b1 and Jtilde=J/b1 in the s coordinate. The meromorphic primitive variation is 2πi res_s=0 Atilde. The log primitive can be written log(s) T(s)−∫₀^s T(u)/u du with T(s)=∫₀^s Jtilde(u,w)du, so its variation is 2πi T(s). Subtracting the lower primitive in the definite integral therefore yields the exact signed identity
Δ_{w_b}F = −2πi res_s=0 Atilde + 2πi ∫₀^{z_b(w)} J dz.
Atilde differs from the rational square-root x endpoint term only by products of Jtilde and logs of analytic nonzero functions; these products are holomorphic at s=0 and make no contribution to the residue. The remaining meromorphic residue is evaluated by finite derivatives at z_b and is algebraic in w. Near w_* its radicals are analytic because d(z_b)>0 and a(z_b)=−L(z_b)^2/d(z_b)≠0 (z_b≠0, L0=0, L1≠0). The other rational endpoint expressions of the z primitive have radicals √d0,√d(z_b),√d* nonzero at w_*; only their rational denominators can vanish. They have no log variation there. On a sheet with matching positive √d0 and √d* at w_*, the lower logarithmic endpoint has a simple zero, its variation enters with a minus from the definite integral, and the iterated result is −(2πi)^2 times the local z residue of J. On a sheet with opposite signs the equivalent reciprocal-letter formula gives the corresponding residue/orientation convention. This is a nonzero function-germ assertion and a nonexact elliptic derivative for the moving upper cutoff, not a determination of the function class after arbitrary further identities and not a statement about any fixed numerical period.

Independent runs at both stated primes reproduced the full-rank basis systems, both coefficients, and the rational endpoint signs and ratios.
