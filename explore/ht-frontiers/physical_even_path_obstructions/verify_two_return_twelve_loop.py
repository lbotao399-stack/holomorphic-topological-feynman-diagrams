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

e=E.index((0,4));assert e in J


returnPairs=[(0,4),(0,4),(1,7),(1,7)]
returnEdges=[E.index(pair) for pair in returnPairs]
assert all(q in J for q in returnEdges)
E=E+[(u,k+10) for k,pair in enumerate(returnPairs) for u in pair]
Cp=S.zeros(12,len(E));Cp[:8,:17]=C
for k in range(4):
 Cp[8+k,returnEdges[k]]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
newI=tuple(18+2*k for k in range(4));I=I+list(newI)
B=S.Matrix(Graph(14,E).incidence())
assert B.T*C.T==S.zeros(13,12)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==13
for mask in range(1,1<<14):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3
D=1000000

from sys import argv
WIDTH=int(argv[2]) if len(argv)>2 else 1000000001
CROSS=int(argv[3]) if len(argv)>3 else 1
M0=C*S.diag(*[WIDTH if j in newI else (CROSS if j in returnEdges else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]
@lru_cache(None)
def N(O):
 M=M0-sum((D*C[:,e]*C[:,e].T for e in O),S.zeros(12))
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
 F[bits]=sum(((-1)**sum(b-k for b,k in zip(bits,K))*v for K,v in Mbits.items() if all(k<=b for k,b in zip(K,bits))),S.zeros(12))
@lru_cache(None)
def h(R):
 if not R:return {(0,0,0,0):1}
 j,*Q=R;out={}
 for l,k in enumerate(Q):
  z=times({b:m[j,k] for b,m in F.items() if m[j,k]},h(tuple(Q[:l]+Q[l+1:])))
  for b,v in z.items():out[b]=out.get(b,0)+v
 return {k:v for k,v in out.items() if v}
H=h(tuple(range(12)))
assert all(max(k)<=5 for k in H)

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
P=int(argv[1]) if len(argv)>1 else 1000003
def rat(v):
 q=S.Rational(v);return int(q.p)*pow(int(q.q),-1,P)%P
a,b,c,d,ell=[sum(v) for v in zip(A,Z,W,ZW)]
X=-S.Rational(c,d);Q=a+b*X
assert Q== -S.Rational(ell**2,d) and Q!=0
nu=S.Rational(15,2)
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
assert S.degree(g,w)==2 and S.discriminant(g,w)!=0 and ZW[4]!=0
assert g.subs(w,-S.Rational(Z[4],ZW[4]))!=0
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
for i,j in product(range(6),repeat=2):
 beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):const[i,j,k]=rat(beta)*comb(i,k)*rat(S.binomial(j+1-nu,j-k))*(-1)**k%P
dp={(i+j,q):rat(S.binomial(S.Rational(11,2)-i-j,q)) for i,j in product(range(6),repeat=2) for q in range(13)}
def lin(n,a,b,k):
 return comb(n,k)*pow(a,n-k,P)*pow(b,k,P)%P if k<=n else 0
def serprod(*F):
 G=[1]+[0]*12
 for H1 in F:G=[sum(G[j]*H1[i-j] for j in range(i+1))%P for i in range(13)]
 return G
def evaluate(w):
 u,v,Ls,z,dd,bb,cc=mk_f(w)
 H2={}
 for (i,j,k,l),h in H.items():
  q=H2.setdefault((i,j),[0]*6);q[k]=(q[k]+int(h)*pow(w,l,P))%P
 rs=0
 for (i,j),ht in H2.items():
  hs=[sum(ht[k]*comb(k,q)*pow(z,k-q,P) for k in range(q,6))%P for q in range(13)]
  for k in range(min(i,j)+1):
   cs=[lin(i-k,-cc%P,-v[2]%P,q) for q in range(13)]
   bs=[lin(j-k,bb,v[1],q) for q in range(13)]
   ds=[dp[i+j,q]*pow(dd,5-i-j-q,P)*pow(v[3],q,P)%P for q in range(13)]
   rs=(rs+serprod(hs,cs,bs,ds)[12-2*k]*const[i,j,k]*pow(Ls,2*k-13,P))%P
 return rs,(dd*Ls)%P,Ls

Q=[]
for w in range(1,53):
 f,g,l= evaluate(w)
 gd=(int(W[3])*l+int(ZW[4])*(int(A[3])+w*int(W[3]))-int(ZW[3])*(int(A[4])+w*int(W[4]))-int(W[4])*(int(Z[3])+w*int(ZW[3])))%P
 ld=int(ZW[4])%P
 q=g*l%P; qp=(gd*l+g*ld)%P
 D=pow(l,11,P)*pow(g,16,P)%P
 logD=(11*ld*pow(l,-1,P)+16*gd*pow(g,-1,P))%P
 row=[]
 for k in range(43):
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
v=tuple(solve(Q)[-2:]);rk=rank([r[:-1] for r in Q]);assert rk==45 and v=={1000003:(624344,947314),1000033:(290151,457311)}[P]
print('canonical de Rham residues p, rank, A, B',P,rk,*v)

w0=-S.Rational(A[1],W[1]); ws=-S.Rational(A[4],W[4])
def ds(w):
 return [tuple(K[i]+w*J[i] for K,J in [(A,W),(Z,ZW)]) for i in range(5)]
print('pinch b0',w0, 'signs a,b,c,d,L',[(S.sign(a),S.sign(b)) for a,b in ds(w0)])
print('L0 root',ws,'signs a,b,c,d,L',[(S.sign(a),S.sign(b)) for a,b in ds(ws)])
q=ds(ws); zb=-q[1][0]/q[1][1]; D_b=q[3][0]+q[3][1]*zb
print('at L0 root ratio d(z_b)/d0=',D_b/q[3][0], 'z_b',zb)


assert all(a>0 and b>0 for a,b in zip(W,ZW))
assert [(S.sign(a),S.sign(b)) for a,b in ds(w0)]==[(-1,-1),(0,1),(-1,1),(1,1),(-1,-1)]
assert [(S.sign(a),S.sign(b)) for a,b in ds(ws)]==[(1,1),(1,1),(1,1),(1,1),(0,1)]
assert 0 < D_b/q[3][0] < 1 and zb<0
assert w0<0<ws
print('strict cuts / squarefree / contours exact checks pass')
