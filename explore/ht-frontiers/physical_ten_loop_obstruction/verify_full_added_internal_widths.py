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

A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
assert C[:, A3].rank() == 4
assert C[:, [e for e in range(C.cols) if e not in A3]].rank() == C.rows
print('active Gram rank 4; complement spans the base cycle precision', flush=True)
def forms(M0):
 def calc(z,w):
  M=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(z-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(w-1)*D*C[:,A3[3]]*C[:,A3[3]].T
  Q=D*C[:,A3[0]]*C[:,A3[0]].T;R=D*C[:,A3[1]]*C[:,A3[1]].T
  a=M.det(); b=(M+Q).det()-a; c=(M+R).det()-a
  d=(M+Q+R).det()-a-b-c
  L=D*a*(C[:,A3[0]].T*M.inv()*C[:,A3[1]])[0]
  assert b*c-a*d==L**2
  return (a,b,c,d,L)
 A=calc(0,0); Z=tuple(b-a for a,b in zip(A,calc(1,0))); W=tuple(b-a for a,b in zip(A,calc(0,1)))
 ZW=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,calc(1,1)))
 return A,Z,W,ZW

a,b,z,w=S.symbols("a b z w")
es=[E.index((8,9)),E.index((0,4))]
assert es[0] in I and es[1] not in I and all(e not in A3 for e in es)
def interpolation(bits,vals):
 return tuple(sum(vals[i][k]*S.prod(x if i[j] else 1-x for j,x in enumerate(bits)) for i in vals) for k in range(len(next(iter(vals.values())))))
from itertools import product
ff={}
for i in product(range(2),repeat=2):
 MM=M0+sum(((i[j]-1)*(D if j==0 else 1)*C[:,e]*C[:,e].T for j,e in enumerate(es)),S.zeros(8))
 ff[i]=forms(MM)
G=[interpolation((a,b),{i:ff[i][j] for i in ff}) for j in range(4)]
A,Z,W,ZW=G
U=[S.expand(x+w*y) for x,y in zip(A,W)]
V=[S.expand(x+w*y) for x,y in zip(Z,ZW)]
L=V[4];g=S.factor(U[3]*L-V[3]*U[4]);print('g factors',g)

fs=[x for x,e in S.factor_list(g*L)[1] if x.has(w)]
assert len(fs)==3 and all(S.degree(f,w)==1 for f in fs)
As=[S.Poly(f,w).nth(1) for f in fs]; Bs=[S.Poly(f,w).nth(0) for f in fs]
ds=[S.expand(As[i]*Bs[j]-As[j]*Bs[i]) for i,j in [(0,1),(0,2),(1,2)]]
F=S.Poly(S.prod(As)*S.prod(ds),a,b)
F0=S.Poly(F.eval(b,0),a);F1=S.Poly(F.eval(b,1),a)


rr=S.Rational(1000001001,1000)
alo=S.Rational(1,1002);ahi=S.Rational(1,1000)

# All following polynomials retain the effective return width b.
B0=[S.expand((A[i]+W[i]*w).subs(a,1)) for i in range(5)]
B1=[S.expand((Z[i]+ZW[i]*w).subs(a,1)) for i in range(5)]
Ws=[S.expand(W[i].subs(a,1)) for i in range(5)]
Vs=[S.expand(ZW[i].subs(a,1)) for i in range(5)]
bm=(alo+ahi)/2
wB=S.cancel(-B0[1].subs({w:0,b:bm})/Ws[1].subs(b,bm))
wL=S.cancel(-B0[4].subs({w:0,b:bm})/Ws[4].subs(b,bm))
zC=S.cancel(-B0[2].subs({w:wB,b:bm})/B1[2].subs({w:wB,b:bm}))
rB=S.Rational(1,10**10);rL=S.Rational(1,10**9)
rC=S.Rational(1,10**6);z0=S.Rational(1,10**4)
u,v=S.symbols('u v',real=True)
from math import comb
@lru_cache(None)
def bern1(f):
 g=S.Poly(S.expand(f.subs(b,alo+(ahi-alo)*v)),v)
 if g.is_zero:return [S.Integer(0)]
 n=g.degree()
 return [sum(g.nth(i)*S.Rational(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
def lo(f):return min(bern1(S.expand(f)))
def hi(f):return max(bern1(S.expand(f)))
def ua(f):return max(abs(lo(f)),abs(hi(f)))
def la(f):return max(lo(f),-hi(f),0)
def cc(f):return S.expand(f.subs(w,wB))
def at0(i,z):return cc(B0[i]+z*B1[i])
def wp(i,z):return Ws[i]+z*Vs[i]
assert rB*la(Ws[1])>ua(cc(B0[1]))
assert rL*la(Ws[4])>ua(B0[4].subs(w,wL))
assert zC-rC>z0>0
# i != b,c has no zero on plain positive real z outside detour, by same-sign intercept and slope.
for i,sgn in [(0,-1),(3,1),(4,-1)]:
 assert lo(sgn*cc(B0[i]))>rB*ua(Ws[i])
 assert lo(sgn*cc(B1[i]))>rB*ua(Vs[i])
# Slopes and proximity of the b and c roots, valid on the whole w disk.
for i,z0i,rad in [(1,S.Integer(0),z0),(2,zC,rC)]:
 assert lo(cc(B1[i]))>rB*ua(Vs[i])
 assert ua(at0(i,z0i))+rB*ua(wp(i,z0i))<rad*(lo(cc(B1[i]))-rB*ua(Vs[i]))
# c root lies below the real z integration line at an upper w anchor.
assert hi(B0[2].subs(w,0)*Vs[2]-B1[2].subs(w,0)*Ws[2])<0
# No other form has a zero in the b endpoint disk or in the c detour disk.
for zbar,rad,exc in [(S.Integer(0),z0,1),(zC,rC,2)]:
 for i in range(5):
  if i==exc:continue
  assert la(at0(i,zbar))>rB*ua(wp(i,zbar))+rad*ua(cc(B1[i]))+rB*rad*ua(Vs[i])
print('FIRST: uniform w disk, local b disk, fixed upper c z semicircle and positive-real tail verified')
# Complete candidate algebraic divisors for the second separated primitive:
# each endpoint is z=0, z_b=-b0/b1 or z_*=-L0/L1; all possible
# evaluations and algebraic rationalization denominators are in this list.
points={}
for i in range(5):
 points['intercept'+str(i)]=B0[i]
 points['slope'+str(i)]=B1[i]
for i in range(5):
 for j in range(i+1,5):
  points['pair'+str(i)+str(j)]=S.expand(B0[i]*B1[j]-B0[j]*B1[i])
assert all(P!=0 for P in points.values())
for name,P in points.items():
 if name=='intercept4':continue
 h0=P.subs(w,wL)
 rem=sum(rL**k*ua(S.diff(P,w,k).subs(w,wL)/S.factorial(k)) for k in range(1,S.degree(P,w)+1))
 assert la(h0)>rem,(name,la(h0),rem)
print('SECOND: all catalogue factors except L0 are units on the same w disk; L0 has one root inside')
# Fixed based path from 1 to the top of the second disk, avoiding all algebraic divisors.
def bern2_lo(g):
 P=S.Poly(S.expand(g),u,v)
 if P.is_zero:return 0
 n,m=P.degree(u),P.degree(v)
 cs=dict(P.terms())
 return min(sum(cs.get((i,j),0)*S.Rational(comb(k,i)*comb(l,j),comb(n,i)*comb(m,j)) for i in range(k+1) for j in range(l+1)) for k in range(n+1) for l in range(m+1))
def test(P,w0,w1,depth=0):
 # Coefficients are Q(i), parameters u,v are real in [0,1].
 t0=S.expand(P.subs({w:w0+(w1-w0)*u,b:alo+(ahi-alo)*v}))
 re,im=[S.expand(q) for q in t0.as_real_imag()]
 if bern2_lo(re*re+im*im)>0:return 1,depth
 assert depth<24,(P,w0,w1)
 mid=(w0+w1)/2
 a,b0=test(P,w0,mid,depth+1);d,e=test(P,mid,w1,depth+1)
 return a+d,max(b0,e)
nodes=[S.Integer(1),1+S.I,wL+S.I,wL+S.I*rL]
maxd=0;tots=0
for P in points.values():
 for w0,w1 in zip(nodes,nodes[1:]):
  ct,dp=test(P,w0,w1)
  maxd=max(maxd,dp);tots+=ct
print('SECOND APPROACH: fixed polyline, total Bernstein subsegments',tots,'max depth',maxd)
print('exact centres and radii',wB,rB,zC,rC,wL,rL)

# The moving labels retain all real sign rows and the strict second upper ratio.
def cross(F,G,j):
 return [S.expand(x*Ws[j]-y*G) for x,y in zip(F,Ws)]
a0=[P.subs(w,0) for P in B0];a1=[P.subs(w,0) for P in B1]
for j,signs in [(1,[(-1,-1),(0,1),(-1,1),(1,1),(-1,-1)]),
 (4,[(1,1),(1,1),(1,1),(1,1),(0,1)])]:
 pp=[S.expand(x*Ws[j]-y*a0[j]) for x,y in zip(a0,Ws)]
 ss=[S.expand(x*Ws[j]-y*a0[j]) for x,y in zip(a1,Vs)]
 for (sgn0,sgn1),p0,s0 in zip(signs,pp,ss):
  if sgn0:assert lo(sgn0*p0)>0
  else:assert p0==0
  assert lo(sgn1*s0)>0
 if j==4:
  Rn=pp[3]*ss[1]-ss[3]*pp[1];Rd=pp[3]*ss[1]
  assert lo(4*Rn-Rd)>0 and lo(13*Rd-50*Rn)>0

# Complete six secondary endpoint checks for these specific fixed s endpoints.
Qfull=S.expand((b*g*L).subs(a,1))
f0=[S.expand(f.subs(a,1)) for f in fs]
events=[]
for e,opp in [(alo,ahi),(ahi,alo)]:
 for i,f in enumerate(f0):
  fw=S.Poly(f.subs(b,e),w)
  assert fw.degree()==1
  we=-fw.nth(0)/fw.nth(1)
  assert all(fj.subs({w:we,b:e})!=0 for k,fj in enumerate(f0) if k!=i)
  Qp=S.Poly(Qfull.subs(w,we),b)
  assert Qp.degree()==4 and S.gcd(Qp,Qp.diff()).degree()==0
  assert Qp.eval(opp)!=0
  events.append(we)
assert len(set(events))==6 and 1 not in events
assert alo<ahi
print("SECONDARY: six distinct finite endpoint events on smooth fibers, other endpoint and base avoid")
print('width interval b=',alo,ahi)
print('fractional deviations of moving w endpoints',
      float(ua(cc(B0[1]))/(rB*la(Ws[1]))),
      float(ua(B0[4].subs(w,wL))/(rL*la(Ws[4]))))

assert all(lo(x)>0 for x in Ws+Vs)
gap=min(abs(x-y) for i,x in enumerate(events) for y in events[:i])
assert gap > S.Rational(1,10**21)
print('minimum secondary gap =',gap)
print('full effective-width range common contours certified')

bmid=S.Rational(1,1001)
for e,opp in [(ahi,bmid),(bmid,ahi)]:
 ex=[]
 for i,f in enumerate(f0):
  fw=S.Poly(f.subs(b,e),w); assert fw.degree()==1
  ww=-fw.nth(0)/fw.nth(1);ex.append(ww)
  Qp=S.Poly(Qfull.subs(w,ww),b)
  assert Qp.degree()==4 and S.gcd(Qp,Qp.diff()).degree()==0 and Qp.eval(opp)!=0
 assert len(set(ex))==3
Wtail=[]
for f in f0:
 t=S.Poly(f,w); sl,intr=t.nth(1),t.nth(0)
 assert sl.subs(b,alo)*sl.subs(b,bmid)>0
 assert S.expand(S.diff(sl,b)*intr-sl*S.diff(intr,b))!=0
 ends=[-intr.subs(b,u)/sl.subs(b,u) for u in (alo,bmid)]
 Wtail.append((min(ends),max(ends)))
root0=[]
for f in f0:
 tt=S.Poly(f.subs(b,ahi),w);root0.append(-tt.nth(0)/tt.nth(1))
gap0=min(min(abs(w0-a),abs(w0-z)) for w0 in root0 for a,z in Wtail)
assert all(not a<=w0<=z for w0 in root0 for a,z in Wtail)
print('full inactive/active splitting: all s=0 endpoint events outside every tail root band')
print('minimum separation from tail exact',gap0,float(gap0))
