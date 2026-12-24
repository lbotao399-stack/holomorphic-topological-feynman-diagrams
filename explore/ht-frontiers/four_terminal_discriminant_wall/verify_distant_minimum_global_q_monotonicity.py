import sympy as s
from sympy.polys.rings import ring
from functools import lru_cache
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]


from math import comb,factorial
z,k=s.symbols('z k')
R=s.Rational
U=[]; Nnorm=0
for j,vv in enumerate(Qs):
 u=s.factor((96*(1-z)*z**2*vv.as_expr()).subs(bs,1/z))
 a,d=s.fraction(u);p=[2,2,1,0][j]
 assert s.expand(d-(1+t)**p)==0
 Nnorm+=sum(map(abs,s.Poly(a,x,z,t).coeffs()))
 pol=s.Poly(a,t)
 assert pol.degree()<=3+p
 U.append(s.Poly(s.expand(sum(c*k**i*(1-k)**(3+p-i) for (i,),c in pol.terms())),x,z,k))
assert Nnorm<15000
def bcoef(cs,lo,hi):
 d=len(cs)-1
 loc=[sum(cs[i]*comb(i,a)*lo**(i-a)*(hi-lo)**a for i in range(a,d+1)) for a in range(d+1)]
 return [sum(loc[a]*R(comb(i,a),comb(d,a)) for a in range(i+1)) for i in range(d+1)]
def bound(A,z0,z1,k0,k1):
 ds=max(i for i,j in A);es=max(j for i,j in A)
 B=[bcoef([A.get((i,j),0) for j in range(es+1)],k0,k1) for i in range(ds+1)]
 C=[bcoef([B[i][j] for i in range(ds+1)],z0,z1) for j in range(es+1)]
 return min(v for c in C for v in c),max(v for c in C for v in c)


from math import lcm

U=[s.Poly(u.as_expr()*(1-(1+z)*k*x)**(2-[2,2,1,0][j]),x,z,k) for j,u in enumerate(U)]
for j,u in enumerate(U):
 raw=96*(1-z)*z**2*(1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**2
 direct=(1-k)**3*raw.subs(bs,1/z).subs(t,k/(1-k))
 assert s.cancel(direct-u.as_expr())==0
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H

M,N=50,40
from collections import defaultdict
S=2**(4*M+2*max(u.degree(x) for u in U)+2*N+6)*factorial(N+4)
mu=[R(comb(2*n,n),4**n) for n in range(M+N+20)]
A=defaultdict(int)
from functools import lru_cache
@lru_cache(None)
def jetc(i,j,n,m):
 return S*(2*n+1)*mu[n]*mu[i+n+m]/((m+j+1)*factorial(m))
for j,P in enumerate(U):
 for (i,g,l),v in P.terms():
  for n in range(M+1):
   for m in range(N+1):
    ck=v*jetc(i,j,n,m)
    assert ck.q==1
    ck=int(ck)
    for u in range(n+1):
     A[g+u,l+n,m+j]+=ck*comb(n,u)
D=defaultdict(int)
K=defaultdict(int)
Z=defaultdict(int)
for (i,j,l),v in A.items():
 D[i,j,l]-=v
 if l:D[i,j,l-1]+=l*v
 K[i,j,l]+=(3-j)*v
 if j:K[i,j-1,l]+=j*v
 if i:Z[i-1,j,l]+=i*v
def comb_poly(B,C,a,b):
 R0=defaultdict(lambda:R(0))
 for k,v in B.items():R0[k]+=a*v
 for k,v in C.items():R0[k]+=b*v
 return R0
# Convert one tensor axis exactly over an interval, or evaluate it at a point.
def convert(A,axis,lo,hi):
 from itertools import product
 ds=[max(i[k] for i in A) for k in range(3)]
 H,Q=transf(ds[axis],lo,hi)
 if lo==hi:H=H[:1]
 B={}
 rest=[k for k in range(3) if k!=axis]
 for i,j in product(*[range(ds[k]+1) for k in rest]):
  key=[0,0,0];key[rest[0]]=i;key[rest[1]]=j
  coord=lambda m:key[:axis]+[m]+key[axis+1:]
  arr=[A.get(tuple(coord(m)),0) for m in range(ds[axis]+1)]
  for n,row in enumerate(H):
   B[tuple(coord(n))]=sum(a*b for a,b in zip(arr,row))
 return B,Q
def chk(A,z0,z1,k0,k1,x0,x1):
 scale=S
 for axis,(lo,hi) in [(2,(x0,x1)),(1,(k0,k1)),(0,(z0,z1))]:
  A,q=convert(A,axis,R(lo),R(hi));scale*=q
 a=R(min(A.values()),scale)
 print(float(a),flush=True)
 assert a>R(1,10**6)


Q=R('.27')
Tmax=R('.272')
B0,B1=R('4.36'),R('4.82')
assert Tmax/(1+Tmax)*(1+1/B0)<Q
assert 10**9*(10*(M+2)**2*Q**M/(1-Q)**3+100*R(4)**(N+4)/factorial(N))<R(1,10**6)
zl,zh=1/B1,1/B0
kl,kh=0,Tmax/(1+Tmax)
a,b=R('-3.65'),R('-2.50')

# Along q=(1+z)k the directional derivative keeps the tilt fixed.
QZ=defaultdict(int)
for (i,j,l),v in A.items():
 if i:QZ[i-1,j,l]+=i*v
 QZ[i,j,l]+=(i-j)*v
assert 3*10**9*(10*(M+2)**2*Q**M/(1-Q)**3+100*R(4)**(N+4)/factorial(N))<R(1,10**6)
chk(QZ,zl,zh,kl,kh,a,b)
print('positive fixed-q directional source derivative across the entire low-t distant minimum fence',flush=True)
