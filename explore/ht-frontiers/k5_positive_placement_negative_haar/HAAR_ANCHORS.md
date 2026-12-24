# Auditable paired witness and three isolated full-Haar anchors

For true right radius r=.531572831 and the explicit open scalene tube about it, a true finite transverse interval 0<v≤10^−6 has strictly positive normalized density >3.3×10^−10, whereas the aggregate over all radial-Haar placements is negative. Positive certificate: [SCALENE TUBE](SCALENE_TUBE.md). Negative certificate: following fixed-radius full-Haar signed Fourier intervals and the previously established multiplicative row comparison, valid on the entire integration domain. Separate the two claims; neither is inferred from the other.

Exact right-source anchors in the same prephase/source-option row normalization (positive common phase/scale stripped): r=.528, .531572831, and .535. Exact directed differences S(.531572831)−S(.528)∈(−.001466,−.001105) and S(.535)−S(.531572831)∈(−.001489,−.001117). This is a nonzero finite change of that normalized full Haar amplitude, not a derivative, monotonicity interval, or a numerical comparison after multiplying by varying positive prefactors. For independent tiny scalene perturbations of anchors at hyperbolic radius ≤3×10^−12, absolute row comparison bounds the change at each by less than 5×10^−11 in this normalization, so both finite difference brackets remain valid for the independently perturbed endpoints. This does not assert a nonzero deviation from each anchor for every perturbation (isometries would contradict that).

At witness r=.531572831 the exact signed upper and DC unsigned upper imply −S/M>.0274, which remains >.0274 on the tiny positive scalene tube using the stronger exact ratio. The hyperbolic Haar-negative neighborhood at this fixed reference can extend to 1/530 by the analytic row comparison, giving −S'/M'>1/4000, without claiming pointwise positivity across that much larger neighborhood.

Standalone driver reuses the existing low-radius exact Fourier DFT formula, changes only the three isolated anchors and output guards. EXIT0, raw fence SHA-256 dbe7e577d1cf84a151eb188464ca5c18aa450fe147b410b2256452f3637dfb42.
```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16; L=128
cos=Z
for i in range(5):cos=sqrt(sc(add(O,cos),F(1,2)))
# cos(pi/64): starting pi/2; 5 halvings.
sin=sqrt(sub(O,sq(cos)))
R=[(O,Z)]
for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
assert R[32][0][0]<=0<=R[32][0][1] and R[32][1][0]<=B<=R[32][1][1]
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 raw={p:[] for p in PATS}
 for z in R:
  di=[inv(sub(add(O,r2),sc(mul(ri,cmul(z,a)[0]),2))) for a in (cplus,cminus)]
  dr=[[rootpower(h,i) for i in range(9)] for h in di]
  for p in PATS: raw[p].append(mul(dr[0][p[0]],dr[1][p[1]]))
 def fcoef(p,n):
  vals=raw[p]; a=b=Z
  for j,v in enumerate(vals):
   w=R[j*n % L];a=add(a,mul(v,w[0]));b=add(b,mul(v,w[1]))
  # D analytic on [4/5,5/4], each linear factor modulus >=1/4, sum p+q<=4.
  alias=2*4**8*F(4,5)**(L-n)/(1-F(4,5)**L)
  A=I(-alias,alias)
  return add(sc(a,F(1,L)),A),add(sc(b,F(1,L)),A)
 co={(p,n):fcoef(p,n) for p in PATS for n in range(N+2)}
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 print('FOURIER',r,S,A,B,[float(F(i,B)) for i in (*S,*A)],flush=True)
 return S,A
r0,r1,r2=map(F,[".528",".531572831",".535"])
a,b,c=(four(r) for r in (r0,r1,r2))
assert F(-b[0][1],b[1][1])>F(137,5000)
for x,y,L,U in [(a,b,"-.001466","-.001105"),(b,c,"-.001489","-.001117")]:
 d=sub(y[0],x[0])
 assert F(L)<F(d[0],B) and F(d[1],B)<F(U)
 assert F(L)<F(d[0],B)-F(1,10**10) and F(d[1],B)+F(1,10**10)<F(U)
u=F(42,10**12)
assert u/(1-u)*F(991,1000)<F(1,2*10**10)
assert max(x[1][1] for x in (a,b,c))<F(991,1000)*B
assert F(-b[0][1],b[1][1])*(1-u)-u>F(137,5000)
assert F(137,5000)*(1-F(14,530))-F(14,530)>F(1,4000)
print("PASS exact local right Haar finite differences and persistence")
```
