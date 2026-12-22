# Exact full Haar opening corridor at fixed leg ln 3

All 84 abutting opening-parameter cells passed an independent exact replay. For a=(0,(1/2)exp(iγ),(1/2)exp(−iγ)), q=cosγ∈[.70,.91], the full source mode-one K5 Haar mass is strictly negative. The interval physically covers the entire opening path between right q=1/sqrt2 and equal-side q=sqrt13/4 at true equal leg R=ln3, with extensions beyond both. Does not establish pointwise placement sign.

Exact relative margin −S/M at least 1561663691649158434808564595/330563733237757025156874369478>.00472424, where M is same-normalization unsigned weighted row mass. Hence every nonconstant actual source within max individual hyperbolic distance ε=1/3000 of this curve remains negative: multiplying each positive row by e^(±14ε) changes signed total by at most (e^(14ε)−1)M≤(14/2986)M. For equal-leg radii r within 1/10000 of 1/2 same fixed opening range follows since |(2 artanh r)'|<3 there. True scalene sources also included by the max-point displacement statement.

## Exact one-angle reduction

The same ideal-angle full normalized density and two independent angles u,w used in the [right-family proof](K5_RIGHT_ISOSCELES_ALL_RADII_HAAR_SIGN.md) apply to any reflection-conjugate pair. Put a_±=r(q±i sqrt(1−q²)), C_j=a_j/(a_j−a_other). Expanding partial fractions of (1−a_+z)^−1(1−a_-z)^−1 and multiplying by the conjugate function gives Fourier coefficient F_n=∑_{j,k} C_j conjugate(C_k) a_j^n/(1−a_j conjugate(a_k)), real by reflection. The b-average gives K=[F0(2+cos(u−w))−2F1(cos u+cos w)+F2 cos(u+w)]/8. Row axes and factor |sin((u−w)/2)|³ use existing exact Fourier formulas, including c_n=12/[π(1−4n²)(9−4n²)], tail ≤128/(105πN³), N=16. At r=.5 the annulus [4/5,5/4] easily supports modulus bound 4^8 for axial factors, and 128 roots with exact Fourier alias as in the right-family Fourier check. True marker apex cosh H=1+(32/9)(1−q²), outer marker cosh R=5/3 and positive radial factor 1/sqrt(1−r²). The signed real Fourier series uses conjugation; the unsigned DC is the positive row-mass without the sine, hence upper-bounds M.

## Opening interpolation and regularity

For q∈[.70,.91], |γ'|≤5/2 and |γ''|≤13 from arccos. Each linear factor 1−r exp(i fixed±iγ) has first and second relative derivatives ≤5/2 and <20 (r=.5), respectively. Across seven quadratic denominator powers, logarithmic derivative ≤35, logarithmic second derivative ≤14(20+(5/2)^2), so product |F''|<1593F. For actual apex H, sinh H>6/5 and cosh H<3, with C'=−64q/9 and C''=−64/9, giving |H'|<6, |H''|<90. All marker d have m=e^−2d≤1/8 (C_min=1+(32/9)(1−.91²)>(sqrt8+1/sqrt8)/2; outer m=1/9). Bounds |β_d'|≤2β and |β_dd''|≤7β then give |B'|≤12B, |B''|≤450B. Outer B constant; this bound covers all. By product rule |positive row'|≤50 row, |row''|≤3000 row. Same estimates before explicit b average, thus for integrals and unsigned DC.

Step h=1/400. Within each cell unsigned DC ≤e^(50/400) times larger endpoint DC <(7/6) times that endpoint. Thus signed |S''|≤3500·max endpoint DC, and linear interpolation error ≤h²/8 times that second derivative. Code compares exact cell upper to (7/6) DC. 160-bit is not needed here: 96-bit outward intervals suffice.

Standalone Python SHA-256 39d3602c46cc3658a3fbfdcef37273a0ee2ee81ef89602f4e79a753147c4e334; copy fenced code with final newline.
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
def conj(a):return a[0],neg(a[1])
def csub(a,b):return sub(a[0],b[0]),sub(a[1],b[1])
def cinv(a):
 d=inv(add(sq(a[0]),sq(a[1])));return mul(a[0],d),mul(neg(a[1]),d)
def four(q):
 q0=q
 r=F(1,2);ri=Q(r);r2=sq(ri);d=sub(O,r2)
 cplus=(Q(q),sqrt(Q(1-q*q)));cminus=conj(cplus)
 zs=[tuple(mul(ri,x) for x in a) for a in [cplus,cminus]]
 Pj=[cmul(zs[j],cinv(csub(zs[j],zs[1-j]))) for j in range(2)]
 def Fn(n):
  S=Z,Z
  for j,k in product(range(2),repeat=2):
   A=cmul(cmul(Pj[j],conj(Pj[k])),cinv(csub((O,Z),cmul(zs[j],conj(zs[k])))))
   for _ in range(n):A=cmul(A,zs[j])
   S=add(S[0],A[0]),add(S[1],A[1])
  assert S[1][0]<=0<=S[1][1]
  return S[0]
 f0,f1,f2=map(Fn,range(3))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=F(5,3);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(1+F(32,9)*(1-q*q)),b1,b1]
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
 if (q0*100).denominator==1:print('OPENING FOURIER',q0,S,A,B,[float(F(i,B)) for i in (*S,*A)],flush=True)
 return S,A
cells=[]
for j in range(85):cells.append(four(F(70,100)+F(j,400)))
G=F(1)
for j,(a,b) in enumerate(zip(cells,cells[1:])):
 U=max(a[0][1],b[0][1])+up(3500*max(a[1][1],b[1][1]),8*400**2)
 G=min(G,F((-U)*6,7*max(a[1][1],b[1][1])))
 assert U<0
print('OPENING CORRIDOR PASS',len(cells)-1,G,float(G))
```
