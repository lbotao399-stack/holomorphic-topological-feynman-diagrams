# Complete two-dimensional K5 Haar sign from the right to the equilateral opening

The complementary rectangle independently passed all 328 bilinear cells from 378 exact Fourier corner evaluations. Together with the previous 480-cell and 600-cell atlases, the full box is covered by **1,408** exact cells. Source a=(0,r exp(iγ),r exp(−iγ)) in r∈[117/200,61/100]=[.585,.61] and q=cosγ∈[17/20,23/25]=[.85,.92] has strictly negative actual full radial-Haar mode-one mass. Worst normalized signed/unsigned margin −S/M at least
    71149778545284340007622033091 / 120200939514555326664240875086000
    =.0005919236474575866...
in the first radius cell [117/200,941/1600] and the last coarser q cell [449/500,9/10]. The shared q=.85 edge meets the earlier right-side patch exactly. Together with the earlier [0.575–0.585 full opening strip](K5_TWO_DIMENSIONAL_RIGHT_TO_EQUILATERAL_HAAR_STRIP.md) this fills the entire box r∈[.575,.61], q∈[.70,.92], with no interiors counted twice. At each radius, right q=1/sqrt2 and equal-side q=sqrt((3+r²)/4) both lie inside. This is full Haar sign, not the placement integrand sign.

The entire merged box admits uniform true max per-source-point hyperbolic movement ε=1/24000: common positive phase/scale discarded in relative comparison, row ratios within e^(±14ε), so signed change at most 14/23986 times unsigned M, strictly below the minimum stated here. Other two rectangle margins are larger.

## Derivative and quadrature certificate

All angular formulas, degree14 denominator factors, normalized Fourier tail, 128 exact roots and (80/19)^8 annulus bound on [4/5,5/4] as in [the adjoining right-side patch](K5_ADJACENT_TWO_DIMENSIONAL_HAAR_STRIP.md). In local physical R first/second positive row relative bounds remain 16/280 independently of q. For pure γ use denominator relative first/second ≤22.4/560, and q≤.92 implies |H_γ'|≤2cotγ<4.8 and |H_γγ''|≤2+2cot²γ<14. All m=e^(−2d)≤1/8, using sinh R>5/3 and cosh H≥1+2(1−.92²)(5/3)². Therefore apex B marker relative first/second ≤9.6/190, and the leg markers constant in γ. Product row γ derivatives relative ≤33/1200. True coordinate widths upper h_R=(16/5)Δr, h_γ=(7/3)Δq up to q_hi=.90, and h_γ=(8/3)Δq above .90, by exact arc derivatives. DC propagation A≤1/(1−16h_R−33h_γ); nested bilinear error ≤A·DC_max·(280h_R²+1200h_γ²)/8. All cell widths fixed before evaluating any sign; step Δr=1/320, angular q step 1/500 up to .90, then 1/800. Driver stops at first inconclusive cell; none occurred. Common shared factors do not inform sign.

Standalone Python SHA-256 09f2432b6066b291094365628bf7d96ec19cbe6e2147f11e177c53c50eca8f6c; copy fenced code with final newline.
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
def four(r,q):
 ri=Q(r);r2=sq(ri);d=sub(O,r2)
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
 C=(1+r*r)/(1-r*r); sh=2*r/(1-r*r); b1=mul(beta(C),inv(sqrt(d)));MB=[beta(1+2*sh*sh*(1-q*q)),b1,b1]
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
  alias=2*F(80,19)**8*F(4,5)**(L-n)/(1-F(4,5)**L)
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
 return S,A
qs=[F(17,20)+F(j,500) for j in range(26)]+[F(9,10)+F(j,800) for j in range(1,17)]
rs=[F(117,200)+F(i,320) for i in range(9)]
assert (qs[0],qs[-1],rs[0],rs[-1])==(F(17,20),F(23,25),F(117,200),F(61,100))
prev=None
G=F(1);G_loc=None;worst=None;cells=0
for i,r in enumerate(rs):
 cur=[four(r,q) for q in qs]
 if prev is not None:
  hR=F(16,5)*(r-rs[i-1]); GG=F(1);loc=None
  for j,(q,Q1) in enumerate(zip(qs,qs[1:])):
   hA=(F(7,3) if Q1<=F(9,10) else F(8,3))*(Q1-q)
   amp=1/(1-16*hR-33*hA)
   assert 1<=amp<=2
   M=max(z[1][1] for z in (prev[j],prev[j+1],cur[j],cur[j+1]))
   E=amp*(280*hR*hR+1200*hA*hA)/8
   U=max(z[0][1] for z in (prev[j],prev[j+1],cur[j],cur[j+1]))+up(M*E.numerator,E.denominator)
   if U>=0:
    print('2D PILOT INCONCLUSIVE',rs[i-1],r,q,Q1,U,B,cells,flush=True)
    raise SystemExit(2)
   g=F(-U,M)/amp
   if g<GG:GG=g;loc=(j,q,Q1)
   if g<G:G=g;G_loc=(i,j,rs[i-1],r,q,Q1)
   cells+=1
  print('2D ROW PASS',rs[i-1],r,GG,float(GG),loc,flush=True)
 prev=cur
print('2D PILOT PASS',cells,G,float(G),G_loc,flush=True)
```
