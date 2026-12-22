# Sparse exact positive-mass bridge up to r=.75

Independent exact replay passed 25 Fourier anchors at q=713/1000 and both halves of all 24 radial transfer cells, r∈[13/20,3/4]. No dense angular grid, no previously used r=.65 q anchor. For canonical equal-leg sources q=cosγ∈[.707,.719] throughout this r range, full radial-Haar mode-one K5 mass is strictly negative. The interval includes right q=1/√2, several genuinely non-right openings, and attaches at r=.65 to independently proved opening slice. It does not include equilateral at these radii, nor all openings of the lower broader box. Actual independent max source-point hyperbolic movement ε=1/5500 is allowed throughout this certified strip.

## Exact anchor and centerline guards

Anchor spacing 1/240. Complex P5 low Fourier moments, true β, sine N16 truncation, quadrature and positive A / negative E separated tails as in [the preceding sparse bridge](K5_SPARSE_POSITIVE_MASS_OPENING_BRIDGE.md). Circular 256 nodes, modulus on [4/5,5/4] bounded by 16^8 because r≤.75. Same reversible radial transfer T(rL,rH)=(rH/rL)^7((1+rH)/(1+rL))((1−rL)/(1−rH))^15: seven normalized angular denominator powers and logarithmic marker slope in true R between 1/2 and 3/2. Midpoint splits transfer each half from nearer exact endpoint. Exact global centerline A/E upper is
3663976726117102279777961186852060405222492036570662589749057283948544/4851733278687860182191835467336953332746565767791390949227808084402667=.7551892314880129...
The directly implemented generic angular transfer (no cold correction) also proves q∈[.708,.718], max A/E≤.972904010<1. It is narrower than the analytic improvement below.

## Sharper cold-factor opening estimate, no new angular anchors

For |q−.713|≤.006, allow safety q≤361/500=.722. The two singular azimuths are separated by 2γ≤π and nearest/nonnearest assignment means at least one site is cold (distance to it ≥γ≥acos(361/500)). At fixed r, |∂_γ log D|≤S=2r/(1−r²) for each affected factor, proved by the denominator-square identity. For a cold factor the bound improves to
C=(7/5)r/(1+r²−(361/250)r)≤S .
Indeed g(x)=2r sin x/(1+r²−2r cos x) decreases beyond acos(361/500) since derivative numerator there is ≤(1+r²)(361/500)−2r<0. The sine at that endpoint is <7/10. The inequality C≤S is equivalent to .3+1.7r²−1.444r≥0, increasing for r≥.65 and positive at .65. Both S and C increase in r<1. At each of the two axial angles a cold factor has exponent at least 1/2; the P5 b angle contributes a further unit cold power. Thus total cold powers ≥2, and each unsigned row logarithmic angular derivative excluding weights is bounded by 5S+2C. Markers on the legs are angle-independent and apex B is monotone in γ. Its derivative is at most (4/7)·2cotγ≤6/5 since m≤1/8 and improved β slope ≤(1+coth H)/4≤4/7; 2cotγ<21/10 for q≤361/500. Therefore A/E grows under opening variation by at most exp((10S+4C+6/5)|Δγ|), with only one marker-change factor because apex is monotone and other markers fixed. On this q strip, |dγ/dq|≤29/20. These inequalities hold along the entire interpolation path and before P5 b average.

For each radial cell with upper endpoint h, insert S(h), C(h). The following list gives conservative rational centerline guard uppers V_j/10^6. These are coarse outward round-ups of the exact clean 25-anchor execution output (each E/A decimal-to-float diagnostic is within 10^-14 of its exact Fraction; every listed round-up gap exceeds that). For independent cold check, access exact G stored inside the source after each interval and assert G[j][0]<F(V_j,10^6) directly; code below checks the remaining purely rational inequalities, without rerunning any angle:
```python
from fractions import Fraction as F
V=[755190,749397,743530,737587,731569,725475,719305,713059,706737,700339,693864,687312,680685,673981,667200,660344,653412,646405,639322,632164,624932,617627,610248,602796]
maxratio=F(0)
for j,v in enumerate(V):
 h=F(13,20)+F(j+1,240)
 S=2*h/(1-h*h); C=F(7,5)*h/(1+h*h-F(361,250)*h)
 assert C<=S
 x=(10*S+4*C+F(6,5))*F(29,20)*F(3,500)
 ratio=F(v,10**6)*(1+x+x*x/(2*(1-x/3)))
 maxratio=max(maxratio,ratio)
assert maxratio<F(994658,10**6)
assert maxratio/(1-F(28,5500))<1
```
Exact guarded worst angular ratio <.994658; this yields actual hyperbolic perturbation statement. Any wider angle range is not certified here.

Standalone recorded 25-anchor Python SHA-256 30fc76d37ca65febbd236744ae77c0ab47df7817675618aec68f55ddcf160ea1; copy fenced code with final newline. The sharper cold-factor result uses only the analytic postprocessing above, not another node run.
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

N=16; L=256
cos=Z
for i in range(6):cos=sqrt(sc(add(O,cos),F(1,2)))
# cos(pi/128): starting pi/2; 6 halvings.
sin=sqrt(sub(O,sq(cos)))
R=[(O,Z)]
for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
assert R[64][0][0]<=0<=R[64][0][1] and R[64][1][0]<=B<=R[64][1][1]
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
  # D analytic on [4/5,5/4], each linear factor modulus >=1/16, sum p+q<=4.
  alias=2*16**8*F(4,5)**(L-n)/(1-F(4,5)**L)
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
 S=A=Z;sep=[Z,Z];dcsep=[Z,Z]
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
  ix=int(w<0);sep[ix]=add(sep[ix],sc(mul(MB[m],tot),abs(w)));dcsep[ix]=add(dcsep[ix],sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 ta,tb=[mul(z,sc(inv(pi),F(128,105*N**3)))[1] for z in dcsep]
 return sep[0][1]+ta,sep[1][0]-tb
def transfer(l,h):
 return (h/l)**7*((1+h)/(1+l))*((1-l)/(1-h))**15
rs=[F(13,20)+F(i,240) for i in range(25)]
prev=None;worst=F(0);passed=0;G=[]
for i,r in enumerate(rs):
 A,E=four(r,F(713,1000))
 assert A>0 and E>0
 RR=F(A,E)
 if prev is not None:
  l=rs[i-1];c=(l+r)/2
  Left=prev*transfer(l,c);Right=RR*transfer(c,r)
  H=max(Left,Right)
  print('MASS TRANSFER',l,r,float(RR),float(Left),float(Right),flush=True)
  if H>=1:
   print('MASS TRANSFER INCONCLUSIVE',i,passed,Left,Right,flush=True);raise SystemExit(2)
  worst=max(worst,H);G.append((H,r))
  passed+=1
 prev=RR
def ep(x):return 1+x+x*x/(2*(1-x/3))
print('MASS TRANSFER PASS',passed,worst,float(worst))
for d in [F(1,120),F(1,140),F(1,150),F(1,175),F(1,200),F(1,250)]:
 X,j=max((a*ep((14*(2*r/(1-r*r))+F(7,4))*F(3,2)*d),j) for j,(a,r) in enumerate(G))
 print('ANGLE MASS GUARD',d,X,float(X),j)
 if X<1:
  print('ANGLE MASS BAND PASS',F(713,1000)-d,F(713,1000)+d,'MAX',X,flush=True)
  break
else:print('NO ANGULAR BAND PASSED',flush=True)
```

## Match the anchor output to the sharper angle table

Append these exact comparisons after the standalone driver to verify that the 24 radial upper guards round outward to the table used above. This combination also passed an independent execution.

```python
V=[755190,749397,743530,737587,731569,725475,719305,713059,706737,700339,693864,687312,680685,673981,667200,660344,653412,646405,639322,632164,624932,617627,610248,602796]
assert len(G)==len(V)==24
assert all(x <= F(v,10**6) for (x,_),v in zip(G,V))
```
