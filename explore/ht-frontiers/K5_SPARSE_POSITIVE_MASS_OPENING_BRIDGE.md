# Sparse positive-mass radial bridge near a non-right opening

Independent exact replay passed all 17 directed Fourier anchors and both analytically transferred halves of all 16 radial cells. For actual equal-leg source a=(0,r exp(iγ),r exp(−iγ)), r∈[61/100,13/20]=[.61,.65], q=cosγ∈[373/500,377/500]=[.746,.754], the full radial-Haar mode-one K5 sign is strictly negative. This is a narrow opening strip around ~82.8°; it connects [the 2D box ending at r=.61](K5_MERGED_TWO_DIMENSIONAL_HAAR_BOX.md) to part of the established r=.65 opening line, not the entire right-to-equilateral opening rectangle. No 2D angular grid: only q=3/4 was numerically evaluated. Actual per-point hyperbolic perturbation of up to 1/1500 preserves sign throughout this rectangle.

## Anchor certificate and radial transfer

Split normalized signed density by positive row amplitude A and absolute negative E, stripping only positive shape/phase factors. Each anchor uses exact direction N16 circular sine-Fourier tail and 256 roots with linear annulus modulus ≥3/16 and exact aliases, same angular formula as [the radius-0.65 opening slice](K5_RADIUS_065_OPENING_HAAR_CORRIDOR.md). Compute separate positive DC tails for A and E, then require A_upper and E_lower positive. Anchors r=.61+i/400 for 0≤i≤16. For the center opening q=.75, exact maximum transferred ratio is
    W=34249153802404000391503345932674608147374201637416628624917631695944010084384768 /
      43003325734277438777027175491546108033635083036093905693422268551535152617022447
      = .7964303508531761...
at the first left half.

If r_l≤r_h, write ρ=(1−r_h)/(1−r_l), η=r_h/r_l. Every angular denominator is D(r,u)=(1−r)^2+4r sin²(u/2), hence ρ²≤D(r_h,u)/D(r_l,u)≤η. All positive rows have at most seven total denominator powers. Physical equal-leg R=2 artanh r. Both true marker logarithmic derivatives in R lie in [1/2,3/2]: β_d slope is between 1/2 and 3/4 for m=e^(-2d)≤1/8; apex H_R′ between 1 and 2 at this opening, leg B=β(R)cosh(R/2). The worst positive/negative row amplification between radii, in either direction, is therefore
    T(r_l,r_h)=η^7·((1+r_h)/(1+r_l))·ρ^(-15).
Take left half of each radius cell from left exact ratio and right half from right exact ratio. Each transfer factor increases toward the opposite end of its half, so evaluating at midpoint suffices for the full continuous half. No signed derivative, interpolation, or pointwise sign claimed.

## Continuous angular widening without more nodes

For r in the validated strip, |∂_γ log D|≤2r/(1−r²)≤520/231, using D²−(1−r²)²sin²x=((1+r²)cos x−2r)^2. Seven powers imply A/E amplification ≤exp(14·520/231·|Δγ|) before changes in B. Marker legs constant under opening, apex H monotone in γ with derivative ≤2cotγ<7/3 at q∈[.746,.754]; β slope ≤3/4 contributes only marker ratio exp((7/4)|Δγ|) since all positive and negative marker changes have the same sense. Here |dγ/dq|≤31/20, so exponent x≤(14·520/231+7/4)(31/20)/250. Exactly, 1+x+x²/(2(1−x/3))<123/100, so A/E throughout entire rectangle ≤W·123/100<49/50. Since physical source move ε gives ratio multiplier e^(28ε), ε≤1/1500 gives (49/50)e^(28/1500)<1 by geometric upper bound. The opening expansion and actual scalene perturb both use analytic inequalities and no new evaluations.

Standalone Python SHA-256 3774eb60710051adbdb320c7ac1243d50e53409badbc58fa0eb5fae4dab4f00d; copy fenced code with final newline.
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
  # D analytic on [4/5,5/4], each linear factor modulus >=3/16, sum p+q<=4.
  alias=2*F(16,3)**8*F(4,5)**(L-n)/(1-F(4,5)**L)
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
rs=[F(61,100)+F(i,400) for i in range(17)]
prev=None;worst=F(0);passed=0
for i,r in enumerate(rs):
 A,E=four(r,F(3,4))
 assert A>0 and E>0
 RR=F(A,E)
 if prev is not None:
  l=rs[i-1];c=(l+r)/2
  Left=prev*transfer(l,c);Right=RR*transfer(c,r)
  print('MASS TRANSFER',l,r,float(RR),float(Left),float(Right),flush=True)
  if max(Left,Right)>=1:
   print('MASS TRANSFER INCONCLUSIVE',i,passed,Left,Right,flush=True);raise SystemExit(2)
  worst=max(worst,Left,Right);passed+=1
 prev=RR
print('MASS TRANSFER PASS',passed,worst,float(worst))
```
