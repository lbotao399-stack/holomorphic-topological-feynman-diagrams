# Exact full Haar diagnostic at fixed outer radius 13/20

An independent exact replay passed all 184 abutting opening-parameter cells at radius r=13/20 and q=cos γ∈[.70,.93]. This covers the whole opening path between true equal-side q=37/40 and right q=1/sqrt2, and extends beyond both. No other outer radius was integrated in this diagnostic. Full signed/unsigned normalized margin ≥5281224237621601946014181253/777997406583231435376583486014 >.0067882285. Actual max per-point hyperbolic ε=1/2100 preserves sign: unsigned distortion ≤(exp(14/2100)−1)M≤(14/2086)M, strictly below margin. At same opening this includes r±1/8000 by derivative of true leg <7/2, also genuine nearby scalene configurations. No pointwise claim and no inference about the uncertified interval between r=.5 and r=.65.

Angular/row formula and signs as in [the radius-one-half corridor](K5_FIXED_LEG_EQUILATERAL_TO_RIGHT_HAAR_CORRIDOR.md). N=16 sine Fourier modes, same exact c_n and tail. Axial complex radius band [4/5,5/4] gives all linear factors ≥3/16 in modulus, so one-angle bound (16/3)^8; 256 exact circular roots, and two alias tails are bounded geometrically as in code. The true r-dependent marker at apex uses H defined by cosh H=1+2(1−q²)sinh² R, R=2 artanh r; other marker uses β(R)/sqrt(1−r²). No numerical angles used in node computations.

## Opening interpolation proof

For q∈[.70,.93], |γ'|<11/4 and |γ''|<19. Each denominator linear factor has relative first derivative <41/8 and relative second <50: use r/(1−r)=13/7, and the second angular derivative is bounded by 19+(11/4)^2. Across all 14 factor powers, relative product derivative ≤72 and logarithmic second derivative ≤14(50+27)=1078. Relative product second derivative ≤72²+1078=6262. Marker apex C=cosh H<7, sinh H>21/10, |C'|<19 and |C''|<21, hence |H'|<10 and |H''|<300. Here H,R both give e^(−2d)<1/8. Global β first and second relative bounds 2 and 7 imply |B'|≤20B, |B''|≤1300B. Therefore every positive unsigned row has relative first derivative ≤92 and second ≤6262+2·72·20+1300<11000. This is before b integration, valid for unsigned DC.

Exact opening spacing 1/800. The row ratio to cell endpoints is ≤e^(92/800)<7/6. Entire signed second derivative ≤11000·7/6 times larger endpoint DC, bounded in code by 12834 times it. Standard linear interpolation error ≤h²/8 times this value. Signed guard divided by unsigned upper (7/6 times larger DC) gives the stated min.

## Why another dimension is tractable (design only)

Parameterize by physical R and γ, not r and q, on r∈[.5,.65], q∈[.70,.93]. Under pure R derivatives, r'≤3/8 and |r''|≤1/5, each linear factor relative derivatives ≤9/8, .6. At fixed γ, H_R'≤2 and H_R''≤2; true leg marker extra factor cosh(R/2) adds at most .5 and .25 relative first/second. Thus each unsigned row has relative |∂_R|≤20 and |∂²_R|≤450. Under pure γ derivatives each linear factor derivative orders 1,2 are relative <2, |H_γ'|≤2cotγ<6, |H_γγ''|≤2+2cot²γ<15, so each row has relative |∂_γ|≤40 and |∂²_γ|≤1850. β relative bounds 2,7 still valid here: min H at r=.5,q=.93 gives e^-2H<1/5, enough using |J_m'|≤1/10, |J_m''|≤1 and J≥2/15. Therefore corner DC propagates to tile by exp(20 h_R+40 h_γ), and bilinear interpolation error bounded by this factor times DC times (450 h_R²+1850 h_γ²)/8. Compose the two univariate linear interpolations; no mixed second derivative is required. Strict 2D coverage would require checking its own corners and guards; only the stated slice was executed here.

Standalone Python SHA-256 0f29c81f64a1ec0ab24fab028c603edf9835ae86a7fdcbaa705d06b2b893a32c; copy fenced code including final newline.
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
def four(q):
 q0=q
 r=F(13,20);ri=Q(r);r2=sq(ri);d=sub(O,r2)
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
for j in range(185):cells.append(four(F(70,100)+F(j,800)))
G=F(1)
for j,(a,b) in enumerate(zip(cells,cells[1:])):
 U=max(a[0][1],b[0][1])+up(12834*max(a[1][1],b[1][1]),8*800**2)
 G=min(G,F((-U)*6,7*max(a[1][1],b[1][1])))
 assert U<0
print('OPENING CORRIDOR PASS',len(cells)-1,G,float(G))
```
