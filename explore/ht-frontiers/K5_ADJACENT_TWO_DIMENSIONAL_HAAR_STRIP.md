# Exact adjacent K5 two-dimensional opening strip

Independent exact replay passed all 600 bilinear cells from 671 exact Fourier nodes. For equal-leg source a=(0,r exp(iγ),r exp(−iγ)), r∈[117/200,61/100]=[.585,.61], q=cosγ∈[7/10,17/20]=[.70,.85], the normalized full radial-Haar mode-one mass is strictly negative. This extends the prior [.575,.585] pilot to a wider radial strip but shorter opening interval: roughly right to 63.6°; equilateral opening is not included in the new rectangle. Neighboring rectangles abut at r=.585 with no shared interior. It does not certify pointwise signs or any additional radius/angle region.

Exact worst normalized margin −S/M ≥568187330555316276918996880117/96505336316517848855915944820000≈.005887626034396456; attained for bound in first radial row r∈[117/200,47/80] and final q cell [339/400,17/20]. Actual max simultaneous per-point hyperbolic perturbation ε=1/2400 preserves sign: row distortions e^(±14ε) add at most (e^(14/2400)−1)M≤(14/2386)M<certified margin.

## Directed numerical ingredients

Same exact complex partial fractions for two equal-radius conjugate outer sites, exact β, universal sine Fourier tail, and bilinear interpolation construction as earlier notes [the radius-one-half corridor](K5_FIXED_LEG_EQUILATERAL_TO_RIGHT_HAAR_CORRIDOR.md) and [the adjoining full opening strip](K5_TWO_DIMENSIONAL_RIGHT_TO_EQUILATERAL_HAAR_STRIP.md). Here the common axial annulus [4/5,5/4] has all linear factors ≥1−(.61)(5/4)=19/80, so uniform modulus bound (80/19)^8, 128 circular roots, N16 modes. Amplitudes retain actual β and absolute-DC normalization; shared radial phase and scale are positive and consistently stripped.

Separate derivative proof for this box, in physical R=2 artanh r and γ=arccos q: at most fourteen linear denominator powers before P5 averaging. Relative factor R derivatives through order 2 bounded by (1+r)/2<.81 and r(1+r)/2<.5; relative gamma derivatives through order 2 both bounded by r/(1−r)<1.6. Thus denominator product R first/second relative ≤11.34/145 and gamma first/second ≤22.4/560. True H_R' and H_RR'' both at most 2; H_γ' ≤2cotγ<3.4 and |H_γγ''|≤2+2cot²γ<8 (q≤.85). All marker m=e^(−2d)≤1/8 here, so beta first/second relative bounds 2/7 yield apex B first/second 4/32 in R and 6.8/97 in γ. Leg marker incorporates cosh(R/2) giving smaller R bounds and zero angle derivatives. Hence every positive row has relative first/second derivative bounds 16/280 in R and 30/970 in γ. On a rational cell use widths hR=(16/5)Δr, hγ=2Δq, from derivative of true angles; unsigned DC propagation A=1/(1−16hR−30hγ), bilinear error A·DC_max·(280 hR²+970 hγ²)/8. The lattice steps are both 1/400. Nested interpolation needs only the separate pure derivatives; no mixed derivative assumption is used. Driver halts at first inconclusive cell (none occurred).

Standalone Python SHA-256 33e10a041669cc8f339803c7e62b616aa35c8782e81314dee065734bbf345540; copy fenced code with final newline.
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
qs=[F(7,10)+F(j,400) for j in range(61)]
rs=[F(117,200)+F(i,400) for i in range(11)]
assert (qs[0],qs[-1],rs[0],rs[-1])==(F(7,10),F(17,20),F(117,200),F(61,100))
prev=None
G=F(1);G_loc=None;worst=None;cells=0
for i,r in enumerate(rs):
 cur=[four(r,q) for q in qs]
 if prev is not None:
  hR=F(16,5)*(r-rs[i-1]); GG=F(1);loc=None
  for j,(q,Q1) in enumerate(zip(qs,qs[1:])):
   hA=2*(Q1-q)
   amp=1/(1-16*hR-30*hA)
   assert 1<=amp<=2
   M=max(z[1][1] for z in (prev[j],prev[j+1],cur[j],cur[j+1]))
   E=amp*(280*hR*hR+970*hA*hA)/8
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
