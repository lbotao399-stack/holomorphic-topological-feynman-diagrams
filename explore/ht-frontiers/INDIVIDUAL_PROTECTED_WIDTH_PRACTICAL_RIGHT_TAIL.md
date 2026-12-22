# Actual signed right tail for the individual raw (6,7) A7 ray
For the one fixed-source, fixed-gauge, fixed-other-width physical ray, put v=1000/θ and F(v)=v^(−5/2)A7(1000/v). The actual signed values satisfy
 A7(θ)<−2.6117(1000/θ)^(5/2),
 ∂θ A7(θ)>5.8971(1000/θ)^(7/2)/1000
for every raw θ≥5000. Together with the independently published [2000–3000 bridge](INDIVIDUAL_PROTECTED_WIDTH_REDUCED_SIGNED_BRIDGE.md) and the [3000–5000 bridge](INDIVIDUAL_PROTECTED_WIDTH_SIGN_THROUGH_5000.md), this proves A7<0 continuously for θ≥2000. This is not a derivative-sign statement below θ=5000 or an all-positive-width sign statement. No extra signed projection, quadrature, or finite-width anchors were used to prove the new uniform curvature bound.

## Actual signed second curvature polynomial
Use exact U_0,…,U_6 reconstructed as in the [same individual-width signed derivative certificate](INDIVIDUAL_PROTECTED_WIDTH_SIGNED_FAR_DERIVATIVE.md), with raw layer SHA pins in the checker. Normalize by v:
 V(v,x)=Σ_(m=0)^6 (1000^(6−m)U_(6−m)(x))v^m,
 A(v,x)=1000a1(x)+v a0(x), D(v,x)=1000d1(x)+v d0(x).
In these variables F(v)=−720·10^28∫ V/(A^(3/2)D^7). The exact combined numerator for its second derivative in v, before any absolute values, is
 P₂=4 A²D² V″−(12 a0 A D²+56 d0 A²D)V′
    +(15a0²D²+84a0d0 A D+224A² d0²)V;
 the denominator is 4 A^(7/2)D^9, times the same fixed signed normalization. Coefficientwise exact arithmetic verifies degree≤8 in v, each active-coordinate degree≤10, and raw active total degree≤37+m in each v^m layer.

Compactify x_i=25(1-u_i)/u_i, multiply numerator by ∏u_i^10 and each determinant by ∏u_i. The exact compact cancellation in the v^m layer is then order n=max(0,3−m) in total u. In max-coordinate sectors write u_j=r, u_i=r w_i; numerator layer after extracting r^n is a polynomial, sector measure prefactor is r^5 dr·∏sqrt(w_i)dw_i (angular mass 8/27), compact A(v)≥A1 and compact D(v)=r·Dbar1+v D0 with both sector polynomials positive. For v>0 the derivative calculation is justified by positive denominator and compact domination. At v=0 F and F′ extend from the earlier directed endpoint proofs; the impending logarithmic bound is integrable, so closed-endpoint first-order Taylor applies without requiring F″ bounded there.

## Certified polynomial bounds before a one-dimensional radial estimate
Split r into [0,1/4] and [1/4,1]. On each half and each sector compare the fully signed compact P₂ layer/r^n in absolute Bernstein coefficients to the positive polynomial A1³ Dbar1⁹, using exact degree elevation to radial 40, angular (12,12,12). Divide by a directed integer lower square root of the lowest A1 Bernstein coefficient to cover the remaining a^(1/2); include the physical constant −180·10^28·25^4 inside each C bound. Both r-subinterval restrictions are exact integer-affine Bernstein transformations, not point sampling. For the inner half, compare degree-matched positive Bernstein coefficients of D0 and Dbar1 to get λ_j>1/200 sectorwise; consequently D(v)≥Dbar1(r+λ_j v) there. Outside simply use D(v)≥r Dbar1.

The near sector layer bound reduces to
 C_(j,m) v^m∫_0^(1/4) r^(5+n)/(r+λ_j v)^9 dr.
For m=0, use r^8/(r+λv)^9≤1/(r+λv), giving log(1/v)+4 for 0<v≤1/5 (verify e⁴>1/(4λ_j)+1/5 by a positive finite series). For m=1,2,3, extend the integral to infinity, substitute r=λv t, and obtain λ^(−m)/(m binom(8,m)) via the rational beta integral. For m≥4 use h^(m−3)λ^−3/168, with h=1/5. Outer layer m=0 costs at most 7/5>log4, and m≥1 at most h^m(4^(3−n)−1)/(3−n). Multiply by angular mass 8/27 and sum. The measured exact rational bound for h=1/5 has M0<15.686 and Mlog<0.003747 in |F″(v)|≤M0+Mlog log(1/v). Displays 15.685724177496223 and 0.003746239008837416, respectively. This bound uses every signed layer, not an unsigned orientation estimate and not a bounded-curvature assumption at the far endpoint.

## Exact signed scalar and join
The signed constant comparator F(0)<−2.93 follows from the independently reproduced f₀ receipt below, normalized by 1000^(5/2). The [actual directed far derivative](INDIVIDUAL_PROTECTED_WIDTH_SIGNED_FAR_DERIVATIVE.md) satisfies F′(0)<0.0214322016. Integrate the new derivative majorant:
 F(v) ≤ F(0)+vF′(0)+v²[M0/2+Mlog(log(1/v)/2+3/4)],
 vF′(v) ≤ vF′(0)+v²[M0+Mlog(log(1/v)+1)].
For v≤h=1/5, h² log(1/h) maximizes the indicated log-weighted term and log(1/h)<2 by finite exponential series. The exact checker gives integer ceil at scale 10^6 of −2611736 for F upper and −5897177 for (5/2)F+vF′ upper. A7=v^(5/2)F while A7′=−v^(7/2)[(5/2)F+vF′]/1000, yielding stated bounds. The exact all-layer algebra and scalar inequalities passed both the original and independent cold replays. The final pinned checker asserts the looser claimed inequalities explicitly alongside emitted exact integer ceilings.


## Independent directed f₀ anchor

The leading coefficient is f₀=−720·10²⁸∫T₁₀/(a₁^(11/2)d₁^7) d⁴x, with T₁₀=a₁^4 U₆. The same positive-sector compactification gives a radial r dr weight for this anchor and the previously verified angular sqrt(w) weights. The exact signed projected input SHA-256 is `099304f3db5e7aed95181eb3a9944c87299d810d84803708dbdd09a24d0660a1`; the radial and angular nodes are pinned in the [directed derivative certificate](INDIVIDUAL_PROTECTED_WIDTH_SIGNED_FAR_DERIVATIVE.md). Directed Gauss comparison uses the same positive affine-factor endpoint ratios ≤41 and ρ=6/5. For f₀ the positive coefficientwise envelope is below 1.259×10¹³; the analytic/rounding allowance is below 1186.960 in every sector.

Four sectors each negative, exact centers and directed radii <1186.960:
- −5407953466907041/268435456
- −965424030118621/134217728
- −5844632043510913/268435456
- −5850582225124249/134217728

Total interval displayed [−92707099.42443337,−92697603.75236079], strictly inside rational **(−92707100,−92697603)**. The independent full directed replay passed all four sectors and reproduced these exact dyadic centers. This is not qualitative numerical convergence.

## Curvature checker

The first CLI argument is the determinant-cofactor JSON text from the emitter in the [far derivative certificate](INDIVIDUAL_PROTECTED_WIDTH_SIGNED_FAR_DERIVATIVE.md), with canonical sorted compact SHA-256 `e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8`. The second is the following manifest JSON text. Feed the labeled U0,…,U6 base64/xz streams in the shown order, with END terminators. The checker needs Python, NumPy, and SymPy. It consumes no quadrature nodes. The raw generated coefficient arrays and the f₀ node/tensor arrays are not embedded in this note; the reconstruction and pins specify those dependencies.

```json
{
  "files": {
    "U0": {
      "raw_sha256": "a28537767104ca361a7a4af196d180c785a4985b466c30702fa28a85d21a51cc",
      "xz_sha256": "2b3af988a4280862c95a7ed789253f2351eac4684b469413a45d7a0f99f9c846",
      "base64_chars": 98128
    },
    "U1": {
      "raw_sha256": "449ab4f5796c1efb5558ed29969c84a999ad5a28099133471ccebd78b32dd4e9",
      "xz_sha256": "57b2c70a274f92be4ac4f024e699f971b1fdec7637ef925161a8756e0bd0e626",
      "base64_chars": 101548
    },
    "U2": {
      "raw_sha256": "65f6386446fd774631e96c45d30063ea796b08482e01870432969c71ac2801c3",
      "xz_sha256": "9ce406c1c2abd69128a266d53e9d780ca78e8ef4c5ef832386c72982a1512d31",
      "base64_chars": 103872
    },
    "U3": {
      "raw_sha256": "de2a9c38db2fcb4dd1be9593f3728af342c4aeeaccc622e503f17ba4cc73fcf3",
      "xz_sha256": "befac87f789ecff9fe9aaf5a6c30462686fe925c089557cb1d66d6e8f622ed96",
      "base64_chars": 104968
    },
    "U4": {
      "raw_sha256": "f0ccb31a3a4d05c37cac38427c1e050eaeafce8eb7d9d645ae91f4c57a55800e",
      "xz_sha256": "7fdb767abdbb308407ab6cd301d5d09cbe9e00c4a5575f70dc5f9fd901d44efa",
      "base64_chars": 104904
    },
    "U5": {
      "raw_sha256": "13b3ea32d7819910ce711f5e8b2631276e04f06c2258dfa798cf70c5c724346d",
      "xz_sha256": "5278df002e9b881ac4307bbf755b3419991cfcfcf421f911c7c42fa7210d7830",
      "base64_chars": 104384
    },
    "U6": {
      "raw_sha256": "5aed8ec1abbed58ebb00a902e19bb8b84552dd8c03fcbe4e71f075935382f55c",
      "xz_sha256": "1b5b891a65c4c44e7d6e66fb34ba054f8cceda3fd5a8dbbe760be5cf836014ab",
      "base64_chars": 101880
    }
  }
}
```

```python
#!/usr/bin/env python3
"""Exact all-layer signed second-curvature envelopes; no quadrature or signed grid."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as Decimal,localcontext
from itertools import product
from math import comb,prod,isqrt
import numpy as np
import base64,gzip,lzma,subprocess
from sympy import ZZ
from sympy.polys.rings import ring
data=json.loads(sys.argv[1])
assert hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
mf=json.loads(sys.argv[2])
print('READY reduced U0..U6 for exact curvature coefficient guard',flush=True)
def get_blob(tag,xhash,rhash,n64):
 assert sys.stdin.readline().strip()==tag
 b=[]
 for row in sys.stdin:
  z=row.strip()
  if z=='END':break
  b.append(z)
 else:raise AssertionError('missing archive terminator')
 enc=''.join(b);assert len(enc)==n64
 xz=base64.b64decode(enc,validate=True)
 assert hashlib.sha256(xz).hexdigest()==xhash
 raw=lzma.decompress(xz)
 assert hashlib.sha256(raw).hexdigest()==rhash
 return json.loads(raw)
rpoly,*X=ring('x0,x1,x2,x3',ZZ)
def coord(i,n):return tuple(i//n**(3-k)%n for k in range(4))
def read_layer(k):
 m=mf['files'][f'U{k}']
 assert m['raw_sha256']==["a28537767104ca361a7a4af196d180c785a4985b466c30702fa28a85d21a51cc","449ab4f5796c1efb5558ed29969c84a999ad5a28099133471ccebd78b32dd4e9","65f6386446fd774631e96c45d30063ea796b08482e01870432969c71ac2801c3","de2a9c38db2fcb4dd1be9593f3728af342c4aeeaccc622e503f17ba4cc73fcf3","f0ccb31a3a4d05c37cac38427c1e050eaeafce8eb7d9d645ae91f4c57a55800e","13b3ea32d7819910ce711f5e8b2631276e04f06c2258dfa798cf70c5c724346d","5aed8ec1abbed58ebb00a902e19bb8b84552dd8c03fcbe4e71f075935382f55c"][k]
 j=get_blob(f'U{k}',m['xz_sha256'],m['raw_sha256'],m['base64_chars'])
 assert j['kind']=='exact-joint-reduced-A7-theta-power' and j['theta_power']==k and j['active_degree']==6 and len(j['T'])==7**4
 P=rpoly.from_dict({coord(i,7):int(v) for i,v in enumerate(j['T']) if int(v)})
 assert all(sum(q)<=27-k for q in P)
 return P
assert mf['files']['U5']['raw_sha256']=='13b3ea32d7819910ce711f5e8b2631276e04f06c2258dfa798cf70c5c724346d'
assert mf['files']['U6']['raw_sha256']=='5aed8ec1abbed58ebb00a902e19bb8b84552dd8c03fcbe4e71f075935382f55c'
def dc(k,m):
 p=list(map(int,data[k][16*m:16*m+16]))
 return rpoly.from_dict({tuple(i>>j&1 for j in range(4)):v for i,v in enumerate(p) if v})
U=[read_layer(k) for k in range(7)]
aa0,aa1,dd0,dd1=dc('a',0),dc('a',1),dc('d',0),dc('d',1)
A0,A1,D0,D1=aa0,1000*aa1,dd0,1000*dd1
aa=[A1,A0];dd=[D1,D0]
V=[1000**(6-m)*U[6-m] for m in range(7)]
Vp=[(m+1)*V[m+1] for m in range(6)]
Vpp=[(m+1)*(m+2)*V[m+2] for m in range(5)]
def mul(p,q):
 R=[rpoly.zero for _ in range(len(p)+len(q)-1)]
 for i,v in enumerate(p):
  for j,w in enumerate(q):
   if v and w:R[i+j]+=v*w
 return R
def ad(p,q,c=1):
 return [(p[i] if i<len(p) else rpoly.zero)+c*(q[i] if i<len(q) else rpoly.zero) for i in range(max(len(p),len(q)))]
aa2=mul(aa,aa);dd2=mul(dd,dd)
PP=[4*p for p in mul(mul(aa2,dd2),Vpp)]
PP=ad(PP,mul(ad([12*A0*v for v in mul(aa,dd2)],[56*D0*v for v in mul(aa2,dd)]),Vp),-1)
base=ad([15*A0**2*v for v in dd2],[84*A0*D0*v for v in mul(aa,dd)])
base=ad(base,[224*D0**2*v for v in aa2])
PP=ad(PP,mul(base,V))
assert len(PP)==9
assert all(sum(x)<=37+m and max(x)<=10 for m,p in enumerate(PP) for x in p)
A=[int(A1.get(coord(i,2),0)) for i in range(16)]
D=[int(D1.get(coord(i,2),0)) for i in range(16)]
Dzero=[int(D0.get(coord(i,2),0)) for i in range(16)]
assert min(A)>0 and min(D[:15])>0 and D[15]==0 and min(Dzero)>0
print('PASS nine exact signed compact-curvature coefficients; multidegree≤10, total≤37+m',flush=True)
L=25;mult=-180*10**28*L**4
def ixs(m):return tuple((m>>(3-j))&1 for j in range(4))
def appl(data,M,ax,otype):
 t=np.moveaxis(data,ax,0)
 r=np.zeros((len(M),)+t.shape[1:],dtype=otype)
 for k,row in enumerate(M):
  for j,w in enumerate(row):
   if w:r[k]+=t[j]*w
 return np.moveaxis(r,0,ax)
# Compact u polynomial, before dividing sector radial power.
M=[[L**k*(-1)**(n-10+k)*comb(k,n-10+k) if 0<=n-10+k<=k else 0 for k in range(11)] for n in range(11)]
def layer_polynomial(m,p):
 T=np.array([int(p.get(coord(i,11),0)) for i in range(11**4)],dtype=object).reshape((11,)*4)
 for ax in range(4):T=appl(T,M,ax,object)
 n=max(0,3-m)
 assert not any(T[q] for q in np.ndindex(T.shape) if sum(q)<n)
 return T
def numerator(T,sector,n,side,Q=4):
 S=np.zeros((41-n,11,11,11),dtype=object)
 for q in np.ndindex(T.shape):
  r=sum(q)-n
  if r>=0 and T[q]:S[(r,*[q[i] for i in range(4) if i!=sector])]+=T[q]
 N=40
 if not side:
  B=[[Q**(N-i)*comb(N-i,k-i) if i<=k else 0 for i in range(S.shape[0])] for k in range(N+1)]
 else:
  B=[[Q**(N-i)*sum(comb(i,j)*(Q-1)**j*comb(N-j,k-j) for j in range(min(k,i)+1)) for i in range(S.shape[0])] for k in range(N+1)]
 S=appl(S,B,0,object)
 for i in range(1,4):
  degree=12
  B=[[comb(degree-j,k-j) if j<=k else 0 for j in range(S.shape[i])] for k in range(degree+1)]
  S=appl(S,B,i,object)
 return S
def denom(S,sector,cut):
 deg=4-cut;Q=np.zeros((deg+1,2,2,2),dtype=object)
 for corner in product((0,1),repeat=3):
  v=list(corner);v.insert(sector,1)
  for k,c in enumerate(S):
   if not c:continue
   m=ixs(k); l=sum(m)
   if any(not u and not bit for u,bit in zip(v,m)):continue
   p=4-l-cut;q=sum(u*bit for u,bit in zip(v,m))
   assert 0<=p and p+q<=deg
   for b in range(deg-p-q+1):Q[(p+b,*corner)]+=c*L**l*comb(deg-p-q,b)
 assert min(Q.ravel())>0
 return Q
def conv(A,B):
 C=np.zeros(tuple(m+n-1 for m,n in zip(A.shape,B.shape)),dtype=object)
 for ib in np.ndindex(B.shape):
  w=B[ib]; 
  if w:C[tuple(slice(x,x+s) for x,s in zip(ib,A.shape))]+=w*A
 return C

def restrict(X,side,Q=4):
 n=X.shape[0]-1
 if not side:
  b=[[Q**(n-k)*comb(n-i,k-i)*(Q-1)**(k-i) if i<=k else 0 for i in range(n+1)] for k in range(n+1)]
 else:
  b=[[Q**k*comb(i,k)*(Q-1)**(n-i) if i>=k else 0 for i in range(n+1)] for k in range(n+1)]
 return appl(X,b,0,object)
def maximum(P,V):
 x,y=0,1
 for v,w in zip(P.ravel(),V.ravel()):
  v=int(abs(v));w=int(w)
  if v*y>x*w:x,y=v,w
 return F(x,y)
def denominator_packet(S):
 A0=denom(A,S,0);D0=denom(D,S,1);DZ=denom(Dzero,S,0)
 E=np.ones((1,)*4,dtype=object)
 for i in range(12):E=conv(E,A0 if i<3 else D0)
 E=conv(E,np.ones((2,1,1,1),dtype=object)) # degree elevation to radial 40
 Dlift=conv(D0,np.ones((2,1,1,1),dtype=object))
 assert Dlift.shape==DZ.shape and min(Dlift.ravel())>0
 out=[]
 for t in (0,1):
  ne,na,nd,nz=(restrict(X,t) for X in (E,A0,Dlift,DZ))
  amin=min(F(int(v),4**4*comb(4,i[0])) for i,v in np.ndenumerate(na))
  sq=isqrt(amin.numerator//amin.denominator);assert sq>0
  out.append((ne,sq,min(F(int(w),int(v)) for w,v in zip(nz.ravel(),nd.ravel()))))
 return out
denpack=[denominator_packet(S) for S in range(4)]
C=[]
for m,p in enumerate(PP):
 T=layer_polynomial(m,p);c=[]
 for S in range(4):
  d=[]
  for side in (0,1):
   E,sq,lam=denpack[S][side]
   N=numerator(T,S,max(0,3-m),side)
   assert N.shape==E.shape and min(E.ravel())>0
   d.append(maximum(N,E)*abs(mult)/sq)
  c.append(d)
 C.append(c)
 print('layer',m,'near/outer C',[[float(v) for v in w] for w in c],flush=True)
lam=[denpack[j][0][2] for j in range(4)]
assert min(lam)>F(5,1000)
mass=F(8,27)
Mlog=mass*sum(x[0] for x in C[0])
def exp_partial(k):return sum(F(k)**n/F(__import__('math').factorial(n)) for n in range(70))
assert exp_partial(F(7,5))>4
def bound(h):
 assert 0<h<=F(1,5)
 for Lg in range(1,20):
  if exp_partial(Lg)>1/h:break
 assert exp_partial(Lg)>1/h and exp_partial(4)>F(1,4)/min(lam)+h
 M0=F(0)
 for j,Lm in enumerate(lam):
  M0+=C[0][j][0]*4+C[0][j][1]*F(7,5)
  for m in range(1,9):
   n=max(0,3-m)
   if m<=3:near=Lm**(-m)/F(m*comb(8,m))
   else:near=h**(m-3)*Lm**(-3)/168
   outer=h**m*F(4**(3-n)-1,3-n)
   M0+=C[m][j][0]*near+C[m][j][1]*outer
 M0*=mass
 Fp=F('.0214322016')
 Up=F('-2.93')+h*Fp+h*h*(M0/2+Mlog*(F(Lg,2)+F(3,4)))
 UpD=F(5,2)*Up+h*Fp+h*h*(M0+Mlog*(Lg+1))
 return M0,Mlog,Up,UpD
for th in [5000,6000,7500,10000,12500,15000,20000,25000,50000,100000]:
 u=bound(F(1000,th))
 if th==5000:assert u[0]<F('15.686') and u[1]<F('.003747') and u[2]<F('-2.6117') and u[3]<F('-5.8971')
 print('TAIL SCALAR',th,*map(float,u),flush=True)
 if u[2]<0:
  print('CERTIFIED SIGN',th,'upper ceiling 1e-6',-(-(u[2]*10**6).numerator//(u[2]*10**6).denominator),flush=True)
 if u[3]<0:
  print('CERTIFIED RAW DERIVATIVE POSITIVE',th,'Li bracket upper ceiling 1e-6',-(-(u[3]*10**6).numerator//(u[3]*10**6).denominator),flush=True)
print('PASS all-layer exact curvature envelopes and finite radial bounds; no integration',flush=True)
```
