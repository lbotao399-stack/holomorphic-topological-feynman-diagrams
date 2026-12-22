# Two actual signed anchors, exact curvature: cover raw θ625–2000 without older intermediate notebooks
For the same individual raw held (6,7) width ray with all other width/source/gauge inputs fixed, actual A7<−0.21 throughout [750,2000] and A7<−0.10 throughout [625,750]. Alongside the already public signed bridges [2000,3000], [3000,5000] and practical tail [5000,∞), this proves strict A7 negativity for every raw θ≥625. No sign below 625, no new derivative sign, no other direction. The θ750 point was previously projected once; its signed directed integration was independently replayed without rerunning a signed grid.

## Only two signed anchors needed
Use F(v)=v^(−5/2) A7(1000/v). The immutable public note [INDIVIDUAL_PROTECTED_WIDTH_REDUCED_SIGNED_BRIDGE.md](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/6d7e840a757017aff0de571c54bb9fae29bf59b3/explore/ht-frontiers/INDIVIDUAL_PROTECTED_WIDTH_REDUCED_SIGNED_BRIDGE.md) (Git blob 0ad00043584d16c62ccae87c31bf9a9f3aa5628c), states actual signed A7(2000)∈(−0.516595900072,−0.516063613842), with signed projection SHA af240f695d30109fb18609a74579e07e4303f96251cd574648e6c36f82b39941 and independently checked directed order110 replay. Scaling by 2^(5/2) and comparing rational squares gives −2.93<F(1/2)<−2.85. The stronger public upper F(1/2)<−2.918 is not needed.

The actual θ750 signed reduced point has projection SHA-256 `9bbe6a0ac3c3e46f388040052986440ea8efcd2ca40c168220d320e3ba38990c`. The directed order-110 replay uses the independently checked angular Jacobi nodes with SHA-256 `d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3`, compensated coefficient envelope less than 13372, signed orientation center `838700688363811/140737488355328`, and directed radius less than 0.000007880893. It gives the actual A7(750) within (−5.959334696832,−5.959318935046). Multiplication by (9/16)√(3/4), using exact rational squared comparisons, gives −2.904<F(4/3)<−2.902. These are the only two width anchors for the new bridge. The earlier intermediate width anchors are unnecessary.

## Exact all-layer rational caps and curvature on a wider v-domain
Use the same actual combined second-derivative numerator, sector split r∈[0,1/4]∪[1/4,1], positive matching Bernstein denominator and exact signed layer controls as the public [practical right-tail note](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/6d7e840a757017aff0de571c54bb9fae29bf59b3/explore/ht-frontiers/INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md). The coefficient bounds depend on compact width coordinates only, not on v. The positivity A(v)≥A1 and D(v)=r·Dbar1+vD0≥Dbar1(r+λ_j v), λ_j>1/200 in the inner radial region, remain valid for all positive v. The change from the earlier h=1/5 to h=8/5 occurs in the explicit radial integral and log comparison only; it is not extrapolating a previously fixed-h curvature receipt.

The following exact rational caps hold separately in every sector, for the normalized absolute signed coefficientwise near/outer C at v-power m:
 m=0: (.005,11)
 m=1: (.00054,.107)
 m=2: (.000025,.00049)
 m=3: (.00000059,.0000094)
 m=4: (4.9e−8,5.0e−7)
 m=5: (4.5e−9,1.9e−8)
 m=6: (2.6e−10,3.1e−10)
 m=7: (1.4e−11,8.4e−13)
 m=8: (2.8e−16,6.0e−17).
All 72 sector/layer coefficient comparisons were checked exactly before the scalar arithmetic. A separate cold run used the individual exact sector ratios directly and certifies the same strict curvature bound, without rounding the coefficients or running a signed grid.

With h=8/5, e⁴>1/(4λ_j)+h follows using λ_j>1/200 and a finite positive exponential sum. Thus inner m=0 is at most log(1/v)+4; inner m=1,2,3 have exact beta bounds (200^m)/(m binom(8,m)), m≥4 at most h^(m−3)200³/168. Outside, m=0 integral log4<7/5 and m≥1 costs h^m(4^(3−n)−1)/(3−n), n=max(0,3−m). Multiply the per-sector upper sums by total angular mass 4·8/27. Since log(1/v)≤log2<1 on v∈[1/2,8/5], exact scalar gives |F″|<19 (outer display 18.97798995438602). This is a closed interval, away from v=0.

## Green and forward endpoint continuation
On [1/2,4/3] both actual anchors are <−2.85. The positive Dirichlet Green remainder is at most 19(5/6)^2/8. Hence F<−1.20 there. Since (1.20)²(1/2)^5>(0.21)², the physical bound is A7<−0.21 on raw [750,2000].

For the remaining short span v∈[4/3,8/5], let b=4/3, a=1/2. The derivative upper at b is the actual secant upper plus 19(b−a)/2, obtained from the weighted curvature identity. Use F(b)<−2.902 and F(a)>−2.93, giving p=(−2.902+2.93)/(b−a)+19(b−a)/2. With d=v−b≥0, F(v)<−2.902+d p+19d²/2; increasing d to 8/5−b gives upper display −0.10637333333333333. Since v≥4/3>1, A7≤F when the upper is negative. This proves raw A7<−0.10 on [625,750] without any θ1000 dependence. No sign of a derivative is inferred.

## Reproduction

Extend the exact signed all-layer checker in the [practical right-tail note](INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md) by changing its admissible cap assertion to `0<h<=F(8,5)`. The following exact scalar block is appended after the earlier checks. It uses the same archive pins and determinant inputs. The independent full cold run gave `M0+Mlog<16.173` at `h=8/5`; the proof only uses 19. The θ750 adapter follows separately; it takes the checked node file as argument and the exact θ750 projected JSON on standard input. Reconstruct the latter using the [degree-six fixed-width projection](INDIVIDUAL_PROTECTED_WIDTH_SIGN_THROUGH_5000.md) at width 750; the generated archive data themselves are not embedded here.

```python


```

### θ750 directed adapter

Run with a single BLAS thread.

```python
#!/usr/bin/env python3
"""Directed order-110 sign enclosure for saved θ750 reduced A7; no signed grid."""
import resource
resource.setrlimit(resource.RLIMIT_AS, (1536*1024**2,1536*1024**2))
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb,prod,isqrt
import json,hashlib,sys,numpy as np
PIN='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
raw_nodes=Path(sys.argv[1]).read_bytes(); assert hashlib.sha256(raw_nodes).hexdigest()==PIN
ns=[110]*4
nodes=json.loads(raw_nodes); payload=sys.stdin.buffer.read(); j=json.loads(payload)
assert hashlib.sha256(payload).hexdigest()=='9bbe6a0ac3c3e46f388040052986440ea8efcd2ca40c168220d320e3ba38990c'
print('width750 signed exact projection SHA256',hashlib.sha256(payload).hexdigest(),flush=True)
assert j['kind']=='exact-reduced-A7-theta750' and j['degree']==6 and j['theta']=='750'
L=[45,39,39,29];rho=[F(4,3),F(21,16),F(21,16),F(51,40)];ra=[23,27,27,35];rd=[23,27,27,35]
B0=list(map(int,j['T']))
A=list(map(int,j['A'])); Dd=list(map(int,j['D']))
assert len(A)==len(Dd)==16 and min(A+Dd)>0 and len(B0)==7**4
def inds(i,s):return tuple(i//s**(3-k)%s for k in range(4))
def idx(x,s):return ((x[0]*s+x[1])*s+x[2])*s+x[3]
def conv(P,n,Q): 
 m=n+1;R=[0]*m**4; o=[idx(inds(i,2),m) for i in range(16)]
 for i,v in enumerate(P):
  if v:
   p=idx(inds(i,n),m)
   for k,w in enumerate(Q):R[p+o[k]]+=v*w
 return R
def envelope(P,deg,aexp,dexp,mult):
 assert aexp+dexp==deg+2
 den=[1];s=1
 for i in range(aexp+dexp):
  den=conv(den,s,A if i<aexp else Dd);s+=1
 assert min(den)>0 and len(den)==(deg+3)**4
 dims=[deg+1]*4;num=list(map(abs,P));pw=[81,18,1]
 for axis in range(4):
  sd=prod(dims[axis+1:]);f=sd*dims[axis];g=f+2*sd
  out=[0]*(len(num)//f*g)
  for i in range(len(num)//f):
   for j in range(f):
    v=num[i*f+j]
    if v:
     for k,c in enumerate(pw):out[i*g+j+k*sd]+=c*v
  num=out;dims[axis]+=2
 m=max((F(v,w) for v,w in zip(num,den)))
 astar=min(a*9**sum(inds(i,2)) for i,a in enumerate(A))
 return m*abs(mult)/ (9**8*isqrt(astar))
u=F(1,1<<53);rel=2*u
def cfloat(f):
 x=float(f);assert abs(F(x)-f)<=rel*abs(f);return x
def pfloat(q,a0):
 if q==0:return 0.0
 with localcontext() as c:
  c.prec=95
  v=float(D(q.numerator)/D(q.denominator)/D(a0).sqrt())
 assert v*q>0 and (1-rel)**2<=F(v)**2*a0/q**2<=(1+rel)**2
 return v
def axis(t,q,j):
 t=np.moveaxis(t,j,0);r=np.zeros((len(q),)+t.shape[1:],dtype=np.float64)
 ext=(len(q),)+(1,)*(t.ndim-1)
 for b in range(len(t)):r+=q[:,b].reshape(ext)*t[b]
 return np.moveaxis(r,0,j)
def detgrid(data,ratios):
 co=[F(x,data[0])*prod(ell**e for ell,e in zip(L,inds(i,2))) for i,x in enumerate(data)]
 assert min(co)>=1 and max(co)<10**5
 for j,R in enumerate(ratios):
  bit=1<<(3-j)
  assert all(F(1,R)<co[i|bit]/co[i]<R for i in range(16) if not i&bit)
 return np.asarray(list(map(cfloat,co))).reshape((2,)*4)
def calc(P,deg,aexp,dexp,mult):
 # Density mult*P/(a^(aexp+1/2)*d^dexp), computed in normalized compact Bernstein basis.
 C=envelope(P,deg,aexp,dexp,mult)
 print('exact C gate C<=100000:',C<=100000,'display',float(C),flush=True)
 assert C<=100000, 'No directed solve: verified coefficient cap exceeded'
 e0=[(rr+1/rr-2)/4 for rr in rho]
 def eta(R):return [(1-e*(r-1))/(1+e*(r+1)) for e,r in zip(e0,R)]
 ea,ed=eta(ra),eta(rd); assert all(0<v<1 for v in ea+ed)
 # The coefficientwise compensated numerator envelope uses positive Bernstein evaluations.
 # Only the denominator's actual 3/2 and 7 powers incur ellipse-to-real comparison losses;
 # round 3/2 upwards to 2. No other factors change from the previous proof.
 assert (deg,aexp,dexp)==(6,1,7)
 err=[F(8,3)*C*ell*216*E**(-2)*J**(-7)*rr**(1-2*n)/(rr-1)
       for ell,E,J,rr,n in zip(L,ea,ed,rho,ns)]
 ar=F(4096)*u/(1-F(4096)*u)*C*6**4+F(1,10**100)
 rad=sum(err)+ar
 print('envelope',deg,'C',float(C),'radius',float(rad), flush=True)
 assert F(1,4)>F(3,4)**5
 lim=F(1,50)
 assert rad/2<lim, "No directed solve: fixed n110 radius too large"
 print('n110 ORDER PASS: normalized radius bound',float(rad/2),flush=True)
 lin=[];wb=[]
 for n in ns:
  g=nodes[str(n)];assert len(g)==n
  x=np.asarray([r['u'] for r in g]);y=np.asarray([r['v'] for r in g]);w=np.asarray([r['w'] for r in g])
  assert min(x)>1e-7 and min(y)>1e-7 and min(w)>1e-8
  U=[np.ones(n)];V=[np.ones(n)]
  for j in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
  W=np.stack([U[i]*V[deg-i]*float(comb(deg,i))*w for i in range(deg+1)],axis=0)
  lin.append(np.stack([y,x],axis=1));wb.append(W)
 AA=detgrid(A,ra);DD=detgrid(Dd,rd)
 for k in (3,2,1):AA=axis(AA,lin[k],k);DD=axis(DD,lin[k],k)
 out=np.zeros((deg+1,)*4,dtype=np.float64)
 for k in range(0,ns[0],2):
  a=axis(AA,lin[0][k:k+2],0);d=axis(DD,lin[0][k:k+2],0)
  assert min(a.min(),d.min())>.999 and max(a.max(),d.max())<10**5
  v=np.sqrt(a);v2=v*v
  assert np.all(v>0) and np.all(v2>=a*(1-2**-50)) and np.all(v2<=a*(1+2**-50))
  # explicit repeated multiplies keep 4096-path operation bound straightforward.
  ap=np.ones_like(a);dp=np.ones_like(d)
  for _ in range(aexp):ap*=a
  for _ in range(dexp):dp*=d
  z=1.0/((ap*v)*dp)
  for l in (3,2,1):z=axis(z,wb[l],l)
  out+=axis(z,wb[0][:,k:k+2],0)
 assert np.all(np.isfinite(out)) and np.min(out)>0
 scale=A[0]**aexp*Dd[0]**dexp
 p=np.asarray([pfloat(F(x*mult*prod(L),scale)*prod(F(ell**e,comb(deg,e)) for ell,e in zip(L,inds(i,deg+1))),A[0])
               for i,x in enumerate(P)])
 assert np.max(np.abs(p))<10.**100 and np.all(np.isfinite(p))
 terms=p*out.ravel()
 while len(terms)>1:
  n=len(terms)//2;z=terms[:2*n:2]+terms[1:2*n:2]
  if len(terms)%2:z=np.append(z,terms[-1])
  terms=z
 center=F(float(terms[0]))
 print(json.dumps(dict(degree=deg,center=str(center),radius=str(rad),lower=str(center-rad),upper=str(center+rad),
                       approx=[float(center-rad),float(center+rad)],orders=ns)), flush=True)
 return center-rad,center+rad
dl,du=calc(B0,6,1,7,720*10**28)
assert dl>0
print('physical A7 at 750',float(-du),float(-dl))
# B(-1/3) negative, exact squared rescaling.
assert dl**2 * F(3,4)**5> F('2.85')**2
print('PASS B(-1/3) < -2.85')
print('n110 directed-process maxRSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
```
