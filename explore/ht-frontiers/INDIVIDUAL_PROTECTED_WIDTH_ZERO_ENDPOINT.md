# The zero-width endpoint on the individual protected (6,7) ray

Keep all other widths, original source, gauge, midpoint conventions and orientation fixed. Let x=(x0,x1,x2,x3) denote the four positive integrated active widths. The independently verified degree-six reduced numerator is U(x,θ)=Σ_{i=0}^6 θ^i U_i(x), of active degree at most six in each coordinate. The normalized signed coefficient is exactly

A7(θ) = −720·10^28 ∫_{R_+^4} U(x,θ) / [a(x,θ)^(3/2) d(x,θ)^7] dx,

where a=a0+θa1 and d=d0+θd1 are multiaffine in x. The formula initially holds for θ>0. Its right side has a holomorphic continuation to Re θ>−125/94. Both a0 and d0 have strictly positive coefficients in all 16 Boolean monomials; a1 and d1 have nonnegative coefficients. Coefficientwise upper slope ratios are respectively 6033047015/8032028003 and 24057032005/32052018001, each strictly less than 94/125. These rational checks use only the pinned 32+32 affine arrays (canonical SHA e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8).

Indeed set L=(2,1,2,1) and x_j=L_j u_j/(1−u_j), 0≤u_j≤1. After multiplication by Π(1−u_j), the determinants are positive Bernstein forms at θ=0, with strict positive minima on the closed cube. For θ in any compact subset of the stated half-plane, the real part of each compact determinant is bounded below by a common strictly positive constant: at each Bernstein vertex f0+Re(θ)f1 ≥ f0 min(1,1+(94/125)Re θ). Principal square root is holomorphic there. Multiplying U by Π(1−u_j)^6 gives a polynomial with uniformly bounded coefficients on compact θ sets. Combining the denominator degree 3/2+7 with the Jacobian degree −2 in each coordinate leaves the integrable measure Π sqrt(1−u_j) du times ΠL_j, with bounded holomorphic integrand. Dominated parameter integration proves the stated domain. It is a certified domain, not a maximal domain or a singularity assertion on its boundary.

## Actual signed value and near-zero interval

Directed order-110 integration of U0, denominator a0,d0, gives −2196093.497722534 < A7(0) < −2196093.481896026. The pinned U0 SHA is a28537767104ca361a7a4af196d180c785a4985b466c30702fa28a85d21a51cc. The directed quadrature naturally produces the opposite orientation, and the exact lo/hi in the exact receipt below must be negated and swapped. The n110 node SHA is d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3. The scalar gate checks all bidirectional determinant vertex ratios <2 at the chart axes. With ρ=3/2 and the previously validated compact Bernstein ellipse and binary64 operation bounds, spectral error <1.1e−27 and total absolute error <0.008. A cold independent run replayed the directed and scalar proofs, matching exact receipt fields.

Here is a quadrature-free continuation from this actual signed value. Define D_θ=(1+θa1/a0)^(−3/2)(1+θd1/d0)^(−7). For real θ≥0, 0<D_θ≤1 and 1−D_θ≤ (3/2)a1 θ/a0+7d1 θ/d0≤(799/125)θ by the tangent inequalities and 1−pq≤(1−p)+(1−q). Let M_i bound 720·10^28 times the integral of |U_i|/(a0^(3/2)d0^7). For exact M_i use the chart above, the smallest Boolean compact coefficient for each determinant, and absolute monomial coefficients of U_i. For each compact numerator exponent k, the one-axis moment is m_k=∫_0^1u^k(1−u)^(6−k+1/2)du with m_0=2/15 and m_{k+1}/m_k=(2k+2)/(13−2k). All moments are positive rational. The factor Π L_j and coefficients L_j^k are retained; using floor(sqrt(min a0)) only enlarges the bound. Exact integer upper M_i in increasing i are [3356204835,14647131052,30600733932,35768574343,23338088720,7903712694,1081408592]. This proves

|A7(θ)−A7(0)| ≤ (799/125)θ M_0 + Σ_{i=1}^6 θ^i M_i.

At θ=1/20000 the exact signed upper A7(0)+right side is <−390000, hence A7<−390000 on the closed interval [0,1/20000]. Exact algebra replay the exact beta-moment scalar below. This interval is separate from [certified large positive widths](INDIVIDUAL_PROTECTED_WIDTH_SIGN_FROM_554_AND_MONOTONICITY.md), and entails no assertion about the intermediate region, other protected directions or monotonicity.

## Pinned replay inputs and outputs

Reconstruct the signed U layers as in the [all-layer signed curvature certificate](INDIVIDUAL_PROTECTED_WIDTH_PRACTICAL_RIGHT_TAIL.md); raw generated coefficient and node arrays are not embedded. Use its immutable cofactor layout and signed graph source. For the following directed stage pass the affine cofactor JSON and the order-110 node JSON as filenames. Provide the tagged U0 base64/xz stream in the original manifest encoding on standard input. The scalar then consumes the full tagged U0,…,U6 streams on standard input, with filenames for the affine JSON, the layer manifest, and the directed receipt. The independently repeated receipt was byte-equal on the rational center, radius and endpoints.

```json
{
  "exit_code": 0,
  "raw_signed_orientation_negates_physical": true,
  "U0_sha256": "a28537767104ca361a7a4af196d180c785a4985b466c30702fa28a85d21a51cc",
  "affine_sha256": "e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8",
  "nodes_sha256": "d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3",
  "receipt": {
    "degree": 6,
    "center": "1179018714711171/536870912",
    "radius": "41308124712108780354653105695229933933040640009424976667023860000462257307301582126933549612079482253979582613900906806598038413276257770163562452982595782768337742270361607253406236125806102064217569485332196497216325001698909876888994330936928411532094082933290739696223528037299496639196729361621019/5220119003182329913693601870187294729680113287670149578456667951523183616072534062361258061020642175694853321964972163250016989098768889943309369284115320940829332907396962235280372994966391967293616210190000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
    "lower": "11463869317610299562624402086916035802511320821332246668937830030893283426299524221946712115147141326817984287871084767378234480304203643299399500140145142534345628813982413333883973158654125367017136208598253752036701019064087672251285435611005669063071588467905917066709260303776471962700503360803270638378981/5220119003182329913693601870187294729680113287670149578456667951523183616072534062361258061020642175694853321964972163250016989098768889943309369284115320940829332907396962235280372994966391967293616210190000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
    "upper": "11463869400226548986841962796222247192971188687413526687787783364941003427224038836549876369014240550976948795830249995180048093500280469851915040467270048499537194350657897874607187665466597618629340337033392722701094013496737675649105189388994330936928411532094082933290739696223528037299496639196729361621019/5220119003182329913693601870187294729680113287670149578456667951523183616072534062361258061020642175694853321964972163250016989098768889943309369284115320940829332907396962235280372994966391967293616210190000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
    "approx": [
      2196093.481896027,
      2196093.4977225335
    ],
    "orders": [
      110,
      110,
      110,
      110
    ]
  }
}
```

### Directed endpoint

```python
#!/usr/bin/env python3
"""One directed n110 replay at raw held width theta=0. No signed grid."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(1536*1024**2,1536*1024**2))
from decimal import Decimal as Dec, localcontext
from pathlib import Path
import numpy as np

from fractions import Fraction as F
import json,hashlib,base64,lzma,sys
from math import comb,prod,isqrt
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
assert sys.stdin.readline().strip()=='U0'
p=[]
for row in sys.stdin:
 if row.strip()=='END':break
 p.append(row.strip())
bin=lzma.decompress(base64.b64decode(''.join(p),validate=True))
assert hashlib.sha256(bin).hexdigest()=='a28537767104ca361a7a4af196d180c785a4985b466c30702fa28a85d21a51cc'
j=json.loads(bin);assert j['kind']=='exact-joint-reduced-A7-theta-power' and j['theta_power']==0 and j['active_degree']==6
B=list(map(int,j['T'])); assert len(B)==2401
A,D=[[int(v[k][int(f'{i:04b}'[::-1],2)]) for i in range(16)] for k in ('a','d')]
assert min(A+D)>0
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
  den=conv(den,s,A if i<aexp else D);s+=1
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

C=envelope(B,6,1,7,720*10**28)
print("unsigned C display",float(C))
def rr(Z,k,l):
 bit=1<<(3-k)
 return max(max(F(l*Z[i|bit],Z[i]),F(Z[i],l*Z[i|bit])) for i in range(16) if not i&bit)
def loss(r,R):
 e=(r+1/r-2)/4
 d=1-e*(R-1)
 if d<=0:return None
 return (1+e*(R+1))/d

L=[2,1,2,1]; rho=F(3,2)
assert all(rr(a,k,l)<2 for a in (A,D) for k,l in enumerate(L))
assert C<F(13500000)
lossmax=loss(rho,F(2))
trunc=F(8,3)*216*C*sum(L)*lossmax**9*rho**(-219)/(rho-1)
rounding=F(4096,2**53-4096)*C*6**4+F(1,10**100)
assert trunc<F(11,10**28)
assert trunc+rounding<F('.008')
print("PASS θ0 order-110 eligibility",float(C),float(trunc),float(rounding))

pin='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
nb=Path(sys.argv[2]).read_bytes(); assert hashlib.sha256(nb).hexdigest()==pin
nodes=json.loads(nb);ns=[110]*4
u=F(1,1<<53);rel=2*u
def cfloat(f):
 x=float(f);assert abs(F(x)-f)<=rel*abs(f);return x
def pfloat(q,a0):
 if q==0:return 0.0
 with localcontext() as c:
  c.prec=95
  v=float(Dec(q.numerator)/Dec(q.denominator)/Dec(a0).sqrt())
 assert v*q>0 and (1-rel)**2<=F(v)**2*a0/q**2<=(1+rel)**2
 return v
def axis(t,q,j):
 t=np.moveaxis(t,j,0);r=np.zeros((len(q),)+t.shape[1:],dtype=np.float64)
 ext=(len(q),)+(1,)*(t.ndim-1)
 for b in range(len(t)):r+=q[:,b].reshape(ext)*t[b]
 return np.moveaxis(r,0,j)
def detgrid(data,ratios):
 co=[F(x,data[0])*prod(ell**e for ell,e in zip(L,inds(i,2))) for i,x in enumerate(data)]
 assert min(co)>F(1,16) and max(co)<16
 for j,R in enumerate(ratios):
  bit=1<<(3-j)
  assert all(F(1,R)<co[i|bit]/co[i]<R for i in range(16) if not i&bit)
 return np.asarray(list(map(cfloat,co))).reshape((2,)*4)
def calc(P,deg,aexp,dexp,mult):
 rad=trunc+rounding
 assert (deg,aexp,dexp)==(6,1,7) and rad<F('.008')
 lin=[];wb=[]
 for n in ns:
  g=nodes[str(n)];assert len(g)==n
  x=np.asarray([r['u'] for r in g]);y=np.asarray([r['v'] for r in g]);w=np.asarray([r['w'] for r in g])
  assert min(x)>1e-7 and min(y)>1e-7 and min(w)>1e-8
  U=[np.ones(n)];V=[np.ones(n)]
  for j in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
  W=np.stack([U[i]*V[deg-i]*float(comb(deg,i))*w for i in range(deg+1)],axis=0)
  lin.append(np.stack([y,x],axis=1));wb.append(W)
 AA=detgrid(A,[2]*4);DD=detgrid(D,[2]*4)
 for k in (3,2,1):AA=axis(AA,lin[k],k);DD=axis(DD,lin[k],k)
 out=np.zeros((deg+1,)*4,dtype=np.float64)
 for k in range(0,ns[0],2):
  a=axis(AA,lin[0][k:k+2],0);d=axis(DD,lin[0][k:k+2],0)
  assert min(a.min(),d.min())>1/32 and max(a.max(),d.max())<32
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
 scale=A[0]**aexp*D[0]**dexp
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

dl,du=calc(B,6,1,7,720*10**28)
print("physical A7(0)",float(-du),float(-dl),flush=True)
print("maxRSS KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
print("sign",("negative" if dl>0 else ("positive" if du<0 else "unresolved")),flush=True)
```

### Exact near-zero bound

```python
from fractions import Fraction as F
import json,hashlib,base64,lzma,sys
from math import prod,isqrt
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
A,D=[[int(v[k][int(f'{i:04b}'[::-1],2)]) for i in range(16)] for k in ('a','d')]
assert min(A+D)>0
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
  den=conv(den,s,A if i<aexp else D);s+=1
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



L=(2,1,2,1)
from math import comb
def co(c):return [x*prod(l**e for l,e in zip(L,inds(i,2))) for i,x in enumerate(c)]
amin=min(co(A));dmin=min(co(D))
pre=F(720*10**28*prod(L),amin*isqrt(amin)*dmin**7)
mom=[F(2,15)]
for i in range(6):mom.append(mom[-1]*F(2*(i+1),13-2*i))
weight=[prod(l**e*mom[e] for l,e in zip(L,inds(i,7))) for i in range(2401)]
direct_caps=[]
manifest=json.load(open(sys.argv[2]))['files'];caps=[]
for i in range(7):
 k=f'U{i}';assert sys.stdin.readline().strip()==k
 rows=[]
 for row in sys.stdin:
  if row.strip()=='END':break
  rows.append(row.strip())
 enc=''.join(rows);m=manifest[k]
 assert len(enc)==m['base64_chars']
 xz=base64.b64decode(enc,validate=True)
 assert hashlib.sha256(xz).hexdigest()==m['xz_sha256']
 raw=lzma.decompress(xz)
 assert hashlib.sha256(raw).hexdigest()==m['raw_sha256']
 J=json.loads(raw);assert J['kind']=='exact-joint-reduced-A7-theta-power' and J['theta_power']==i and J['active_degree']==6
 B=list(map(int,J['T']));assert len(B)==2401
 c=envelope(B,6,1,7,720*10**28)
 caps.append(c.__ceil__())
 direct_caps.append((pre*sum(abs(k)*w for k,w in zip(B,weight))).__ceil__())

assert direct_caps==[3356204835,14647131052,30600733932,35768574343,23338088720,7903712694,1081408592]
for k in ('a','d'):
 raw=list(map(int,v[k]))
 assert all(F(0)<=F(raw[i+16],raw[i])<F(94,125) for i in range(16))
J=json.load(open(sys.argv[3]))
assert J['exit_code']==0 and J['raw_signed_orientation_negates_physical']
center=F(J['receipt']['center']);rad=F(J['receipt']['radius'])
lo=F(J['receipt']['lower']);hi=F(J['receipt']['upper'])
assert hi==center+rad and lo==center-rad
assert F('2196093.48')<lo<=hi<F('2196093.50')
h=F(1,20000);diff=F(799,125)*direct_caps[0]*h+sum(c*h**i for i,c in enumerate(direct_caps) if i)
assert -lo+diff<-390000
print("PASS A7(theta)<-390000 uniformly on [0, 1/20000]",float(-lo+diff))
```
