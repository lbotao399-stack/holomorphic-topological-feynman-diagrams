# Directed signed far derivative in the protected individual-width A7 family
Scope: actual normalized A7 on the raw held (6,7) width θ alone, other held widths/source/gauge/midpoint data fixed. Let v=1000/θ and F(v)=v^(−5/2)A7(1000/v). The actual signed F′(0) lies in the exact outward interval (0.0214321959,0.0214322016). Thus the coefficient f1=1000^(7/2)F′(0) in the physical asymptotic expansion lies in (677745545.25,677745722.02) and is strictly positive. This is an endpoint derivative of the normalized function, not a global raw-width monotonicity assertion. The finite-width gap after the [signed bridge through 5000](INDIVIDUAL_PROTECTED_WIDTH_SIGN_THROUGH_5000.md) is not filled. No additional signed projection or finite-width point integration was run.

## Exact integrand and endpoint differentiation
Use the exact U5 and U6 raw θ coefficient layers; raw SHA256 13b3ea32d7819910ce711f5e8b2631276e04f06c2258dfa798cf70c5c724346d and 5aed8ec1abbed58ebb00a902e19bb8b84552dd8c03fcbe4e71f075935382f55c. Decode and check raw and compressed digests before the directed stage. Derive affine a0,a1,d0,d1 with the exact 32-Boolean determinant-only emitter reproduced below, pinning canonical signed source f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761. This emitter computes determinant/return cofactors only, not a signed projection.

For A=1000a1, D=1000d1, V0=1000^6 U6, V1=1000^5 U5, the derivative of V(v)/(A(v)^(3/2)D(v)^7) at v=0 equals P/(2 A^(5/2)D^8), where
 P=2ADV1−(3a0D+14Ad0)V0.
The physical overall multiplier is −720·10^28 before the 1/2. Assemble P coefficientwise exactly, verifying active degree ≤8 in each coordinate and active total degree ≤29. Four rational direct checks compare with the derivative of [V/(A^(3/2)D^7)]², independently computed as V0 P/(A^4 D^15). These are exact polynomial evaluations of saved tensors, not signed graph probes.

In the chart x_i=25(1-u_i)/u_i, compact numerator is ∏u_i^8 P and therefore has total compact order at least three. Partition by max u_j=r, u_i=r w_i (i≠j), and factor r³ from the compact numerator, r from compact D. The residual radial measure is dr: the active weights and coordinate Jacobian give r^5, the numerator r³ and d power r^8, leaving exactly r^0. The angular weights are ∏sqrt(w_i). Compact a^(5/2) and (compact D/r)^8 remain positive sector denominators. The numerical multiplier is −360·10^28·25^4.

This is the actual derivative of the integrated normalized F at zero, not formal differentiation of an asymptotic series. In the compact chart the exact reduced total degree≤27 implies V(v) terms v^m have order ≥max(0,3−m) in r; hence near the corner |V(v)|≤C(r+v)^3 and |∂vV(v)|≤C′(r+v)^2. The positive compact A is bounded below, and compact D≥c(r+v): D0 has all positive monomial mask entries, while D1 misses only the full active mask and its compact Bernstein sum is ≥c′[1−∏(1−u_i)]≥c′r. The derivative density before radial-angular weight is therefore bounded by C″(r+v)^−5≤C″r^−5. Multiplying by the sector radial weight r^5 gives a uniform integrable bound for v near zero. Together with positivity away from the corner, dominated differentiation establishes the exact integral for F′(0).

## Directed numerical enclosure and arithmetic gates
The sector numerator converts to scaled positive-basis comparison at degrees (32,10,10,10), matching a²(D/r)^8; the exact absolute coefficientwise comparison yields per-sector envelopes C<1410. Sector A and D/r are exactly the prior normalized projected determinants, up to constant scale, so the independently verified positive spectra and affine ratios ≤41 still apply. The fixed-sector spectral guard was recomputed exactly. On each line ellipse ρ=6/5, η=40/81, the actual denominator affine-factor powers sum to 34 radially and 10.5 angularly. The positive numerator envelopes have degrees 32 and 10 respectively; Bernstein complex line comparison therefore uses η^-34 and η^-11 with no growing leftover |z|+|1−z| factor. Standard one-axis Chebyshev error and positive tensor telescoping use sector mass 8/27.

Radial dr quadrature requires no new nodes. Symmetrize existing exact n150 r·dr via ∫f(r)dr=∫r[f(r)+f(1−r)]dr. The combined 300 positive weighted nodes still integrate every polynomial through degree299 exactly. The compressed radial table restores raw SHA-256 45b35117e5dacb18e0367aad0bd65c2e01b4ceca1ceed2742d2b850f7499f0a4, independently reverified exact root/Christoffel enclosures before this run. Angular table is the independently certified and mirrored order-110 sqrt(1-u) rule, raw SHA d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3. No new nodes or signed grid.

The exact sum of analytic and coarse machine error before quadrature was <4.25·10^-9, passing the prescribed <0.003 gate. Positivity of all moment contractions, checked relative node/coefficient conversions, sqrt residual, ±gamma_8192 arithmetic and the same exact absolute underflow allowance as directed f0 then enclose each signed sector. Four-row slabs, single BLAS thread, 1536 MiB process address-space cap and 250s wall cap; observed maxRSS 524488 KiB, solver EXIT0. Sector dyadic centres:
- 6242293058130383/1152921504606846976,
- 644462321310551/2305843009213693952,
- 2659201454462995/576460752303423488,
- 6413357859785189/576460752303423488.
Sector directed radii display 7.310143156919173e−10, 6.550861290681953e−10, 7.310149391868046e−10, 6.776607881288466e−10, respectively. All sectors positive; total displayed enclosure [0.02143219597031509,0.021432201559867435]. The exact rational numerical receipt is given below. Both directed runs produced the same dyadic centers and rational endpoints.

The directed adapter takes the angular-node filename, radial gzip/base64 text, determinant-only emitter source text, and a JSON layer manifest as arguments. Feed U5 then U6 base64 streams with corresponding label lines and END terminators. This directed stage does not invoke a signed grid; the cofactor emitter verifies the canonical source SHA.


## Exact signed coefficient reconstruction

Start with the [pinned signed graph source](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs) and the same orientation sum as the [reduced signed-grid method](INDIVIDUAL_PROTECTED_WIDTH_SIGN_THROUGH_5000.md). The reduction is T=a⁴U, with degree at most six separately in each active width, degree at most six in the held raw width θ, and total degree at most 27. Keeping a fixed θ, each exact quotient at the 7⁴ integer active probes recovers one width polynomial via tensor interpolation. The run used the center value u₀=U(1000), center derivative u₁=U′(1000), leading u₆=[θ⁶]U, and four width polynomials at θ=750,3000,5000,10000. Set s=θ−1000 and write U=u₀+s u₁+s²Q₃(s)+s⁶u₆. At the four nonzero s values −250,2000,4000,9000, subtract the three known terms, divide coefficientwise by s², and interpolate cubic Q₃. Then U₅=[s³]Q₃−6000u₆ and U₆=u₆. All polynomial equalities and five additional mixed-width held-out tuples were checked exactly. The two coefficient arrays and node tables are not embedded in this note, so the directed adapter is not a self-contained download.

### Directed receipt and layer pins

```json
{
  "definition": "F(v) = v^(-5/2) A7(1000/v)",
  "lower": "33122994019736717189530478496791581410164771423250793199952905857932925676011191557140828358330945023587949105418790766578858773684080875331377166037798075972760925536743398339677974765872348443482336965280348988309682501039228838813143357179418632948991319681949227406462751426042699422653927977741000078270827362236690843056192229177007292458908947122285245456893757715942251078842003410982215688978800468698856672124373510152898262802275896122021255601196022323339320595873637793277658425050954739/1545478310557354949122114359659263850956345948939026353427816043854171165542337296532071629732111115933055989143830861620039973858452716056592043884629093698399532322729889107037388961913688969428863597289245314292940384856436795880950938169516427261295140510727169861271126906005347622830639877965003266461913067944969412656354036069442808432287604721800880835387322311575319618883759431486177017856000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
  "upper": "33123002658268630800736359847076360212502779939188208328255534816258425607596568565318131069731365895011963535943468617200161055602244122662001015766201002860123075301806218921339592071271602848276249931865464642701638405639459651856698685783032592186643915358700126922220202129357687125536442494073773255048659436555595123491521841490645024067486337150979934311242553072180603986945864108238757879021199531301143327875626489847101737197724103877978744398803977676660679404126362206722341574949045261/1545478310557354949122114359659263850956345948939026353427816043854171165542337296532071629732111115933055989143830861620039973858452716056592043884629093698399532322729889107037388961913688969428863597289245314292940384856436795880950938169516427261295140510727169861271126906005347622830639877965003266461913067944969412656354036069442808432287604721800880835387322311575319618883759431486177017856000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000",
  "source": "signed U5/U6, exact ξ-sector directed radial Legendre via mirrored r·dr, angular n110",
  "radial_node_sha256": "45b35117e5dacb18e0367aad0bd65c2e01b4ceca1ceed2742d2b850f7499f0a4",
  "angular_node_sha256": "d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3"
}
```

```json
{
  "files": {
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

### Cofactor emitter (determinants only)

```javascript
'use strict';
const fs=require('fs'),crypto=require('crypto');
const src=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(src).digest('hex')!=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761')throw 'bad pin';
const code=String.raw`
const J=14, active=[2,3,7,12], axes=[...active,J], Ls=Ls_input.map(BigInt);
const F=Array.from({length:8},()=>Array(8).fill(0n));
function add(A,j,t){for(const [k,x] of scol[j])for(const [l,y] of scol[j])A[k][l]+=t*x*y;}
for(let j=0;j<17;j++)if(j!==E&&!axes.includes(j))add(F,j,(I2.has(j)||j===16)?1000n:1n);
const aa=[], VV=[];
for(let k=0;k<32;k++){
 const A=F.map(r=>r.slice());for(let j=0;j<5;j++)if(k>>j&1)add(A,axes[j],1n);
 const [a,U]=adjugate(A);aa.push(a);
 VV.push(scol.slice(0,16).map(C=>scol.slice(0,16).map(D=>C.reduce((z,[i,x])=>z+D.reduce((w,[j,y])=>w+x*U[i][j]*y,0n),0n))));
}
for(let i=0;i<5;i++)for(let s=0;s<32;s++)if(s>>i&1){
 const j=s^(1<<i);aa[s]-=aa[j];
 for(let k=0;k<16;k++)for(let l=0;l<16;l++)VV[s][k][l]-=VV[j][k][l];
}
console.log(JSON.stringify({a:aa.map(String),d:VV.map(V=>String(V[E][E]))}));
`;
new Function('Ls_input',src.toString().split('function compactNumerator')[0]+';{'+code+'}')([3,2,2,2]);
```

### Directed adapter

Run at one BLAS thread in the directory of the pinned signed grid file. The adapter consumes the separately generated signed coefficient and node inputs documented above.

```python
#!/usr/bin/env python3
"""Directed normalized signed far derivative F'(0) from exact saved U5/U6; no signed grid."""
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
ang=Path(sys.argv[1])
raw_r=gzip.decompress(base64.b64decode(sys.argv[2],validate=True))
assert hashlib.sha256(raw_r).hexdigest()=='45b35117e5dacb18e0367aad0bd65c2e01b4ceca1ceed2742d2b850f7499f0a4'
data=json.loads(subprocess.run(['timeout','10s','node','-','./signed_grid.cjs'],input=sys.argv[3].encode(),stdout=subprocess.PIPE,check=True).stdout)
print('READY exact private far signed θ⁵ and θ⁶ layers',flush=True)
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
mf=json.loads(sys.argv[4]);rpoly,*X=ring('x0,x1,x2,x3',ZZ)
def coord(i,n):return tuple(i//n**(3-k)%n for k in range(4))
def read_layer(k):
 m=mf['files'][f'U{k}']
 j=get_blob(f'U{k}',m['xz_sha256'],m['raw_sha256'],m['base64_chars'])
 assert j['kind']=='exact-joint-reduced-A7-theta-power' and j['theta_power']==k and j['active_degree']==6 and len(j['T'])==7**4
 P=rpoly.from_dict({coord(i,7):int(v) for i,v in enumerate(j['T']) if int(v)})
 assert all(sum(q)<=27-k for q in P)
 return P
assert mf['files']['U5']['raw_sha256']=='13b3ea32d7819910ce711f5e8b2631276e04f06c2258dfa798cf70c5c724346d'
assert mf['files']['U6']['raw_sha256']=='5aed8ec1abbed58ebb00a902e19bb8b84552dd8c03fcbe4e71f075935382f55c'
U5=read_layer(5);U6=read_layer(6)
def dc(k,m):
 p=list(map(int,data[k][16*m:16*m+16]))
 return rpoly.from_dict({tuple(i>>j&1 for j in range(4)):v for i,v in enumerate(p) if v})
aa0,aa1,dd0,dd1=dc('a',0),dc('a',1),dc('d',0),dc('d',1)
A0,A1,D0,D1=aa0,1000*aa1,dd0,1000*dd1
V0,V1=1000**6*U6,1000**5*U5
P=2*A1*D1*V1-(3*A0*D1+14*A1*D0)*V0
assert all(sum(q)<=29 and max(q)<=8 for q in P)
def value(p,x):return sum(int(v)*prod(w**k for w,k in zip(x,m)) for m,v in p.items())
# Independent at-point quotient derivative check before compactification, using the square
# of V/(A^(3/2)D^7), whose denominator and derivative are rational.
for x0 in ((1,2,3,4),(11,2,5,9),(1,100,20,7),(650,3,4,90)):
 a,d,e,g,y,z=[value(p,x0) for p in (A1,D1,A0,D0,V0,V1)]
 q=a**3*d**14; qp=3*a*a*e*d**14+14*a**3*d**13*g
 assert q>0 and F(2*y*z*q-y*y*qp,q*q)==F(y*value(P,x0),a**4*d**15)
A=[int(A1.get(coord(i,2),0)) for i in range(16)]
D=[int(D1.get(coord(i,2),0)) for i in range(16)]
assert min(A)>0 and min(D[:15])>0 and D[15]==0
T=np.array([int(P.get(coord(i,9),0)) for i in range(9**4)],dtype=object).reshape((9,)*4)
print('PASS exact signed F-prime raw numerator from pinned U5/U6, four rational square-derivative checks; deg≤8, total≤29',flush=True)
L=25;mult=-360*10**28*L**4
def ixs(m):return tuple((m>>(3-j))&1 for j in range(4))
def appl(data,M,ax,otype):
 t=np.moveaxis(data,ax,0)
 r=np.zeros((len(M),)+t.shape[1:],dtype=otype)
 for k,row in enumerate(M):
  for j,w in enumerate(row):
   if w:r[k]+=t[j]*w
 return np.moveaxis(r,0,ax)
# Compact u polynomial, before dividing sector radial power.
M=[[L**k*(-1)**(n-8+k)*comb(k,n-8+k) if 0<=n-8+k<=k else 0 for k in range(9)] for n in range(9)]
for ax in range(4):T=appl(T,M,ax,object)
assert not any(T[q] for q in np.ndindex(T.shape) if sum(q)<3)
udeg=(32,10,10,10)
def numerator(sector):
 S=np.zeros((30,9,9,9),dtype=object)
 for q in np.ndindex(T.shape):
  r=sum(q)-3
  if r>=0 and T[q]:S[(r,*[q[i] for i in range(4) if i!=sector])]+=T[q]
 # Scaled Bernstein coefficients at matched denominator degree (multiply by every binomial).
 for i,degree in enumerate(udeg):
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
def controls(sector):
 P=numerator(sector);a=denom(A,sector,0);d=denom(D,sector,1)
 Dtot=np.ones((1,)*4,dtype=object)
 for k in range(10):Dtot=conv(Dtot,a if k<2 else d)
 assert Dtot.shape==P.shape
 num,den=0,1
 for v,w in zip(P.ravel(),Dtot.ravel()):
  v=abs(v)
  if v*den>num*w:num,den=v,w
 a_min=min(F(v,comb(4,i[0])) for i,v in np.ndenumerate(a))
 sq=isqrt(a_min.numerator//a_min.denominator);assert sq>0
 C=F(num*abs(mult),den*sq)
 return P,a,d,C
print('PASS compact sector numerator cancellation order r^3 and positive denominator controls',flush=True)
u=F(1,1<<53);rel=2*u;mass=F(8,27)
raw_a=ang.read_bytes()
assert hashlib.sha256(raw_a).hexdigest()=='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
N=json.loads(raw_a)['110']; assert len(N)==110
R=json.loads(raw_r)
assert R['weight']=='r' and R['bits']==640
# The independent exact node checker MUST run once on this same SHA before this evaluator.
ns=sorted(map(int,R['orders']));nr=ns[-1];B=R['orders'][str(nr)];assert len(B)==nr==150
print('radial node table canonical SHA',hashlib.sha256(raw_r).hexdigest(),flush=True)
def cfloat(f):
 z=float(f);assert abs(F(z)-f)<=rel*abs(f)
 return z
def pfloat(f,a0):
 if not f:return 0.
 with localcontext() as c:
  c.prec=95
  z=float(Decimal(f.numerator)/Decimal(f.denominator)/Decimal(a0).sqrt())
 assert z*f>0 and (1-rel)**2<=F(z)**2*a0/f**2<=(1+rel)**2
 return z
def basis(deg,x,y,w=None):
 U=[np.ones(len(x))];V=[np.ones(len(y))]
 for _ in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
 out=np.stack([U[i]*V[deg-i]*float(comb(deg,i)) for i in range(deg+1)],axis=1)
 return out if w is None else out*w[:,None]
# Mirror old independently checked sqrt(1-u) law to sqrt(v).
# Symmetrize a positive exact r dr rule to a positive exact dr rule.
rv=np.array([x['u'] for x in B]+[x['v'] for x in B])
rw=np.array([x['v'] for x in B]+[x['u'] for x in B])
rW=np.array([x['w'] for x in B]*2)
assert len(rv)==2*nr
av=np.array([x['v'] for x in N]);aw=np.array([x['u'] for x in N]);aW=np.array([x['w'] for x in N])
for x in [rv,rw,rW,av,aw,aW]:assert min(x)>1e-9 and max(x)<1
bA=[basis(4,rv,rw)]+[basis(1,av,aw)]*3
bD=[basis(3,rv,rw)]+[basis(1,av,aw)]*3
bP=[basis(32,rv,rw,rW)]+[basis(10,av,aw,aW)]*3
def conventional(B):
 k0=int(B.flat[0]);assert k0>0
 f=[cfloat(F(v,k0*comb(B.shape[0]-1,i[0]))) for i,v in np.ndenumerate(B)]
 return k0,np.array(f).reshape(B.shape)
gamma=(8192*u)/(1-8192*u)
rho=F(6,5);eta=F(40,81)
def err(C):
 return [4*mass*C*eta**(-34)*rho**(1-2*nr)/(rho-1)]+[4*mass*C*eta**(-11)*rho**(1-2*110)/(rho-1)]*3
packet=[controls(j) for j in range(4)]
cap=F(0)
for j,p in enumerate(packet):
 C=p[3];e=sum(err(C));cap+=e+gamma*C*mass+F(1,10**100)
 print('sector eligibility',j,'C',float(C),'analytic radius',float(e),flush=True)
assert cap<F(3,1000), 'envelope gate failed; no quadrature'
print('PASS exact sector order/radius eligibility, conservative total radius',float(cap),flush=True)
def quad(j):
 P,sa,sd,C=packet[j]
 a0,a=conventional(sa);d0,d=conventional(sd)
 errs=err(C)
 for i in (3,2,1):a=appl(a,bA[i],i,np.float64);d=appl(d,bD[i],i,np.float64)
 out=np.zeros(tuple(k+1 for k in udeg),dtype=np.float64)
 for k in range(0,2*nr,4):
  ak=appl(a,bA[0][k:k+4],0,np.float64);dk=appl(d,bD[0][k:k+4],0,np.float64)
  assert np.min(ak)>1e-10 and np.max(ak)<10**10 and np.min(dk)>1e-10 and np.max(dk)<10**10
  q=np.sqrt(ak);q2=q*q
  assert np.all(q2>=ak*(1-2**-50)) and np.all(q2<=ak*(1+2**-50))
  ap=ak*ak
  dp=dk*dk;dp=dp*dp;dp=dp*dp
  z=1/((ap*q)*dp)
  for i in (3,2,1):z=appl(z,bP[i].T,i,np.float64)
  out+=appl(z,bP[0][k:k+4].T,0,np.float64)
 assert np.all(np.isfinite(out)) and np.min(out)>0
 mscale=a0**2*d0**8
 vals=np.array([pfloat(F(int(c)*mult,mscale*prod(comb(n,r) for n,r in zip(udeg,i))),a0)
                  for i,c in np.ndenumerate(P)])
 assert np.all(np.isfinite(vals)) and np.max(np.abs(vals))<10**100
 terms=vals*out.ravel()
 def pw(v):
  while len(v)>1:
   k=len(v)//2;q=v[:2*k:2]+v[1:2*k:2]
   if len(v)%2:q=np.append(q,v[-1])
   v=q
  return F(float(v[0]))
 center=pw(terms); rough_abs=pw(np.abs(terms))
 # Positivity of all moment paths; use the minimum of analytic absolute mass and
 # certified upper on the computed positive term mass, not the small signed integral.
 arithmetic=gamma*min(C*mass,rough_abs/(1-gamma)+F(1,10**100))+F(1,10**100)
 radius=sum(errs)+arithmetic
 print('sector',j,'center',str(center),'radius_float',float(radius),'interval',[float(center-radius),float(center+radius)],flush=True)
 return center-radius,center+radius
li,ui=map(sum,zip(*(quad(j) for j in range(4))))
print('DIRECTED Fprime(0)',str(li),str(ui),[float(li),float(ui)],flush=True)
assert li<ui and ui<10**15
print('PASS actual normalized signed far derivative bounded above by 1e15; sign',('positive' if li>0 else 'negative' if ui<0 else 'not settled'))
print('directed-process maxRSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
```
