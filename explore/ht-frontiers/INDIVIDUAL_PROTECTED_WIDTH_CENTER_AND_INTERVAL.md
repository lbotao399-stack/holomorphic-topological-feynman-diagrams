# Individual signed A7 sensitivity at and around the archived width

For the old held edge (6,7) alone, keeping all other widths, the source and gauge normalization fixed, independently verified exact bounds give
- at raw width 1000, derivative strictly between 0.00725392924 and 0.00725404165;
- on the full real raw-width interval [992,1008], derivative strictly greater than 0.00045.

This statement is about one integrated signed source coefficient, not the root of the gauge pencil or the response to simultaneous variation of four widths. There is no claim for all positive widths.

## Signed integral at the archived width
With all other held widths, numerical source and gauge normalization unchanged, the actual integrated normalized A7 coefficient satisfies
0.00725392924 < ∂θ A7 at θ=1000 < 0.00725404165.
This is neither the common four-width displacement nor a normalized log-scale derivative or gauge-root derivative.

The replay first authenticates six exact pointwise single-direction numerator probes against the independent pin `c74b94fe999e8a67cbbd62ea5f773b00aa3dd54aeacc544557131f312ee72e18`. The construction follows the [common-width proof](PROTECTED_SIGNED_WIDTH_GAUGE_ENTRIES.md), with only old column 14 differentiated; adjugate rank-one integers and interpolation interlocks unchanged. The summed signed polynomials T, ∂θT have active-coordinate degree at most 10 each; exact reconstruction over 11^4 integer nodes followed by 5 off-grid checks. N=2ad ∂θT−(11a′d+14ad′)T. Directed quadrature encloses the oriented 360·10^28 integral of N/(a^(13/2)d^8), whose negative is the physical derivative. Exact quadrature center is −522704738166349/72057594037927936 and radius about 5.620140340481939e−8; displayed oriented interval [−0.007254041643815211,−0.007253929241008401]. Streaming run exited 0; no baseline integration or other derivative axes run.


## Uniform interval by rank-one factorization

Set t=θ/1000, ω=1−1/t. Every determinant a,d and raw adjugate contraction (including ordinary constant cut term) is affine in θ. Each signed product T includes 11 cofactor factors and uses each old edge in exactly one factor. The unique factor incident on the protected edge j is independent of θ: for an adjugate contraction L_ji the rank-one derivative vanishes by L_ji L_jj−L_jj L_ji=0, and if it is the constant source slot the additional cut coefficient is zero at j. The inventory is explicitly checked. Normalize each of the other ten affine factors and the two determinants by t: an affine factor with archived value f_* and zero-width intercept f_0 then becomes f_*−ω f_0. Therefore A7(θ)=t^(−5/2) B(ω) exactly, including the fixed signed normalization. In particular B′(0)=1000 A7′(1000)+(5/2)A7(1000), and the already directed archived scalar bounds give −0.02146678<B′(0)<−0.021187195.

For a rigorous new bound on B″, compactify x_i=9u_i/(1−u_i). In each signed orientation each active edge is assigned its own x_i+9 compensator, absorbed into its factor using the same own-width omission identity and zero cut-current. Divide each of four marked and one constant slot by a_*; divide the other six source slots by d_*. The original ∏(x_i+9)^−1 exactly cancels with the x-to-u Jacobian and the a_*^−1/2 d_*^−1 denominator factors to leave weight ∏sqrt(1−u_i)du_i times 1/(sqrt(compact a_*)·compact d_*). No powers of 9 remain. All compensated leaf numerator values and their raw zero-width intercepts, as well as determinant/cofactor values and intercepts, are affine in each compact coordinate after multiplication by ∏(1−u_i). Their ratios therefore range between min and max vertex ratios on a rectangular box (positive denominator, convex combination with determinant weights). The determinant minima are also attained at vertices.

On each of the 7^4 boxes with common one-axis endpoints 0, 8/32, 16/32, 24/32, 28/32, 30/32, 31/32, 1, direct dyadic upper bounds on each leaf ratio and its ω-derivative supply positive jets (m0,m1,0), where m0 includes |ω|≤1/999. Use exact product jets through order two and add absolute orientation weights, taking Hafnian and constant-current recurrences before the box measure. Let α,δ be upper bounds for the relative zero-width determinant and cofactor intercepts. Majorize the denominator factors by (1−|ω|α)^−6(1−|ω|δ)^−7 and their derivatives by the same scalar times the normalized first bound 6p+7q and second half derivative bound 21p²+42pq+28q², where p=α/(1−|ω|α), q=δ/(1−|ω|δ). These are directed by positive upward dyadic arithmetic; exponents 6 and 7 also bound the original derivatives with exponents 11/2 and 7. The compact box measure uses the exact volume and dyadic uppers for all left-endpoint sqrt(1−u_i); integration is just upper interval summation. The exact output bounds |B″|/2 by 194804146249/2^20, hence |B″|<371560.

Finally A7′=t^(−7/2)[−(5/2)B(ω)+B′(ω)/t]/1000. Use archived B(0)<−2.910091538, archived |B′(0)|<0.02146678, Taylor remainder from |B″|, and |ω|≤0.018/(1000−0.018). The exact final scalar yields A7′>0.00055. This uses 32 Boolean cofactors and positive dyadic box bounds, not a new signed interpolation/integration grid.
## Preferred sharper replay: raw [992,1008]
Remove the two coarse cells [0,1/4]^4 and [31/32,1]^4 and replace them by tensor meshes [0,1,2,4,6,8]/32 and [992,1008,1016,1020,1022,1023,1024]/1024, respectively. There are exactly 4320 disjoint-interior boxes; all other boxes retained. Use |ω|≤1/49 in exactly the same affine and denominator jets. The exact positive sum M=432511993/2^20 proves |B″|≤824.9511585235595703125. Taylor and exact postprocessing with |θ−1000|≤8 give A7′>0.00045 uniformly. Separate archived input center A7 and central derivative intervals as above. The strengthened exact script and scalar postprocessor are included below. Same signed-grid source and 32 determinant/cofactor arrays as before; no new signed reconstruction or integration. Exact replay passed both stages. This supersedes the smaller interval.


## Independent replay

Use the [same pinned signed grid source](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs). Obtain `nodes.json` from the canonical compressed node block in the [common-width proof](PROTECTED_SIGNED_WIDTH_GAUGE_ENTRIES.md). Save the five blocks below under the indicated filenames.
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
set -euo pipefail
node center.cjs signed_grid.cjs probe
python -B verify_nodes.py nodes.json
node center.cjs signed_grid.cjs > individual.json
python -B directed.py nodes.json 110,110,110,110 < individual.json
node interval.cjs signed_grid.cjs > bounds.json
python -B scalar.py < bounds.json
```


### `center.cjs`

```javascript
'use strict';
const fs=require('node:fs'), crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761')throw 'bad signed source hash';
const prefix=raw.toString().split('function compactNumerator')[0];
const code=String.raw`
const g=[14],sp=4,S=11,N=S**4;
const ori=mset.filter(([u])=>u.includes(E)).map(([u,v,w,m])=>[u.filter(i=>i!==E),w,m]);
if(!ori.length)throw 'missing orientations';
const A0=Array.from({length:8},()=>Array(8).fill(0n));
for(let i=0;i<17;i++){
 if(i===E||rr.includes(i))continue;
 const t=I2.has(i)||i===16?1000n:1n;
 for(const [p,x] of scol[i])for(const [q,y] of scol[i])A0[p][q]+=t*x*y;
}
const fac=n=>{let t=1n;for(let i=2;i<=n;i++)t*=BigInt(i);return t};
const ex=(a,b)=>{const q=a/b;if(q*b!==a)throw 'non-integral division';return q};
const seen=new Uint8Array(65536), order=[];
function visit(m) {
 if(!m||seen[m])return;
 seen[m]=1;
 const b=m&-m,i=31-Math.clz32(b),r=m^b,edges=[];
 for(let w=r;w;w&=w-1){
  const c=w&-w,j=31-Math.clz32(c),u=r^c;visit(u);edges.push([j,u]);
 }
 order.push([m,i,edges]);
}
for(const o of ori)visit(o[2]);
const m0=new Array(65536),m1=new Array(65536);m0[0]=1n;m1[0]=0n;
function at(X){
 const A=A0.map(v=>v.slice());
 for(let k=0;k<4;k++)for(const [p,x] of scol[rr[k]])for(const [q,y] of scol[rr[k]])A[p][q]+=X[k]*x*y;
 const [a,adj]=adjugate(A);
 const V=scol.map(U=>scol.map(W=>U.reduce((s,[i,u])=>s+W.reduce((s,[j,v])=>s+u*adj[i][j]*v,0n),0n)));
 const a1=g.reduce((z,i)=>z+V[i][i],0n), d=V[E][E];
 const V1=V.map((row,i)=>row.map((x,j)=>ex(x*a1-g.reduce((z,k)=>z+V[i][k]*V[k][j],0n),a)));
 const d1=V1[E][E],h=V[E],h1=V1[E],c0=h.map((x,i)=>x+BigInt(flow[i])*a),c1=h1.map((x,i)=>x+BigInt(flow[i])*a1);
 for(const [m,i,edges] of order){
  let z=0n,z1=0n;const row=V[i],row1=V1[i];
  for(const [j,u] of edges) {z+=row[j]*m0[u];z1+=row1[j]*m0[u]+row[j]*m1[u];}
  m0[m]=z;m1[m]=z1;
 }
 let T=0n,T1=0n;
 for(const [u,sg,m] of ori){
  let p=1n,q=0n,p1=0n,q1=0n;
  for(const i of u){
   const p2=p*h[i], q2=q*h[i]+p*c0[i];
   q1=q1*h[i]+q*h1[i]+p1*c0[i]+p*c1[i];
   p1=p1*h[i]+p*h1[i];p=p2;q=q2;
  }
  T+=sg*q*m0[m];T1+=sg*(q1*m0[m]+q*m1[m]);
 }
 return [T,T1,a,d,a1,d1];
}
const f=[
[1,1,1,1],[30,30,30,30],[100000,100000,100000,100000],[0,0,0,1000]
],sign=n=>n===0n?0:n>0n?1:-1;
const want=['1,-1,-1','-1,1,1','-1,1,-1','1,-1,1'];
for(let i=0;i<f.length;i++) {
 const [t,u,a,d,da,dd]=at(f[i].map(BigInt));
 const v=2n*a*d*u-(11n*da*d+14n*a*dd)*t;
 if(String(sign(t))!==want[i].split(',')[0])throw ['baseline pointwise check',i];
}
const pointN=[
[6000,7,4,6000],[15,1,1000,6000],[7,300,2,6000],[1,1000,1,1],[60,7,2000,2000],[300,1000,7,300]
].map(x=>{const [T,T1,a,d,ap,dp]=at(x.map(BigInt));return String(2n*a*d*T1-(11n*ap*d+14n*a*dp)*T);});
if(digest(JSON.stringify(pointN))!=='c74b94fe999e8a67cbbd62ea5f773b00aa3dd54aeacc544557131f312ee72e18')throw 'bad individual tangent probe hash';
if(controlsOnly){console.log('PASS pointwise');return;}
const ij=(k,s)=>[Math.floor(k/s**3),Math.floor(k/s**2)%s,Math.floor(k/s)%s,k%s];
const u0=new Array(N),u1=new Array(N),v=Array.from({length:4},()=>Array(16));
const st=Date.now();
for(let i=0;i<N;i++){
 const x=ij(i,S), p=at(x.map(BigInt));
 u0[i]=p[0];u1[i]=p[1];
 if(x.every(i=>i<=1)) {
  const j=x.reduce((w,d)=>2*w+d,0);
  for(let k=0;k<4;k++)v[k][j]=p[k+2];
 }
 if(i%1000===0)console.error('tangent grid',i,(Date.now()-st)/1000);
}
for(const z of v)for(let k=0;k<4;k++)for(let i=0;i<16;i++)if(i&(1<<k))z[i]-=z[i^(1<<k)];
const Ch=(a,b)=>fac(a)/(fac(b)*fac(a-b));
const mat=Array.from({length:S},()=>Array(S).fill(0n)),den=fac(10);
let B=[1n];
for(let l=0;l<S;l++){
 for(let i=0;i<=l;i++){
  const f=(l-i)%2?-1n:1n,G=f*(den/fac(l))*Ch(l,i);
  for(let j=0;j<B.length;j++)mat[j][i]+=B[j]*G;
 }
 const c=Array(B.length+1).fill(0n);
 for(let j=0;j<B.length;j++){c[j]-=BigInt(l)*B[j];c[j+1]+=B[j];}
 B=c;
}
for(let i=0;i<S;i++)for(let p=0;p<S;p++)if(mat[i].reduce((s,x,j)=>s+x*BigInt(j)**BigInt(p),0n)!==(i===p?den:0n))throw 'interpolation matrix';
function mono(A){
 for(let k=0;k<4;k++){const stride=S**k;
  for(let i=0;i<A.length;i++)if(Math.floor(i/stride)%S===0){
   const a=Array.from({length:S},(_,j)=>A[i+j*stride]);
   for(let l=0;l<S;l++)A[i+l*stride]=ex(mat[l].reduce((z,x,j)=>z+x*a[j],0n),den);
  }
 }
 return A;
}
const T=mono(u0),T1=mono(u1);
function ev(A,x){
 const s=Math.round(A.length**.25),powers=x.map(t=>Array.from({length:s},(_,k)=>t**BigInt(k)));
 return A.reduce((z,v,i)=>z+ij(i,s).reduce((w,t,j)=>w*powers[j][t],v),0n);
}
for(const q of [[11,1,2,3],[2,11,1,4],[7,3,11,2],[8,4,5,11],[11,12,13,14]]){
 const x=q.map(BigInt),p=at(x);
 if(ev(T,x)!==p[0]||ev(T1,x)!==p[1])throw ['off-grid tangent check',q];
}
const conv=(p,s,U)=>{
 const m=s+1,R=Array(m**4).fill(0n),off=Array.from({length:16},(_,j)=>ij(j,2).reduce((z,i)=>z*m+i,0));
 for(let i=0;i<p.length;i++)if(p[i]){
  const j=ij(i,s).reduce((z,i)=>z*m+i,0);
  for(let b=0;b<16;b++)R[j+off[b]]+=p[i]*U[b];
 }
 return R;
};
const [A,D,G,H]=v;
const P=conv(conv(T1,11,A),12,D),Q=conv(conv(T,11,G),12,D),R=conv(conv(T,11,A),12,H);
const NN=P.map((p,i)=>2n*p-11n*Q[i]-14n*R[i]);
const stringify=x=>x.map(String);
console.log(JSON.stringify({kind:'protected-leading-signed-tangent',degree:12,baseDegree:10,A:stringify(A),D:stringify(D),T:stringify(T),N:stringify(NN),orientations:ori.length}));
`;
new Function('controlsOnly','digest',prefix+';{'+code+'}')(process.argv[3]==='probe',s=>crypto.createHash('sha256').update(s).digest('hex'));
```

### `directed.py`

```python
#!/usr/bin/env python3
"""Directed sign of exact protected leading coefficient tangent, grid via stdin."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb,prod,isqrt
import json,hashlib,sys,numpy as np
PIN='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
raw_nodes=Path(sys.argv[1]).read_bytes(); assert hashlib.sha256(raw_nodes).hexdigest()==PIN
ns=list(map(int,sys.argv[2].split(','))) if len(sys.argv)>2 else [110]*4
assert len(ns)==4 and all(n in (90,95,110) for n in ns)
nodes=json.loads(raw_nodes); j=json.load(sys.stdin)
assert j['kind']=='protected-leading-signed-tangent' and j['degree']==12 and j['baseDegree']==10
L=[45,39,39,29]; rho=[F(4,3),F(21,16),F(21,16),F(51,40)];ratios=[23,27,27,35]
B0=list(map(int,j['T'])); B1=list(map(int,j['N']))
A=list(map(int,j['A'])); Dd=list(map(int,j['D']))
assert len(A)==len(Dd)==16 and min(A+Dd)>0 and len(B0)==11**4 and len(B1)==13**4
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
def detgrid(data):
 co=[F(x,data[0])*prod(ell**e for ell,e in zip(L,inds(i,2))) for i,x in enumerate(data)]
 assert min(co)>=1 and max(co)<10**5
 for j,R in enumerate(ratios):
  bit=1<<(3-j)
  assert all(F(1,R)<co[i|bit]/co[i]<R for i in range(16) if not i&bit)
 return np.asarray(list(map(cfloat,co))).reshape((2,)*4)
def calc(P,deg,aexp,dexp,mult):
 # Density mult*P/(a^(aexp+1/2)*d^dexp), computed in normalized compact Bernstein basis.
 C=envelope(P,deg,aexp,dexp,mult)
 e0=[(rr+1/rr-2)/4 for rr in rho]
 eta=[(1-e*(R-1))/(1+e*(R+1)) for e,R in zip(e0,ratios)]
 assert all(0<v<1 for v in eta)
 # Use the older conservative -19 bound; aexp+dexp+1/2<=19 here.
 assert aexp+dexp<=18
 err=[F(8,3)*C*ell*216*E**(-19)*rr**(1-2*n)/(rr-1)
       for ell,E,rr,n in zip(L,eta,rho,ns)]
 ar=F(4096)*u/(1-F(4096)*u)*C*6**4+F(1,10**100)
 rad=sum(err)+ar
 print('envelope',deg,'C',float(C),'radius',float(rad), flush=True)
 assert rad<F(1,100)  # Bail out before heavy grid if these dyadic orders cannot settle requested sign.
 lin=[];wb=[]
 for n in ns:
  g=nodes[str(n)];assert len(g)==n
  x=np.asarray([r['u'] for r in g]);y=np.asarray([r['v'] for r in g]);w=np.asarray([r['w'] for r in g])
  assert min(x)>1e-7 and min(y)>1e-7 and min(w)>1e-8
  U=[np.ones(n)];V=[np.ones(n)]
  for j in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
  W=np.stack([U[i]*V[deg-i]*float(comb(deg,i))*w for i in range(deg+1)],axis=0)
  lin.append(np.stack([y,x],axis=1));wb.append(W)
 AA=detgrid(A);DD=detgrid(Dd)
 for k in (3,2,1):AA=axis(AA,lin[k],k);DD=axis(DD,lin[k],k)
 out=np.zeros((deg+1,)*4,dtype=np.float64)
 for k in range(0,ns[0],4):
  a=axis(AA,lin[0][k:k+4],0);d=axis(DD,lin[0][k:k+4],0)
  assert min(a.min(),d.min())>.999 and max(a.max(),d.max())<10**5
  v=np.sqrt(a);v2=v*v
  assert np.all(v>0) and np.all(v2>=a*(1-2**-50)) and np.all(v2<=a*(1+2**-50))
  # explicit repeated multiplies keep 4096-path operation bound straightforward.
  ap=np.ones_like(a);dp=np.ones_like(d)
  for _ in range(aexp):ap*=a
  for _ in range(dexp):dp*=d
  z=1.0/((ap*v)*dp)
  for l in (3,2,1):z=axis(z,wb[l],l)
  out+=axis(z,wb[0][:,k:k+4],0)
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
dl,du=calc(B1,12,6,8,360*10**28)
assert F('0.00725392924') < -du < -dl < F('0.00725404165')
print('PASS physical individual (6,7) derivative',float(-du),float(-dl))
```

### `verify_nodes.py`

```python
#!/usr/bin/env python3
from fractions import Fraction as F
from math import lcm
import json,hashlib,sys
b=open(sys.argv[1],'rb').read()
assert hashlib.sha256(b).hexdigest()=='d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3'
j=json.loads(b)['110']; n=110; N=1<<400; S=1<<160
polys=[]
for d in range(n+1):
 t=F((-1)**d);a=[t]
 for k in range(1,d+1):
  t*=F(-(d-k+1)*(2*d+2*k+1),2*k*k);a.append(t)
 den=lcm(*(q.denominator for q in a));c=[int(t*den) for t in a]
 polys.append((c,den,sum(i*abs(v) for i,v in enumerate(c))))
powers=[N**i for i in range(n+1)]
def val(p,z):
 c,den,_=p;d=len(c)-1;m=c[-1]
 for i in range(1,d+1):m=m*z+c[d-i]*powers[i]
 return m,den*powers[d]
def rounded(z,a,b):
 u=F(1,1<<52);assert 0<a<=b and b*(1-u)<=F(z)<=a*(1+u)
last=0
for e in j:
 l=int(e['lo']);h=int(e['hi']);q=l+1
 assert 0<=last<l<q<h<N and h-q==2
 assert val(polys[-1],l)[0]*val(polys[-1],h)[0]<0
 last=h;mn=mx=0
 for d,p in enumerate(polys[:-1]):
  v,z=val(p,q);e0=-(-(2*S*p[2])//(N*p[1]))
  f=v*S//z-e0;g=-((-v*S)//z)+e0
  mn+=(4*d+3)*(min(f*f,g*g) if f*g>0 else 0)
  mx+=(4*d+3)*max(f*f,g*g)
 wl,wh=F(2*S*S,mx),F(2*S*S,mn)
 assert wl==F(*map(int,e['wl'])) and wh==F(*map(int,e['wh']))
 rounded(e['u'],F(l,N),F(h,N));rounded(e['v'],F(N-h,N),F(N-l,N));rounded(e['w'],wl,wh)
assert len(j)==n
print('PASS exact Jacobi sqrt(1-u) n=110 nodes/weights and binary64 bounds')
```

### `interval.cjs`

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
const abs=x=>x<0n?-x:x;
const R=49n,S=1n<<48n;

const scale=S**11n;
function gridcoef(f,edges){
 const a=Array.from({length:16},(_,m)=>f(m)+1000n*f(m+16));
 const g=Array.from({length:16},(_,m)=>edges.includes(J)?0n:f(m));
 for(const arr of [a,g])for(const i of edges){
  const k=active.indexOf(i);if(k<0)continue;
  const bit=1<<k;
  if(arr.some((w,m)=>w&&(m&bit)))throw ['own',i];
  for(let m=0;m<16;m++)if(m&bit)arr[m]=arr[m^bit];
  for(let m=0;m<16;m++)if(!(m&bit))arr[m]*=9n;
 }
 const v=arr=>arr.map((w,m)=>w*9n**BigInt(m.toString(2).split('1').length-1));
 return [v(a),v(g)];
}
const ai=gridcoef(i=>aa[i],[]),di=gridcoef(i=>VV[i][E][E],[]);
const B=[]
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)B.push([i,j,'K',gridcoef(s=>VV[s][i][j],[i,j]),0]);
for(let j=0;j<16;j++)if(j!==E){B.push([j,E,'H',gridcoef(s=>VV[s][j][E],[j]),1]);B.push([j,E,'B',gridcoef(s=>BigInt(flow[j])*aa[s]+VV[s][j][E],[j]),0]);}
const coord=(i,n)=>Array.from({length:4},(_,j)=>Math.floor(i/n**j)%n);
const mf=(a,p)=>a.reduce((z,v,m)=>z+v*p[m],0n);
const root=n=>{if(n<0n)throw 'neg';if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
if(flow[J]!==0)throw 'protected cut current nonzero';
const ori=mset.filter(([src])=>src.includes(E)).map(([src,_,sg,m])=>{
 for(const i of [...active,J])if(Number(src.includes(i))+Number(Boolean(m&(1<<i)))!==1)throw ['not uniquely covered',i];
 return [src.filter(i=>i!==E),abs(BigInt(sg)),m];});
if(ori.length===0)throw 'empty signed inventory';
let Mass=[0n,0n];
const ZERO=[0n,0n,0n];
const sum=(a,b)=>a.map((v,k)=>v+b[k]);
const mul=(a,b)=>[a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[1]*b[1]+a[2]*b[0]];
const ceil=(a,b)=>(a+b-1n)/b;
function mesh(U,Q,skipLast){
const N=U.length;
const V=[];
for(let i=0;i<N**4;i++){
 const u=coord(i,N).map(i=>U[i]);
 const p=Array.from({length:16},(_,m)=>u.reduce((z,v,j)=>z*(m&(1<<j)?v:Q-v),1n));
 const a=mf(ai[0],p),d=mf(di[0],p);
 if(a<=0n||d<=0n||mf(ai[1],p)<=0n||mf(di[1],p)<=0n)throw 'nonpositive local determinant';
 V.push({a,d,ar:(mf(ai[1],p)*S+a-1n)/a,dr:(mf(di[1],p)*S+d-1n)/d,b:B.map((x,j)=>{
  const den=x[4]?d:a;
  const dc=(abs(mf(x[3][1],p))*S+den-1n)/den;
  return [(abs(mf(x[3][0],p))*S+den-1n)/den+(dc+R-1n)/R,dc,0n];
 })});
}
for(let ib=0;ib<(N-1)**4;ib++){
 const x=coord(ib,N-1);
 if(skipLast&&(x.every(t=>t===N-2)||x.every(t=>t===0)))continue;
 const v=Array.from({length:16},(_,m)=>V[x.reduce((z,t,k)=>z+N**k*(t+((m>>k)&1)),0)]);
 const a=v.reduce((z,v)=>v.a<z?v.a:z,v[0].a),d=v.reduce((z,v)=>v.d<z?v.d:z,v[0].d);
 const H=[],Cc=[],K=Array.from({length:16},()=>Array(16));
 for(let j=0;j<B.length;j++){
  const [i,k,t]=B[j],X=ZERO.map((z,d)=>v.reduce((z,v)=>v.b[j][d]>z?v.b[j][d]:z,0n));
  if(t==='K')K[i][k]=K[k][i]=X;else if(t==='H')H[i]=X;else Cc[i]=X;
 }
 const memo=new Map([[0,[1n,0n,0n]]]);
 function Hf(m){
  if(memo.has(m))return memo.get(m);
  const b=m&-m,i=31-Math.clz32(b),r=m^b;let z=ZERO;
  for(let t=r;t;t&=t-1){const c=t&-t;z=sum(z,mul(K[i][31-Math.clz32(c)],Hf(r^c)));}
  memo.set(m,z);return z;
 }
 let T=ZERO;
 for(const [src,sg,m] of ori){
  let p=[1n,0n,0n],q=ZERO;
  for(const i of src){q=sum(mul(q,H[i]),mul(p,Cc[i]));p=mul(p,H[i]);}
  T=sum(T,mul(Hf(m),q).map(v=>sg*v));
 }
 // bound a and d, their stored entries are scaled by Q^4; exact box Vol and sqrt weight by dyadics.
 const wt=x.reduce((p,j)=>p*(U[j+1]-U[j])*(root((Q-U[j])*Q*S*S)+1n),1n);
 const ar=v.reduce((z,v)=>z>v.ar?z:v.ar,0n),dr=v.reduce((z,v)=>z>v.dr?z:v.dr,0n);
 const A=R*S-ar,D=R*S-dr;if(A<=0n||D<=0n)throw 'complex lower';
 const ap=ceil(S*R*ar,A),dp=ceil(S*R*dr,D);
 const d1=6n*ap+7n*dp,d2=21n*ap*ap+42n*ap*dp+28n*dp*dp;
 const y=T[2]*S*S+T[1]*S*d1+T[0]*d2;
 const num=y*wt*Q**6n*720n*10n**28n*(R*S)**13n;
 const den=scale*root(a)*d*Q**8n*S**6n*A**6n*D**7n;
 Mass[0]+=ceil(num<<20n,den);Mass[1]++;
}
}
mesh([0n,8n,16n,24n,28n,30n,31n,32n],32n,true);
const first=Mass[0];
mesh([0n,1n,2n,4n,6n,8n],32n,false);
mesh([992n,1008n,1016n,1020n,1022n,1023n,1024n],1024n,false);
console.log(JSON.stringify({M:Mass.map(String),R:String(R),first:String(first)}));`;
const F=new Function('Ls_input',src.toString().split('function compactNumerator')[0]+';{'+code+'}');
F([3,2,2,2]);
```

### `scalar.py`

```python
#!/usr/bin/env python3
from fractions import Fraction as F
import json,sys
j=json.load(sys.stdin)
m,n=map(int,j['M'])
assert n==4320 and j['R']=='49'
D=2*F(m,1<<20)
dr=F(8);t0=1-dr/1000;t1=1+dr/1000
q=dr/(1000-dr);assert q<=1/F(49)
al,ah=F('-2.910158408'),F('-2.910091538')
dl,dh=F('0.00725392924'),F('0.00725404165')
b1lo,b1hi=1000*dl+F(5,2)*al,1000*dh+F(5,2)*ah
assert b1lo==F('-0.02146678') and b1hi==F('-0.021187195')
B0=-ah;B1=-b1lo
v=F(5,2)*(B0-B1*q-D*q*q/2)-(B1+D*q)/t0
assert v/(1000*t1**4)>F('0.00045')
print('PASS A7 raw tangent >0.00045 for |theta-1000|≤8', 'B-second upper', float(D))
```
