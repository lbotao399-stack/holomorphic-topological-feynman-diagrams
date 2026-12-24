# Signed A7 stays negative as the held (6,7) width runs from 2000 to 3000

Keep the other held widths, source and gauge normalization fixed, as in [the separate archived-width derivative calculation](INDIVIDUAL_PROTECTED_WIDTH_CENTER_AND_INTERVAL.md). The actual signed integrated coefficient satisfies `A7 < −0.0248` throughout the closed raw width interval `[2000,3000]`. This is a bound on the value of one coefficient; it is not a statement about its derivative, a gauge eigenvalue, or arbitrary other held widths.

Both signed anchors and the curvature bound have independent directed checks. At raw 2000 the signed value lies in `(−0.516595900072,−0.516063613842)`; at raw 3000 it lies in `(−0.187867355147,−0.187329131044)`. Set `t=θ/1000`, `ω=1−1/t`, and `A7(θ)=t^(−5/2)B(ω)`. The exact one-sided box check gives `|B″|≤2·339098998/2^20` on `[1/2,2/3]`. The signed anchors imply `B(1/2)<−2.918`, `B(2/3)<−2.920`. Thus a secant plus the Dirichlet Green bound is at most `−2.918+|B″|·(1/6)^2/8`. This is negative; since `t≤3`, dividing it by `3³` gives a valid uniform upper bound strictly below `−0.0248`.

## Reduction before reconstructing the signed numerator

The signed raw numerator is denoted `T`; `a=a_0+θ a_1` is the deletion determinant. In covariance units the rank-one polynomial has a factor `1−λβ`, and the quotient has degree at most six, as follows.

Fix any real positive values of the four active widths. Let C denote original cycle incidence, G=C^T A_center^(−1)C, g=G_{·j} for j=(6,7), and λ=G_jj>0. The Sherman–Morrison parameter β=(θ−1000)/(1+λ(θ−1000)) gives covariance G(β)=G−βgg^T. Define the fully signed numerator using G(β) in place of each cofactor divided by its determinant. Its signed orientation sum equals the coefficient of the constant-slot marker s in the formal Gaussian expectation of the determinant of the 16×16 stacked row blocks:
* top block has column C_i times h_i(β)+s[c_i+h_i(β)] for i≠e and column C_e at e,
* bottom block has column C_i times η_i+ζg_i for i≠e and zero at e;
* h_i(β)=G_ie−βg_i g_e, η is a centered Gaussian with covariance G, and the formal independent ζ has variance −β. Wick expansion is polynomial, so no probability law with negative variance is asserted.

Laplace expansion by the top eight rows gives exactly the signed incidence-minor product and the Hafnian for the four marked covariance slots. In a raw coefficient β^p ζ^k of the determinant after selecting perturbation rows, every perturbed row belongs to the common row span of C diag(g_i with e entry replaced by zero), rank at most 8. Thus p+k≤8. Also p≤7 since replacing all eight top rows zeros the e column in both blocks. Wick averaging retains k=2q and contributes β^q, giving maximal β degree p+q≤7. The protected edge belongs to exactly one slot in every signed term and has c_j=0; the covariance factors incident on j satisfy G_ij(β)=(1−λβ)G_ij. Accordingly the factor 1−λβ divides every term, and removing it leaves degree at most 6. There is no assertion that the whole integrated period is polynomial in β: λ varies with the active widths. Denominator factors, which are not part of this numerator claim, remain separate.


Write `z=θ−1000`, `a_*=a(1000)`, and `β=z/(1+λz)`. Every raw term has eleven cofactor factors, so if `P_6` is the quotient just obtained, then `T=a_*^11(1+λz)^10 P_6(z/(1+λz))`. Therefore `U=T/a⁴` is polynomial of degree at most six in `θ` over the fraction field of the active width polynomials. An exact gcd of the 32 determinant cofactors gives `gcd(a_0,a_1)=1`, so Gauss's lemma gives `U∈ℤ[x,θ]`. The original active degrees are at most ten, and each active degree of `a` is one. Hence each active degree of `U` is at most six. The physical denominator reduces to `a^(3/2)d^7`. The signed 3000 anchor accordingly uses `7^4` exact integer evaluations, repeated exact divisions by `a^4`, and additional off-grid checks. This algebraic reduction never assumes that the integrated period is polynomial.

## Replay

Use the exact pinned `signed_grid.cjs` and the canonical order-110 `nodes.json` from [the existing signed-width certificate](INDIVIDUAL_PROTECTED_WIDTH_CENTER_AND_INTERVAL.md). Save the eight scripts below under their displayed filenames, then run:

```sh
set -euo pipefail
node project2000.cjs signed_grid.cjs | python -I -B verify2000.py nodes.json
node project3000.cjs signed_grid.cjs | python -I -B verify3000.py nodes.json
node curvature.cjs signed_grid.cjs | python -I -B bridge.py
node det_cofactors.cjs signed_grid.cjs | python -I -B gcd_check.py
```

The 2000 and 3000 signed payload hashes are respectively `af240f695d30109fb18609a74579e07e4303f96251cd574648e6c36f82b39941` and `68a846a1cee673e1bb921ffb3ed5a5963ce14f0d1958eec356d0499f4480aef7`. The 3000 directed rational error is below `0.000269113`. Keep the exact (C≤120000) envelope gate in the driver. The previously attempted smaller gate did not pass and produced no signed integral.

## `project2000.cjs`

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
 const t=i===14?2000n:(I2.has(i)||i===16?1000n:1n);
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
const m0=new Array(65536);m0[0]=1n;
function at(X){
 const A=A0.map(v=>v.slice());
 for(let k=0;k<4;k++)for(const [p,x] of scol[rr[k]])for(const [q,y] of scol[rr[k]])A[p][q]+=X[k]*x*y;
 const [a,adj]=adjugate(A);
 const V=scol.map(U=>scol.map(W=>U.reduce((s,[i,u])=>s+W.reduce((s,[j,v])=>s+u*adj[i][j]*v,0n),0n)));
 const d=V[E][E],h=V[E],c0=h.map((x,i)=>x+BigInt(flow[i])*a);
 if(a<=0n||d<=0n)throw 'nonpositive Gram denominator';
 for(const [m,i,es] of order){
  let z=0n;const row=V[i];
  for(const [j,u] of es)z+=row[j]*m0[u];
  m0[m]=z;
 }
 let T=0n;
 for(const [u,sg,m] of ori){
  let p=1n,q=0n;
  for(const i of u){q=q*h[i]+p*c0[i];p*=h[i];}
  T+=sg*q*m0[m];
 }
 return [T,a,d];
}
if(controlsOnly){
 console.log(JSON.stringify([[0,0,0,0],[1,1,1,1],[15,3,7,100],[100,100,100,100]].map(x=>at(x.map(BigInt)).map(String))));
 return;
}
const ij=(k,s)=>[Math.floor(k/s**3),Math.floor(k/s**2)%s,Math.floor(k/s)%s,k%s];
const u0=new Array(N),v=Array.from({length:2},()=>Array(16));
const st=Date.now();
for(let i=0;i<N;i++){
 const x=ij(i,S), p=at(x.map(BigInt));
 u0[i]=p[0];
 if(x.every(i=>i<=1)) {
  const j=x.reduce((w,d)=>2*w+d,0);
  for(let k=0;k<2;k++)v[k][j]=p[k+1];
 }
 if(i%1000===0)console.error('theta2000 baseline grid',i,(Date.now()-st)/1000);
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
const T=mono(u0);
function ev(A,x){
 const s=Math.round(A.length**.25),powers=x.map(t=>Array.from({length:s},(_,k)=>t**BigInt(k)));
 return A.reduce((z,v,i)=>z+ij(i,s).reduce((w,t,j)=>w*powers[j][t],v),0n);
}
for(const q of [[11,1,2,3],[2,11,1,4],[7,3,11,2],[8,4,5,11],[11,12,13,14]]){
 const x=q.map(BigInt),p=at(x);
 if(ev(T,x)!==p[0]||ev(v[0],x)!==p[1]||ev(v[1],x)!==p[2])throw ['off-grid baseline check',q];
}
const [A,D]=v;
const stringify=x=>x.map(String);
console.log(JSON.stringify({kind:'exact-A7-theta2000',degree:10,A:stringify(A),D:stringify(D),T:stringify(T),orientations:ori.length}));
`;
new Function('controlsOnly',prefix+';{'+code+'}')(process.argv[3]==='probe');
```

## `verify2000.py`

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
nodes=json.loads(raw_nodes); payload=sys.stdin.buffer.read(); j=json.loads(payload)
assert hashlib.sha256(payload).hexdigest()=='af240f695d30109fb18609a74579e07e4303f96251cd574648e6c36f82b39941'
print('width2000 signed exact projection SHA256',hashlib.sha256(payload).hexdigest(),flush=True)
assert j['kind']=='exact-A7-theta2000' and j['degree']==10
L=[63,55,55,41]; rho=[F(33,25),F(259,200),F(259,200),F(5,4)];ra=[32,37,37,48];rd=[32,37,37,49]
B0=list(map(int,j['T']))
A=list(map(int,j['A'])); Dd=list(map(int,j['D']))
assert len(A)==len(Dd)==16 and min(A+Dd)>0 and len(B0)==11**4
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
 print("exact C gate C<=100000",C<=100000,"display",float(C),flush=True)
 assert C<=100000, "signed exact envelope C exceeded intended gate; no quadrature"
 e0=[(rr+1/rr-2)/4 for rr in rho]
 def eta(R):return [(1-e*(r-1))/(1+e*(r+1)) for e,r in zip(e0,R)]
 ea,ed=eta(ra),eta(rd); assert all(0<v<1 for v in ea+ed)
 # The coefficientwise compensated numerator envelope uses positive Bernstein evaluations.
 # Only the denominator's actual 11/2 and 7 powers incur ellipse-to-real comparison losses;
 # round 11/2 upwards to 6. No other factors change from the previous proof.
 assert (deg,aexp,dexp)==(10,5,7)
 err=[F(8,3)*C*ell*216*E**(-6)*J**(-7)*rr**(1-2*n)/(rr-1)
       for ell,E,J,rr,n in zip(L,ea,ed,rho,ns)]
 ar=F(4096)*u/(1-F(4096)*u)*C*6**4+F(1,10**100)
 rad=sum(err)+ar
 print('envelope',deg,'C',float(C),'radius',float(rad), flush=True)
 assert rad*8<F(1,50), "planned normalized radius gate failed; no quadrature"  # Bail out before heavy grid if these dyadic orders cannot settle requested sign.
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
dl,du=calc(B0,10,5,7,720*10**28)
assert dl>0
print('physical A7 at 2000',float(-du),float(-dl))
# B(1/2) negative, exact squared rescaling.
assert dl**2 * F(2)**5> F('2.85')**2
print('PASS B(1/2) < -2.85')
```

## `project3000.cjs`

```javascript
'use strict';
const fs=require('node:fs'), crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761')throw 'bad signed source hash';
const prefix=raw.toString().split('function compactNumerator')[0];
const code=String.raw`
const S=7,N=S**4;
const ori=mset.filter(([u])=>u.includes(E)).map(([u,v,w,m])=>[u.filter(i=>i!==E),w,m]);
if(!ori.length)throw 'missing orientations';
const A0=Array.from({length:8},()=>Array(8).fill(0n));
for(let i=0;i<17;i++){
 if(i===E||rr.includes(i))continue;
 const t=i===14?theta:(I2.has(i)||i===16?1000n:1n);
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
const m0=new Array(65536);m0[0]=1n;
function at(X){
 const A=A0.map(v=>v.slice());
 for(let k=0;k<4;k++)for(const [p,x] of scol[rr[k]])for(const [q,y] of scol[rr[k]])A[p][q]+=X[k]*x*y;
 const [a,adj]=adjugate(A);
 const V=scol.map(U=>scol.map(W=>U.reduce((s,[i,u])=>s+W.reduce((s,[j,v])=>s+u*adj[i][j]*v,0n),0n)));
 const d=V[E][E],h=V[E],c0=h.map((x,i)=>x+BigInt(flow[i])*a);
 if(a<=0n||d<=0n)throw 'nonpositive Gram denominator';
 for(const [m,i,es] of order){
  let z=0n;const row=V[i];
  for(const [j,u] of es)z+=row[j]*m0[u];
  m0[m]=z;
 }
 let T=0n;
 for(const [u,sg,m] of ori){
  let p=1n,q=0n;
  for(const i of u){q=q*h[i]+p*c0[i];p*=h[i];}
  T+=sg*q*m0[m];
 }
 return [ex(T,a**4n),a,d];
}
if(controlsOnly){
 const X=[[11,1,2,3],[2,17,1,4],[7,3,23,2],[8,4,5,31],[11,12,13,14],[23,4,7,19]];
 console.log(JSON.stringify({theta:String(theta),samples:X.map(x=>[x,at(x.map(BigInt)).map(String)])}));
 return;
}
const ij=(k,s)=>[Math.floor(k/s**3),Math.floor(k/s**2)%s,Math.floor(k/s)%s,k%s];
const u0=new Array(N),v=Array.from({length:2},()=>Array(16));
const st=Date.now();
for(let i=0;i<N;i++){
 const x=ij(i,S), p=at(x.map(BigInt));
 u0[i]=p[0];
 if(x.every(i=>i<=1)) {
  const j=x.reduce((w,d)=>2*w+d,0);
  for(let k=0;k<2;k++)v[k][j]=p[k+1];
 }
 if(i%1000===0)console.error('theta3000 reduced baseline grid',i,(Date.now()-st)/1000);
}
for(const z of v)for(let k=0;k<4;k++)for(let i=0;i<16;i++)if(i&(1<<k))z[i]-=z[i^(1<<k)];
const Ch=(a,b)=>fac(a)/(fac(b)*fac(a-b));
const mat=Array.from({length:S},()=>Array(S).fill(0n)),den=fac(6);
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
const T=mono(u0);
function ev(A,x){
 const s=Math.round(A.length**.25),powers=x.map(t=>Array.from({length:s},(_,k)=>t**BigInt(k)));
 return A.reduce((z,v,i)=>z+ij(i,s).reduce((w,t,j)=>w*powers[j][t],v),0n);
}
for(const q of [[11,1,2,3],[2,11,1,4],[7,3,11,2],[8,4,5,11],[11,12,13,14]]){
 const x=q.map(BigInt),p=at(x);
 if(ev(T,x)!==p[0]||ev(v[0],x)!==p[1]||ev(v[1],x)!==p[2])throw ['off-grid baseline check',q];
}
const [A,D]=v;
const stringify=x=>x.map(String);
console.log(JSON.stringify({kind:'exact-reduced-A7-theta3000',degree:6,theta:String(theta),A:stringify(A),D:stringify(D),T:stringify(T),orientations:ori.length}));
`;
const probe=process.argv[3]==='probe';
const theta=probe?1000n:3000n;
new Function('controlsOnly','theta',prefix+';{'+code+'}')(probe,theta);
```

## `verify3000.py`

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
nodes=json.loads(raw_nodes); payload=sys.stdin.buffer.read(); j=json.loads(payload)
assert hashlib.sha256(payload).hexdigest()=='68a846a1cee673e1bb921ffb3ed5a5963ce14f0d1958eec356d0499f4480aef7'
print('width3000 signed exact projection SHA256',hashlib.sha256(payload).hexdigest(),flush=True)
assert j['kind']=='exact-reduced-A7-theta3000' and j['degree']==6 and j['theta']=='3000'
L=[76,67,67,51];rho=[F(261,200),F(257,200),F(257,200),F(31,25)];ra=[39,45,45,60];rd=[40,45,45,60]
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
 print("exact C gate C<=120000",C<=120000,"display",float(C),flush=True)
 assert C<=120000, "signed exact envelope C exceeded intended gate; no quadrature"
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
 assert rad*27<F(1,50), "planned normalized radius gate failed; no quadrature"  # Bail out before heavy grid if these dyadic orders cannot settle requested sign.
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
dl,du=calc(B0,6,1,7,720*10**28)
assert dl>0
print('physical A7 at 3000',float(-du),float(-dl))
# B(2/3) negative, exact squared rescaling.
assert dl**2 * F(3)**5> F('2.85')**2
print('PASS B(2/3) < -2.85')
```

## `curvature.cjs`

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
const R=3n,W=2n,S=1n<<48n;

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
  const F0=mf(x[3][0],p),F1=mf(x[3][1],p);
  const dc=(abs(F1)*S+den-1n)/den;
  const v1=abs(6n*F0-3n*F1),v2=abs(6n*F0-4n*F1);
  return [((v1>v2?v1:v2)*S+6n*den-1n)/(6n*den),dc,0n];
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
 const wt=x.reduce((p,j)=>p*((Q-U[j])*(root((Q-U[j])*Q*S*S)+1n)-(Q-U[j+1])*root((Q-U[j+1])*Q*S*S)),1n);
 const ar=v.reduce((z,v)=>z>v.ar?z:v.ar,0n),dr=v.reduce((z,v)=>z>v.dr?z:v.dr,0n);
 const A=R*S-W*ar,D=R*S-W*dr;if(A<=0n||D<=0n)throw 'complex lower';
 const ap=ceil(S*R*ar,A),dp=ceil(S*R*dr,D);
 const d1=6n*ap+7n*dp,d2=21n*ap*ap+42n*ap*dp+28n*dp*dp;
 const y=T[2]*S*S+T[1]*S*d1+T[0]*d2;
 const num=16n*y*wt*Q**6n*720n*10n**28n*(R*S)**13n;
 const den=81n*scale*root(a)*d*Q**8n*S**6n*A**6n*D**7n;
 Mass[0]+=ceil(num<<20n,den);Mass[1]++;
}
}
mesh([0n,8n,16n,24n,28n,30n,31n,32n],32n,true);
const first=Mass[0];
mesh([0n,1n,2n,4n,6n,8n],32n,false);
mesh([992n,1008n,1016n,1020n,1022n,1023n,1024n],1024n,false);
console.log(JSON.stringify({M:Mass.map(String),R:String(R),W:String(W),first:String(first)}));`;
const F=new Function('Ls_input',src.toString().split('function compactNumerator')[0]+';{'+code+'}');
F([3,2,2,2]);
```

## `bridge.py`

```python
from fractions import Fraction as F
import json,sys
j=json.load(sys.stdin);m,n=map(int,j['M'])
assert j['R']=='3' and j['W']=='2' and n==4320
D=2*F(m,1<<20)
lo,hi=F('-2.91735'),F('-2.918')
curvleft=2*F(313282244,1<<20)
p=(hi-lo)*6+curvleft/12
assert p>0
def extrap(theta):
 t=F(theta,1000);h=F(1,2)-1/t
 assert 0<=h<=1/F(6)
 return (hi+h*p+D*h*h/2)/t**3
def bridge(theta,anchor):
 t=F(theta,1000);h=F(1,2)-1/t
 assert 0<=h<=1/F(6)
 return (max(hi,F(anchor))+D*h*h/8)/t**3

assert extrap(2146)<F('-.085')<=extrap(2147)
assert extrap(2199)<0<=extrap(2200)
assert bridge(3000,'-2.85')<F('-.0223')
assert bridge(2650,'-2.85')<F('-.085')
assert all(0<=F(1,2)-1/F(th,1000)<=F(1,6) for th in (2146,2199,2650,3000))
print('PASS actual A7<-.085 through raw 2146; actual A7<0 through 2199')
# Computed directed center at θ3000; exact C<=120000 order guard
# bounds raw radius by 0.00754/27, a slightly looser rational.
A=F(6758939021598755,36028797018963968)
radius=F('0.00754')/27
assert A-radius>0 and (A-radius)**2*3**5>F('2.920')**2
assert (A+radius)**2*3**5<F('2.93')**2
assert bridge(3000,'-2.920')<F('-.0248')
print('PASS verified θ3000 A7<-.0248 throughout [2000,3000]; old -.0223 threshold remains valid')
print('PASS alternative anchor θ2650 under same normalization preserves -.085 margin')
```

## `det_cofactors.cjs`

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

## `gcd_check.py`

```python
import json,sys
import sympy as S
from functools import reduce
from math import gcd
j=json.load(sys.stdin)
c=list(map(int,j['a']))
x=S.symbols('x0:4')
def P(i):
 return sum(c[k+16*i]*S.prod(v for b,v in enumerate(x) if (k>>b)&1) for k in range(16))
a0,a1=P(0),P(1)
g=S.polys.polytools.gcd(S.Poly(a0,*x,domain='ZZ'),S.Poly(a1,*x,domain='ZZ'))
assert g.as_expr()==1 and reduce(gcd,c)==1
assert all(S.degree(a0+a1*S.Symbol('theta'),v)==1 for v in x)
print("PASS primitive integer determinant as polynomial in θ; gcd(a0,a1)=1 over Z[x]; all 4 active degrees equal 1")
```

