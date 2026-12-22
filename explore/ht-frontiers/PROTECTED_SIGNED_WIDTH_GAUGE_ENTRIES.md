# Signed width sensitivity of both limiting physical gauge entries

The archived source, all other held widths, the projective gauge width and midpoint charges are fixed. One real parameter adds equally in raw units to the four held widths (1,9), (4,7), (6,7), and (8,9). Under this simultaneous perturbation, the first and second limiting physical gauge thresholds both increase. The thresholds are the reciprocals of the upper and lower positive roots of the limiting physical source polynomial, respectively. These are not individual-edge derivative claims and do not rely on pointwise sign of the signed integral.

The exact directed first derivative interval is ((5.80236,7.64567)\times10^{-5}); the independent second-entry interval is ((0.1957288,0.2490380)). The first interval is written outward to the displayed precision. The simultaneous upper positive-root coordinate decreases under the same perturbation. A separate exact scalar remainder comparison gives sufficient finite counts of (1.2\times10^{21}) for the first and (2\times10^{20}) for the second. These are conservative sufficient conditions on integer counts, not observed onsets or least cutoffs.

The normalized exact coefficient data come from 104,976 signed integer controls, with every shard endpoint checked directly again, exact off-grid evaluations for each interpolated coefficient, and six directed physical integrations. The six derivative intervals (each interval closed) are recorded below as rational bounds. Independently subdividing the root bracket into 64 and performing rational interval evaluation of the same signed polynomial also proves strict positivity of the first derivative.

```text
signed limiting coefficient derivative 0 1642949/10000000000000 205387/1250000000000
signed limiting coefficient derivative 1 -149634409/5000000000000 -298754497/10000000000000
signed limiting coefficient derivative 2 -17939958981/10000000000000 -17939261461/10000000000000
signed limiting coefficient derivative 3 -32552586093/5000000000000 -4069015759/625000000000
signed limiting coefficient derivative 4 -70883141177/10000000000000 -17719864663/2500000000000
signed limiting coefficient derivative 5 1550891013/5000000000000 621465471/2000000000000
```

## Signed limiting coefficient construction

Let τ add equally in raw units to widths (1,9),(4,7),(6,7),(8,9) only. Keep other held widths, projective gauge width, old fixed numerical source and midpoint charges unchanged. Let R(z,τ)=P_{t=0}(z,τ) be the normalized limiting unheated polynomial, and R_τ its actual derivative from signed finite-width integrals. Formal t=0 is the physical infinite-count limit (not a new graph). The physical limiting first gauge entry is g_first=1/z_hi, where z_hi is the simple upper positive R root; the existing exact bracket is contained in [3.63,3.87] and the root has R′<0.

In signed compact s-coordinate, t=0 forces n=l+k−1 (k source, 2l mixed slots). The only surviving return options are f=0 return unmarked and carrying Λ, leaving k−1 ordinary Λ currents; f=1 return mixed, leaving k ordinary Λ currents. All remaining current factors are c_i+H_i/a, all marked old covariances are L_ij/a, all ordinary mixed factors H_i/a, and ordinary Λ factor H_i/d after s and sign extraction. Both cases share sign (−1)^(l+k−1), from removed new-new negative factors and ordinary mixed and current minus signs. Beta multiplier is 2^l(l+k−1)!. There is no other n at t=0. Fix k. The old numerator B_[l,k] sums, with pinned old exterior orientation sign, the appropriate source coefficient of ∏over unmarked ordinary (c_i a+H_i+vH_i) times marked Hafnian with 2l−f unpaired ordinary choices each weighted H_i. Return e is removed from S if unmarked and removed from marked polynomial if mixed. A011 contraction abbreviations a=det A0,d=C_e^T adj(A0)C_e,L_ij=C_i^T adj(A0)C_j,H_i=L_ie. Then raw oriented k coefficient density is U_k/(a^(25/2−k)d^7), with
 U_k = sum_l (−1)^(l+k−1) 2^l(l+k−1)! d^(7−k−l) B_[l,k].
The normalizing global factor taking this oriented answer to R is −10^28, consistently with independently checked actual A6 and A7. No separate count or source interpolation in this proof.

Cache signed factors by bitmask: graded marked M recursion either makes selected slot i mixed with factor H_i, or pairs it with j using L_ij; graded current polynomial recursively multiplies (c_i a+H_i)+vH_i. Dual integers propagate ∂τ of all factors at each old active sample. This reproduces the independent exact A6/T6 and tangent at (1,1,1,1), with Beta ratio 120; reproduces A7 analog with 720. U_k individually has old active degree≤17−k by 18−k factors, of which one lacks own active width. True signed derivative numerator
 N_k = 2ad·∂τ U_k − ((25−2k)(∂τa)d+14a(∂τd))U_k
has degree≤19−k; physical derivative k coefficient is −(10^28/2)∫N_k/(a^(27/2−k)d^8). Each active old compact change leaves sqrt(1−u) Jacobi weight. Only k=0…5 are needed because directed A6′,A7′ already available. One max 18^4 exact shared old-width grid, k-specific subset sizes (18−k)^4, active high-index rows truncate source powers, exact independent five off-grid checks per k. Directed envelope and arithmetic follow prior signed tangent replay but use η^(−max(19,aexp+dexp+1)) to respect increased denominator powers.

Root-conditioned polynomial D(z)=A7 R_τ(z)−A7′R(z) is degree six (symbolic exact cancellation of z^7). At true upper root,
 ∂τ z_hi = −D(z_hi)/(A7 R′(z_hi)),
 ∂τ g_first = D(z_hi)/(z_hi² A7 R′(z_hi)).
The denominator factor A7 R′ is positive. Rational interval products for each low coefficient in D use derivative receipts plus independent coefficient boxes, not numerical sampling. Use lower and upper polynomials because z>0; exact degree-six Bernstein coefficients over rational [3.63,3.87] give enclosure. Exact Bernstein R′ sign and denominator extrema give true gauge response interval. If strict D>0, high-gauge limiting scaled upper source z_hi−y falls under τ (uniform y in [0,2]) and limiting physical first-onset gauge increases. By joint simple-root analyticity and compactness, the signs also hold at all sufficiently large physical integer r and on that high-gauge half-ray, without an explicit count cutoff. No threshold response inferred for arbitrary counts or per-edge directions.


## Exact replay

Use [the pinned signed source](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs) as `signed_grid.cjs`. Its SHA-256 is `f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761`. Save the blocks under their displayed filenames, with one trailing newline. Decode the embedded bank exactly as shown. No search, network fetch other than the fixed source, or sampling is used by the replay.

```sh
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base64 -d nodes.b64 | gzip -dc > nodes.json
mkdir -p shards
for ((a=0; a<104976; a+=1024)); do
  b=$((a+1024)); if ((b>104976)); then b=104976; fi
  path="shards/$a-$b.json.gz"
  if [ ! -e "$path" ]; then
    node grid.cjs signed_grid.cjs shard "$a" "$b" | gzip -n -1 > "$path.partial"
    gzip -t "$path.partial"; mv "$path.partial" "$path"
  fi
done
node grid.cjs signed_grid.cjs assemble shards/*.json.gz |
  python -B directed.py nodes.json 110,110,110,110 axis.json > threshold.log
python -B post.py axis.json < threshold.log
```

For the local limiting first-entry sign, the rational postprocessor can also use the six directed interval lines above directly as stdin. The full replay authenticates their origin. The finite count comparison uses the matched per-row derivative caps and moment bounds from the same protected family, not their limiting values alone.

The compressed node bank decodes to JSON SHA-256 `d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3`; the archived rational axis JSON has SHA-256 `9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04`.

## `grid.cjs`

```javascript
'use strict';
const fs=require('node:fs'), crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761')throw 'bad signed source hash';
const prefix=raw.toString().split('function compactNumerator')[0];
const code=String.raw`
const g=[6,10,14,15],S=18,N=S**4,resK=5;
const ori=mset.map(([u,v,w,m])=>[u.filter(i=>i!==E).reduce((m,i)=>m+(1<<i),0),w,m&(65535^(1<<E)),u.includes(E)?0:1]);
const fac=n=>{let t=1n;for(let i=2;i<=n;i++)t*=BigInt(i);return t};
const Ch=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const weight=Array.from({length:8},(_,k)=>Array.from({length:5},(_,l)=>{
 const n=l+k-1;
 return n<0||n>6?0n:(n%2?-1n:1n)*(2n**BigInt(l))*fac(n);
}));
const A0=Array.from({length:8},()=>Array(8).fill(0n));
for(let i=0;i<17;i++){
 if(i===E||rr.includes(i))continue;
 const t=I2.has(i)||i===16?1000n:1n;
 for(const [p,x] of scol[i])for(const [q,y] of scol[i])A0[p][q]+=t*x*y;
}
const ex=(a,b)=>{const q=a/b;if(q*b!==a)throw 'non-integral division';return q};
function at(X,maxK=5){
 const A=A0.map(v=>v.slice());
 for(let k=0;k<4;k++)for(const [p,x] of scol[rr[k]])for(const [q,y] of scol[rr[k]])A[p][q]+=X[k]*x*y;
 const [a,adj]=adjugate(A);
 const V=scol.map(U=>scol.map(W=>U.reduce((s,[i,u])=>s+W.reduce((s,[j,v])=>s+u*adj[i][j]*v,0n),0n)));
 const a1=g.reduce((z,i)=>z+V[i][i],0n), d=V[E][E];
 const V1=V.map((row,i)=>row.map((x,j)=>ex(x*a1-g.reduce((z,k)=>z+V[i][k]*V[k][j],0n),a)));
 const d1=V1[E][E],h=V[E],h1=V1[E],c0=h.map((x,i)=>x+BigInt(flow[i])*a),c1=h1.map((x,i)=>x+BigInt(flow[i])*a1);
 const hv=new Array(65536),cv=new Array(65536);
 hv[0]=[[1n],[0n]];cv[0]=hv[0];
 function H(m) {
  if(hv[m])return hv[m];
  const b=m&-m,i=31-Math.clz32(b),r=m^b;
  const [p,p1]=H(r),z=Array(p.length+1).fill(0n),z1=z.slice();
  for(let k=0;k<p.length;k++){z[k+1]=p[k]*h[i];z1[k+1]=p1[k]*h[i]+p[k]*h1[i];}
  for(let w=r; w; w&=w-1){
   const c=w&-w,j=31-Math.clz32(c),u=r^c,[v,v1]=H(u);
   const q=V[i][j],q1=V1[i][j];
   for(let k=0;k<v.length;k += 2){
    const t=k+(v.length-1)%2;
    z[t]+=q*v[t];z1[t]+=q1*v[t]+q*v1[t];
   }
  }
  return hv[m]=[z,z1];
 }
 function C(m) {
  if(cv[m])return cv[m];
  const b=m&-m,i=31-Math.clz32(b),[p,p1]=C(m^b),len=Math.min(p.length+1,maxK+1);
  const z=Array(len).fill(0n),z1=z.slice();
  for(let k=0;k<len;k++){
   if(k<p.length){z[k]=p[k]*c0[i];z1[k]=p1[k]*c0[i]+p[k]*c1[i];}
   if(k){z[k]+=p[k-1]*h[i];z1[k]+=p1[k-1]*h[i]+p[k-1]*h1[i];}
  }
  return cv[m]=[z,z1];
 }
 const B=Array.from({length:maxK+1},()=>Array(5).fill(0n)),B1=B.map(r=>r.slice());
 for(const [u,sg,m,f] of ori){
  const [z,z1]=C(u),[w,w1]=H(m);
  for(let l=f;l<=4;l++){
   const j=2*l-f,y=sg*w[j],y1=sg*w1[j];
   if(!y&&!y1)continue;
   const k0=1-f,end=Math.min(maxK,7-l,z.length+k0-1);
   for(let k=k0;k<=end;k++){
    const i=k-k0;
    B[k][l]+=y*z[i];B1[k][l]+=y1*z[i]+y*z1[i];
   }
  }
 }
 const dp=[1n],dt=[0n];
 for(let j=1;j<=7;j++){dp[j]=d*dp[j-1];dt[j]=d1*dp[j-1]+d*dt[j-1];}
 const U=[],U1=[];
 for(let k=0;k<=maxK;k++){
  let z=0n,z1=0n;
  for(let l=0;l<=4&&k+l<=7;l++)if(weight[k][l]){
   const w=weight[k][l], j=7-k-l;
   z+=w*dp[j]*B[k][l];z1+=w*(dt[j]*B[k][l]+dp[j]*B1[k][l]);
  }
  U.push(z);U1.push(z1);
 }
 return [U,U1,a,d,a1,d1];
}
if(controlsOnly){
 const [U,U1]=at([1n,1n,1n,1n],7);
 
 console.log('A6 keys',String(U[6]/120n),String(U1[6]/120n),'A7 keys',String(U[7]/720n),String(U1[7]/720n));
 return;
}
const ij=(k,s)=>[Math.floor(k/s**3),Math.floor(k/s**2)%s,Math.floor(k/s)%s,k%s];
const atrow=x=>at(x.map(BigInt),Math.min(resK,17-Math.max(...x)));
if(range){
 const out=[];
 for(let i=range[0];i<range[1];i++)out.push(atrow(ij(i,S)));
 return out;
}
const U=Array.from({length:6},(_,k)=>new Array((S-k)**4)),U1=U.map(q=>q.slice());
const v=Array.from({length:4},()=>Array(16));
const st=Date.now();
for(let i=0;i<N;i++){
 const x=ij(i,S), p=staged?staged[i]:atrow(x);
 for(let k=0;k<p[0].length;k++){
  const j=x.reduce((y,z)=>y*(S-k)+z,0);
  U[k][j]=p[0][k];U1[k][j]=p[1][k];
 }
 if(x.every(i=>i<=1)){
  const j=x.reduce((w,d)=>2*w+d,0);
  for(let k=0;k<4;k++)v[k][j]=p[k+2];
 }
 if(!staged&&i%1000===0)console.error('full limiting tangent grid',i,(Date.now()-st)/1000);
}
for(const z of v)for(let k=0;k<4;k++)for(let i=0;i<16;i++)if(i&(1<<k))z[i]-=z[i^(1<<k)];
function interp(s){
 const mat=Array.from({length:s},()=>Array(s).fill(0n)),den=fac(s-1);
 let B=[1n];
 for(let l=0;l<s;l++){
  for(let i=0;i<=l;i++){
   const f=(l-i)%2?-1n:1n,G=f*(den/fac(l))*Ch(l,i);
   for(let j=0;j<B.length;j++)mat[j][i]+=B[j]*G;
  }
  const c=Array(B.length+1).fill(0n);
  for(let j=0;j<B.length;j++){c[j]-=BigInt(l)*B[j];c[j+1]+=B[j];} B=c;
 }
 for(let i=0;i<s;i++)for(let p=0;p<s;p++)if(mat[i].reduce((z,x,j)=>z+x*BigInt(j)**BigInt(p),0n)!==(i===p?den:0n))throw 'interpolation matrix';
 return [mat,den];
}
function mono(A,S){
 const [mat,den]=interp(S);
 for(let k=0;k<4;k++){const stride=S**k;
  for(let i=0;i<A.length;i++)if(Math.floor(i/stride)%S===0){
   const a=Array.from({length:S},(_,j)=>A[i+j*stride]);
   for(let l=0;l<S;l++)A[i+l*stride]=ex(mat[l].reduce((z,x,j)=>z+x*a[j],0n),den);
  }
 }
 return A;
}
function ev(A,x){
 const s=Math.round(A.length**.25),powers=x.map(t=>Array.from({length:s},(_,k)=>t**BigInt(k)));
 return A.reduce((z,v,i)=>z+ij(i,s).reduce((w,t,j)=>w*powers[j][t],v),0n);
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
const out=[];
for(let k=0;k<=resK;k++){
 const s=S-k,T=mono(U[k],s),T1=mono(U1[k],s);
 for(const q of [[s,1,2,3],[2,s,1,4],[7,3,s,2],[8,4,5,s],[s,s+1,s+2,s+3]]){
  const x=q.map(BigInt),p=at(x,k);
  if(ev(T,x)!==p[0][k]||ev(T1,x)!==p[1][k])throw ['off-grid tangent check',k,q];
 }
 const P=conv(conv(T1,s,A),s+1,D),Q=conv(conv(T,s,G),s+1,D),R=conv(conv(T,s,A),s+1,H);
 const N=P.map((p,i)=>2n*p-BigInt(25-2*k)*Q[i]-14n*R[i]);
 out.push({k,degree:s+1,baseDegree:s-1,T:T.map(String),N:N.map(String)});
 console.error('assembled limiting tangent coefficient',k);
}
console.log(JSON.stringify({kind:'protected-full-limiting-signed-tangent',A:A.map(String),D:D.map(String),rows:out}));

`;
const full=prefix+';{'+code+'}';
const run=(pro,range,staged)=>new Function('controlsOnly','range','staged',full)(pro,range,staged);
const total=18**4;
const mode=process.argv[3]||'full';
if(mode==='shard'){
 const start=Number(process.argv[4]), stop=Number(process.argv[5]);
 if(!Number.isInteger(start)||!Number.isInteger(stop)||start<0||stop>total||start>=stop)throw 'bad shard boundaries';
 const rows=run(false,[start,stop],null), json=JSON.stringify(rows,(_,v)=>typeof v==='bigint'?v.toString():v);
 const sum=crypto.createHash('sha256').update(json).digest('hex');
 console.log(JSON.stringify({kind:'protected-full-jet-shard-v1',start,stop,sum,rows:JSON.parse(json)}));
 console.error('finished durable raw shard',start,stop);
}else if(mode==='assemble'){
 const zlib=require('node:zlib'), files=process.argv.slice(4);
 const staged=new Array(total);
 let seen=0;
 for(const path of files){
  const data=fs.readFileSync(path);
  const j=JSON.parse(path.endsWith('.gz')?zlib.gunzipSync(data):data);
  if(j.kind!=='protected-full-jet-shard-v1'||!Number.isInteger(j.start)||!Number.isInteger(j.stop)||j.start<0||j.stop>total||j.start>=j.stop||j.rows.length!==j.stop-j.start)throw ['bad shard payload',path];
  const h=crypto.createHash('sha256').update(JSON.stringify(j.rows)).digest('hex');
  if(h!==j.sum)throw ['bad shard SHA',path];
  for(let k=0;k<j.rows.length;k++){
   const i=j.start+k, row=j.rows[k];
   const X=[Math.floor(i/18**3),Math.floor(i/18**2)%18,Math.floor(i/18)%18,i%18];
   const w=1+Math.min(5,17-Math.max(...X));
   if(staged[i]||row.length!==6||row[0].length!==w||row[1].length!==w)throw ['bad shard row shape or duplicate',path,i];
   staged[i]=[row[0].map(BigInt),row[1].map(BigInt),...row.slice(2).map(BigInt)];
   if(k===0||k===j.rows.length-1){
    const ref=run(false,[i,i+1],null)[0];
    if(JSON.stringify(ref,(_,v)=>typeof v==='bigint'?v.toString():v)!==JSON.stringify(row))throw ['independent shard-endpoint recompute',path,i];
   }
   seen++;
  }
 }
 if(seen!==total)throw ['incomplete exact grid',seen,total];
 run(false,null,staged);
}else if(process.argv[3]==='parallel'){
 const {Worker}=require('node:worker_threads');
 const count=18**4, max=Number(process.argv[4])||6;
 if(!Number.isInteger(max)||max<1||max>12)throw 'parallel worker cap';
 const all=new Array(count);
 let done=0;
 const workerCode=`const {workerData,parentPort}=require('node:worker_threads');
 const {full,range}=workerData;
 parentPort.postMessage([range[0],new Function('controlsOnly','range','staged',full)(false,range,null)]);`;
 for(let k=0;k<max;k++){
  const range=[Math.floor(count*k/max),Math.floor(count*(k+1)/max)];
  const w=new Worker(workerCode,{eval:true,workerData:{full,range}});
  w.on('error',err=>{throw err});
  w.on('message',([start,rows])=>{
   if(start!==range[0]||rows.length!==range[1]-range[0])throw 'parallel extent mismatch';
   for(let j=0;j<rows.length;j++){if(all[start+j])throw 'duplicate parallel row';all[start+j]=rows[j];}
   console.error('finished tangent grid shard',k,range);
   if(++done===max)run(false,null,all);
  });
 }
}else run(process.argv[3]==='probe',null,null);
```

## `directed.py`

```python
#!/usr/bin/env python3
"""Directed sign of exact protected leading coefficient tangent, grid via stdin."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb,prod,isqrt
from itertools import product
import json,hashlib,sys,numpy as np
PIN='b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb'
raw_nodes=Path(sys.argv[1]).read_bytes(); assert hashlib.sha256(raw_nodes).hexdigest() in (PIN,'d48369dc9332c43945fb514c6f2d13716ff23c8b600fa23c6ca63622eaededd3')
ns=list(map(int,sys.argv[2].split(','))) if len(sys.argv)>2 else [110]*4
assert len(ns)==4 and all(n in (90,95,110) for n in ns)
nodes=json.loads(raw_nodes); j=json.load(sys.stdin)
assert j['kind']=='protected-full-limiting-signed-tangent' and len(j['rows'])==6
L=[45,39,39,29]; rho=[F(4,3),F(21,16),F(21,16),F(51,40)];ratios=[23,27,27,35]
A=list(map(int,j['A'])); Dd=list(map(int,j['D']))
assert len(A)==len(Dd)==16 and min(A+Dd)>0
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
 assert aexp+dexp<=21
 err=[F(8,3)*C*ell*216*E**(-max(19,aexp+dexp+1))*rr**(1-2*n)/(rr-1)
       for ell,E,rr,n in zip(L,eta,rho,ns)]
 ar=F(4096)*u/(1-F(4096)*u)*C*6**4+F(1,10**100)
 rad=sum(err)+ar
 print('envelope',deg,'C',float(C),'radius',float(rad), flush=True)
 assert rad<F(1,20)  # Bail out before heavy grid if these dyadic orders cannot settle requested sign.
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
# Coefficientwise exact enclosure of the physical signed derivative.
db=[]
for row in j['rows']:
 k=row['k'];assert k==len(db) and row['degree']==19-k and len(row['N'])==(20-k)**4
 N=list(map(int,row['N']))
 lo,hi=calc(N,19-k,13-k,8,-5*10**27)
 Q=10**13
 # Exact outward short boxes also used below.
 dl=F((lo*Q).__floor__(),Q);du=F(-(-(hi*Q)).__floor__(),Q)
 db.append((dl,du))
 print('signed limiting coefficient derivative',k,str(dl),str(du),flush=True)
db += [(F('-0.08028764'), F('-0.08028745')),(F('0.02084055'),F('0.02084086'))]
assert len(sys.argv) in (4,5), 'usage: DIRECTED NODES ORDERS [legacy-placeholder] AXIS'
raw_a=Path(sys.argv[-1]).read_bytes()
assert hashlib.sha256(raw_a).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
arc=json.loads(raw_a)['boxes']
ab=[tuple(F(x) for x in arc['A'+str(k)]) for k in range(6)]
ab += [(F('10.76579145'),F('10.76582547')),(F('-2.910158408'),F('-2.910091538'))]
Dbox=[]
for k in range(7):
 A=[a*x-y*b for a,x,y,b in product(ab[7],db[k],db[7],ab[k])]
 Dbox.append((min(A),max(A)))
def bernstein(poly,l,h):
 n=len(poly)-1
 c=[(h-l)**i*sum(poly[k]*comb(k,i)*l**(k-i) for k in range(i,n+1)) for i in range(n+1)]
 return [sum(c[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
# [3.63151,3.86287] is the pinned physical limiting upper root bracket.
# Carry its exact outward interval [3.63,3.87] for this certificate.
zlo,zhi=F('3.7359'),F('3.7552')
assert sum(a*zlo**k for k,(a,b) in enumerate(ab))>F('0.11')
assert sum(b*zhi**k for k,(a,b) in enumerate(ab))<F('-0.58')
ind=[min(bernstein([x[0] for x in Dbox],zlo,zhi)),max(bernstein([x[1] for x in Dbox],zlo,zhi))]
# Respect that the same (A7,A7') pair is shared by all six coefficients.
# They enter linearly; z>0 and A7<0<A7' fix all remaining endpoint choices.
assert ab[7][1]<0<db[7][0]
cuts=[min(min(bernstein([a*db[k][1]-b*ab[k][1] for k in range(7)],zlo,zhi)) for a,b in product(ab[7],db[7])),
      max(max(bernstein([a*db[k][0]-b*ab[k][0] for k in range(7)],zlo,zhi)) for a,b in product(ab[7],db[7]))]
assert ind[0]<=cuts[0]<=cuts[1]<=ind[1]
print('correlated D Bern min/max',list(map(str,cuts)),list(map(float,cuts)),flush=True)
# Independently show the limiting height derivative is negative in this bracket.
rb=[(k*ab[k][0],k*ab[k][1]) for k in range(1,8)]
qlo=min(bernstein([x[0] for x in rb],zlo,zhi));qhi=max(bernstein([x[1] for x in rb],zlo,zhi))
assert qhi<0
den=[y*y*a*x for y,a,x in product([zlo,zhi],ab[7],[qlo,qhi])]
assert min(den)>0
v=[a/b for a,b in product(cuts,[min(den),max(den)])]
print('limiting gauge onset derivative',str(min(v)),str(max(v)),[float(min(v)),float(max(v))],flush=True)
assert min(v)>0
print('PASS genuine physical limiting high reciprocal-axis onset pencil derivative is positive in g')
```

## `axis.json`

```json
{"affineCoefficients":{"0":[{"A0":"1"},{"B0":"1"},{"T0":"1"},{"A0":"-1050","B0":"-140","C1_0":"1/24","C2_0":"-64/3","C3_0":"2187/4","C4_0":"-8192/3","O5":"78125/24","T0":"-15"},{"A0":"8799","B0":"1050","C1_0":"-7/12","C2_0":"832/3","C3_0":"-6561","C4_0":"90112/3","O5":"-390625/12","T0":"85"},{"A0":"-27510","B0":"-3101","C1_0":"71/24","C2_0":"-3776/3","C3_0":"107163/4","C4_0":"-335872/3","O5":"2734375/24","T0":"-225"},{"A0":"36560","B0":"3990","C1_0":"-77/12","C2_0":"6848/3","C3_0":"-85293/2","C4_0":"499712/3","O5":"-1953125/12","T0":"274"},{"A0":"-16800","B0":"-1800","C1_0":"5","C2_0":"-1280","C3_0":"21870","C4_0":"-81920","O5":"78125","T0":"-120"}],"1":[{"A1":"1"},{"B1":"1"},{"T1":"1"},{"A1":"-350","B1":"-65","C1_1":"-1/6","C2_1":"32","C3_1":"-729/2","C4_1":"2048/3","T1":"-10"},{"A1":"1799","B1":"300","C1_1":"3/2","C2_1":"-256","C3_1":"5103/2","C4_1":"-4096","T1":"35"},{"A1":"-3010","B1":"-476","C1_1":"-13/3","C2_1":"608","C3_1":"-5103","C4_1":"22528/3","T1":"-50"},{"A1":"1560","B1":"240","C1_1":"4","C2_1":"-384","C3_1":"2916","C4_1":"-4096","T1":"24"}],"2":[{"A2":"1"},{"A2":"-1/6","B2":"1"},{"A2":"-190/3","B2":"-10","C1_2":"-1/6","C2_2":"16","C3_2":"-243/2","C4_2":"512/3"},{"A2":"1765/6","B2":"35","C1_2":"3/2","C2_2":"-128","C3_2":"1701/2","C4_2":"-1024"},{"A2":"-1403/3","B2":"-50","C1_2":"-13/3","C2_2":"304","C3_2":"-1701","C4_2":"5632/3"},{"A2":"236","B2":"24","C1_2":"4","C2_2":"-192","C3_2":"972","C4_2":"-1024"}],"3":[{"A3":"1"},{"A3":"-1/2","B3":"1"},{"A3":"-22","B3":"-6","C1_3":"1/2","C2_3":"-16","C3_3":"81/2"},{"A3":"109/2","B3":"11","C1_3":"-5/2","C2_3":"64","C3_3":"-243/2"},{"A3":"-33","B3":"-6","C1_3":"3","C2_3":"-48","C3_3":"81"}],"4":[{"A4":"1"},{"A4":"-1","B4":"1"},{"A4":"-4","B4":"-3","C1_4":"-1","C2_4":"8"},{"A4":"4","B4":"2","C1_4":"2","C2_4":"-8"}],"5":[{"A5":"1"},{"A5":"-5/3","B5":"1"},{"A5":"2/3","B5":"-1","C1_5":"1"}],"6":[{"A6":"1"},{"A6":"-5/2","B6":"1"}],"7":[{"A7":"1"}]},"axisLogSHA":"044d7a6d29f1adb478b79be84fbae4180b459fc70cea26d45b610755683f1c86","boxes":{"A0":["-11245240487549502156881/618970019642690137449562112","-695161910176982843451/38685626227668133590597632"],"A1":["4543559874491232481598347/1237940039285380274899124224","4555701805636988602897541/1237940039285380274899124224"],"A2":["282916363738347318007631037/1237940039285380274899124224","18488339801099748446255585/77371252455336267181195264"],"A3":["960288811310017121247304491/1237940039285380274899124224","997542832672227310725199171/1237940039285380274899124224"],"A4":["30191291392947355617655251/38685626227668133590597632","140608232313405737441488371/154742504910672534362390528"],"A5":["158814262918800827764010371/1237940039285380274899124224","376916254411953781610989629/1237940039285380274899124224"],"A6":["6580523542600264698585048621/618970019642690137449562112","13493803610467066387737129321/1237940039285380274899124224"],"A7":["-114446995573708979870739411/38685626227668133590597632","-3542816588625303216192979473/1237940039285380274899124224"],"B0":["-641642708476122390413849/1237940039285380274899124224","-641634690284159008755177/1237940039285380274899124224"],"B1":["156484709909264600361503755/1237940039285380274899124224","78405095537085935973329845/618970019642690137449562112"],"B2":["1793538124512369432959983053/309485009821345068724781056","7175152334951568690129771957/1237940039285380274899124224"],"B3":["10824488593997383194235090317/618970019642690137449562112","21651532619906906199134299579/1237940039285380274899124224"],"B4":["784396430490308720595251713/77371252455336267181195264","6277503242918216004578084273/618970019642690137449562112"],"B5":["-6195704495889701292966657325/618970019642690137449562112","-3095824666782947486403631385/309485009821345068724781056"],"B6":["90775477088157310152772144393/1237940039285380274899124224","22694085877999817841799042135/309485009821345068724781056"],"C1_0":["-249372981833016648727743467/1237940039285380274899124224","-146831215240846600302793881/1237940039285380274899124224"],"C1_1":["142434367144402233419035866221/1237940039285380274899124224","200567456198121168809246677071/1237940039285380274899124224"],"C1_2":["1046642724364729512622672781279/1237940039285380274899124224","543951815983933634073555412611/618970019642690137449562112"],"C1_3":["318501980036488298528862539335/309485009821345068724781056","1296290871022746205033413291887/1237940039285380274899124224"],"C1_4":["-139173207163388518600675667279/1237940039285380274899124224","-136487096636161040369819459863/1237940039285380274899124224"],"C1_5":["-127079593107048018636460638039/1237940039285380274899124224","-61355097648115231784047913555/618970019642690137449562112"],"C2_0":["-4217939706069445000383319/309485009821345068724781056","-4215499636843991425791145/309485009821345068724781056"],"C2_1":["8376350138507574249358445079/1237940039285380274899124224","8386608832135391223596889577/1237940039285380274899124224"],"C2_2":["93248880547631833737090992889/1237940039285380274899124224","93261139479051078038639441159/1237940039285380274899124224"],"C2_3":["77093278025162581329782621091/618970019642690137449562112","77099020142020942126027521117/618970019642690137449562112"],"C2_4":["-11178152973954990894997483607/1237940039285380274899124224","-11177077382802638187842588585/1237940039285380274899124224"],"C3_0":["-540881905526109613174809/154742504910672534362390528","-540692834656422174543847/154742504910672534362390528"],"C3_1":["899643290876199487186448771/618970019642690137449562112","900803777235211499676847741/618970019642690137449562112"],"C3_2":["27416152371153013725949584863/1237940039285380274899124224","27419717107659001946479008289/1237940039285380274899124224"],"C3_3":["52831642024251555826139599247/1237940039285380274899124224","52836049905206097025446506097/1237940039285380274899124224"],"C4_0":["-904567832545572073060771/618970019642690137449562112","-904340721347240739128925/618970019642690137449562112"],"C4_1":["679541823341650079695772427/1237940039285380274899124224","680466868615484674601641205/1237940039285380274899124224"],"C4_2":["1591650107144900837832163377/154742504910672534362390528","1591857037688918190821703631/154742504910672534362390528"],"O5":["-501598195025168260386437331/633825300114114700748351602688","-501572932543729288408549165/633825300114114700748351602688"],"T0":["-7281219553531452980423479/1237940039285380274899124224","-7281071641082952051102921/1237940039285380274899124224"],"T1":["1066249991913904942522970661/618970019642690137449562112","1066700795206119857436610011/618970019642690137449562112"]},"directedAxisCandidates":{"cells":{"10:11":[["989/327680","67/20480"],["37429/8192","10021/2048"]],"11:12":[["201/65536","1087/327680"],["36829/8192","39379/8192"]],"12:13":[["1019/327680","1099/327680"],["18167/4096","38779/8192"]],"13:14":[["129/40960","111/32768"],["8971/2048","38269/8192"]],"14:15":[["261/81920","7/2048"],["35509/8192","37819/8192"]],"15:16":[["211/65536","141/40960"],["8791/2048","37429/8192"]],"16:17":[["533/163840","227/65536"],["2179/512","9271/2048"]],"17:18":[["215/65536","571/163840"],["17297/4096","2299/512"]],"18:21":[["271/81920","579/163840"],["16967/4096","18257/4096"]],"21:25":[["1107/327680","587/163840"],["33289/8192","17927/4096"]],"25:32":[["1131/327680","239/65536"],["32539/8192","35209/8192"]],"32:42":[["1161/327680","607/163840"],["15947/4096","8611/2048"]],"42:50":[["1187/327680","245/65536"],["31549/8192","33799/8192"]],"4:5":[["829/327680","889/327680"],["45349/8192","50779/8192"]],"50:inf":[["1201/327680","649/163840"],["29749/8192","33469/8192"]],"5:6":[["175/65536","117/40960"],["43039/8192","47389/8192"]],"6:7":[["907/327680","195/65536"],["41329/8192","45049/8192"]],"7:8":[["233/81920","503/163840"],["5003/1024","10831/2048"]],"8:9":[["953/327680","129/40960"],["19487/4096","41989/8192"]],"9:10":[["243/81920","527/163840"],["19067/4096","40939/8192"]]},"integer":{"1":[["119/163840","283/163840"],["22441/2048","94519/8192"]],"2":[["643/327680","129/65536"],["15901/2048","66319/8192"]],"3":[["379/163840","19/8192"],["53959/8192","56149/8192"]],"4":[["829/327680","13/5120"],["48679/8192","50779/8192"]]}},"dyadicDenominatorPower":100,"kind":"portable-directed-shared-axis-jet-v1","normalization":"10^28 r^-7 Q(r,rz,0)","side":"T0/O5/T1 same physical positive family, portable scalar proof only"}
```

## `nodes.b64`

```text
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
```

## `finite_cutoff.py`

```python
#!/usr/bin/env python3
"""Finite r cutoff guards conditional on directed limiting D_min>4."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json,hashlib,sys
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
d=json.loads(raw);cmax={k:max(abs(F(x)) for x in v) for k,v in d['boxes'].items()}
assert max(sum(abs(F(x))*cmax[k] for k,x in f.items()) for r in d['affineCoefficients'].values() for f in r)<100000
ab=[list(map(F,d['boxes']['A'+str(k)])) for k in range(8)]
lo,hi=F('3.63'),F('3.87')
assert sum(a*lo**k for k,(a,b) in enumerate(ab))>10
assert sum(b*hi**k for k,(a,b) in enumerate(ab))<-70
def bern(p):
 n=len(p)-1
 c=[(hi-lo)**i*sum(p[k]*comb(k,i)*lo**(k-i) for k in range(i,n+1)) for i in range(n+1)]
 return [sum(c[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
assert max(bern([k*ab[k][1] for k in range(1,8)]))<-1
rho=F(1,1024)
def C(k):return sum(F(comb(k,j))*v for j,v in [(2,F(1,6)),(4,rho/10),(6,rho**2/8)] if j<=k)
assert 1+rho*max(C(k) for k in range(8))<F('1.004')
cap=[6*10**11,3*10**14,10**16,14*10**16,93*10**16,3*10**18,18*10**17]
# c_tau coefficient j=0 uses completed centered jets, raw |A_k'|<1
# and rescaled c_tau=A_k'+.006 A_k also <1 for all k once checked.
C_tau=sum(4**k*(F(cap[k],1-rho)*(1+rho*C(k)) if k<7 else 0) + 4**k*C(k) for k in range(8))
C_F=15*10**5*sum(8**k for k in range(8))
C_E=3*C_tau+F(1,250)*C_F
assert C_F<4*10**12 and 7*C_F<3*10**13 and C_E<33*10**21
t=F(1,10**22)
assert C_F*t<10 and 7*C_F*t<1 and C_E*t<4
print('PASS finite count transfer if D0_min>4 and completed normalized limiting row derivative caps; C_E',float(C_E))
```

## `post.py`

```python
#!/usr/bin/env python3
"""Exact scalar postprocessing of the six directed limiting derivative intervals."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
from hashlib import sha256
import sys,json
raw=Path(sys.argv[1]).read_bytes()
assert sha256(raw).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
doc=json.loads(raw); arc=doc['boxes']
ab=[tuple(F(x) for x in arc['A'+str(k)]) for k in range(6)]
ab += [(F('10.76579145'),F('10.76582547')),(F('-2.910158408'),F('-2.910091538'))]
db={}
for line in sys.stdin:
 if line.startswith('signed limiting coefficient derivative '):
  _,_,_,_,k,u,v=line.split();db[int(k)]=(F(u),F(v))
assert set(db)==set(range(6))
db[6]=(F('-0.08028764'),F('-0.08028745')); db[7]=(F('0.02084055'),F('0.02084086'))
assert ab[7][1]<0<db[7][0]
def bern(poly,l,h):
 n=len(poly)-1
 c=[(h-l)**i*sum(poly[k]*comb(k,i)*l**(k-i) for k in range(i,n+1)) for i in range(n+1)]
 return [sum(c[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def response(lo,hi,side):
 if side=='upper':
  m0=sum(a*lo**k for k,(a,b) in enumerate(ab));m1=-sum(b*hi**k for k,(a,b) in enumerate(ab))
 else:
  m0=-sum(b*lo**k for k,(a,b) in enumerate(ab));m1=sum(a*hi**k for k,(a,b) in enumerate(ab))
 assert min(m0,m1)>0
 cuts=[min(min(bern([a*db[k][1]-b*ab[k][1] for k in range(7)],lo,hi)) for a,b in product(ab[7],db[7])),
       max(max(bern([a*db[k][0]-b*ab[k][0] for k in range(7)],lo,hi)) for a,b in product(ab[7],db[7]))]
 rb=[(k*ab[k][0],k*ab[k][1]) for k in range(1,8)]
 qlo=min(bern([x[0] for x in rb],lo,hi));qhi=max(bern([x[1] for x in rb],lo,hi))
 assert qhi<0 if side=='upper' else qlo>0
 den=[y*y*a*x for y,a,x in product([lo,hi],ab[7],[qlo,qhi])]
 assert min(den)>0 or max(den)<0
 v=[a/b for a,b in product(cuts,[min(den),max(den)])]
 zden=[a*x for a,x in product(ab[7],[qlo,qhi])]
 zd=[-a/b for a,b in product(cuts,[min(zden),max(zden)])]
 print(side,'D',list(map(float,cuts)),'Rz',[float(qlo),float(qhi)],
       'g_tau',[float(min(v)),float(max(v))],'z_tau',[float(min(zd)),float(max(zd))])
 return cuts,qlo,qhi,v,m0,m1
Dbox,ql,qh,v,m0,m1=response(F('3.7359'),F('3.7552'),'upper')
assert min(v)>0
print('PASS positive true limiting first-entry gauge derivative')
Dlo,rl,rh,w,lm0,lm1=response(F('.003888'),F('.003961'),'lower')
if min(w)>0: print('PASS also positive true limiting second-entry gauge derivative')
else: print('NO CERTIFICATE for second-entry gauge sign')
res=[(db[k][0]+F(6,1000)*ab[k][0],db[k][1]+F(6,1000)*ab[k][1]) for k in range(8)]
assert all(-1<a<b<1 for a,b in res)
aB={k:max(abs(F(x)) for x in v) for k,v in doc['boxes'].items()}
assert max(sum(abs(F(x))*aB[k] for k,x in f.items()) for r in doc['affineCoefficients'].values() for f in r)<100000
assert max(abs(x) for x in res[7])<F(1,250)
b0=F('3.756');r0=F(1,1024)
def M(k):return sum(comb(k,j)*s for j,s in ((2,F(1,6)),(4,r0/10),(6,r0**2/8)) if j<=k)
caps=[6*10**11,3*10**14,10**16,14*10**16,93*10**16,3*10**18,18*10**17]
C_tau=sum(b0**k*((F(caps[k],1-r0)*(1+r0*M(k)) if k<7 else 0)+M(k)) for k in range(8))
C_F=15*10**5*sum((2*b0)**k for k in range(8))
E=3*C_tau+F(1,250)*C_F
req=max(C_F/min(m0,m1),7*C_F/(-qh),E/Dbox[0],1/r0)
gran=10**20
r=(F(req,gran).__floor__()+1)*gran
assert C_F/r < min(m0,m1) and 7*C_F/r<-qh and E/r<Dbox[0] and 1/r<r0
print('PASS conservative explicit finite-count cutoff',r,'from exact scalar transfer')

if max(Dlo)<0 and rl>0:
 bL=F('.004')
 C_tau_L=sum(bL**k*((F(caps[k],1-r0)*(1+r0*M(k)) if k<7 else 0)+M(k)) for k in range(8))
 C_F_L=15*10**5*sum((2*bL)**k for k in range(8))
 E_L=3*C_tau_L+F(1,250)*C_F_L
 reqL=max(C_F_L/min(lm0,lm1),7*C_F_L/rl,E_L/(-Dlo[1]),1/r0)
 rL=(F(reqL,gran).__floor__()+1)*gran
 assert C_F_L/rL<min(lm0,lm1) and 7*C_F_L/rL<rl and E_L/rL<-Dlo[1] and 1/rL<r0
 print('PASS conservative explicit finite-count second-entry cutoff',rL)
```
