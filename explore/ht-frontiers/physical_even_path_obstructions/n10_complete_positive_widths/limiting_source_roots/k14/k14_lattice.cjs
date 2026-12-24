// Node-compatible finite-field exact residue interpolation. Pass global P or use default.
const P=typeof PRIME!=="undefined"?PRIME:1000003;
const input={"edges":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],"C":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],"I":[2,3,6,7,10,12,14,15]};
const mod=x=>{let y=x%P;return y<0?y+P:y};
function pow(a,e){if(e<0)return pow(pow(a,P-2),-e);let t=1;a=mod(a);while(e){if(e%2)t=t*a%P;a=a*a%P;e=Math.floor(e/2);}return t}
const inv=x=>{if(!x)throw 'inverse zero';return pow(x,P-2)};
const C=input.C, edges=input.edges, E=edges.findIndex(([u,v])=>u===0&&v===4), X=edges.findIndex(([u,v])=>u===0&&v===8), Y=edges.findIndex(([u,v])=>u===1&&v===2);
const cc=edges.map((_,j)=>C.map(row=>row[j]));
const isA=v=>[0,1,2,3,8,9].includes(v);
const flow=edges.map(([u,v])=>Number(isA(u))-Number(isA(v)));
const old=[...Array(16).keys()], I2=new Set(input.I);
const fact=[1];for(let i=1;i<80;i++)fact.push(fact[i-1]*i%P);
const Bn=(n,j)=>j<0||j>n?0:fact[n]*inv(fact[j]*fact[n-j]%P)%P;
const choose=Array.from({length:40},(_,i)=>Array.from({length:i+1},(_,j)=>Bn(i,j)));
function bin(a,k){let p=1;for(let i=0;i<k;i++)p=p*mod(a-i)%P;return p*inv(fact[k])%P}
let Z=1; const CHECK=typeof FULLCHECK==='undefined'?true:FULLCHECK; const half=inv(2), nu=19*half%P;
function det(M,withInv=false){
 const n=M.length, W=M.map((r,i)=>withInv?r.map(mod).concat(Array.from({length:n},(_,j)=>Number(i===j))):r.map(mod));
 let d=1;
 for(let j=0;j<n;j++){
  let i=j;while(i<n&&!W[i][j])i++;if(i===n)return withInv?null:0;
  if(i!==j){[W[i],W[j]]=[W[j],W[i]];d=-d}
  const a=W[j][j], ar=inv(a);d=mod(d*a);
  if(withInv)for(let k=j;k<2*n;k++)W[j][k]=W[j][k]*ar%P;
  for(let i=withInv?0:j+1;i<n;i++){
   if(i===j||!W[i][j])continue;
   const t=withInv?W[i][j]:W[i][j]*ar%P;
   for(let k=j;k<(withInv?2*n:n);k++)W[i][k]=mod(W[i][k]-t*W[j][k]);
  }
 }
 return withInv?[d,W.map(r=>r.slice(n))]:d;
}
function M(x,y,b,z=Z,w=1){
 const mat=Array.from({length:8},()=>Array(8).fill(0));
 for(let j=0;j<17;j++){
  const v=cc[j];let t=j===E?b:(I2.has(j)||j===16?1000:1);
  if(j===X)t=1000*x;if(j===Y)t=1000*y;
  if(j===7)t=1000*z;if(j===12)t=1000*w;
  for(let k=0;k<8;k++)if(v[k])for(let i=0;i<8;i++)if(v[i])mat[i][k]=mod(mat[i][k]+t*v[i]*v[k]);
 }
 return mat;
}
function form(A,i,j){
 let s=0;for(let p=0;p<8;p++)if(cc[i][p])for(let q=0;q<8;q++)if(cc[j][q])s+=A[p][q]*cc[i][p]*cc[j][q];return mod(s)
}
function crdet(mask){
 const cols=old.filter(j=>mask&(1<<j));
 return det(C.map(r=>cols.map(j=>r[j])));
}
const minors=[];
for(let mask=0;mask<65536;mask++){
 let m=mask,n=0;while(m){m&=m-1;n++}if(n!==8)continue;
 let A=crdet(mask);if(!A)continue;
 const B=crdet(65535-mask);if(!B)continue;
 let sign=0,prev=0,src=[],mr=[];
 for(let j=0;j<16;j++)if(mask&(1<<j)){prev++;src.push(j)}else{sign+=prev;mr.push(j)}
 minors.push([src,mr,mod((sign%2?-1:1)*A*B),65535-mask]);
}
if(minors.length!==1240)throw 'signed minors';

const LM=1260n,LW=241215975n,L=167088454670229700608000n;
const WW=[912989056n,-967998752n,1440736640n,-1226631560n,835569280n,-315604576n,95565952n];
const MM=[1260n,1261260n,1262521470n,1263784411890n,1265048827562604n,1266314718913023780n,1267582087839082685715n,1268850936241219420013925n,1270121266022491840091414308n];
const rr=[X,Y,7,12];
const mset=minors.map(([src,mr,d,mask])=>[src,mr,BigInt(d>P/2?d-P:d),mask]);
if(mset.some(v=>v[2]!==1n&&v[2]!==-1n))throw 'check old exact TU signs';
const scol=cc.map(col=>col.map((v,i)=>[i,BigInt(v)]).filter(q=>q[1]));
function adjugate(Mat){
 const n=Mat.length,M=Mat.map((a,i)=>a.concat([...Array(n).keys()].map(j=>i===j?1n:0n)));
 let old=1n;
 for(let j=0;j<n;j++){
  const p=M[j][j];if(!p)throw 'degenerate positive Gram';
  for(let i=0;i<n;i++)if(i!==j){
   const r=M[i][j];
   for(let k=0;k<2*n;k++)if(k!==j)M[i][k]=(p*M[i][k]-r*M[j][k])/old;
   M[i][j]=0n;
  }
  old=p;
 }
 return [old,M.map(a=>a.slice(n))];
}
const vals=new Array(65536), intticks=new Int32Array(65536);let pid=0;
function compactNumerator(XI,T=1n){
 const M=Array.from({length:8},()=>Array(8).fill(0n));
 for(let j=0;j<17;j++){
  let tt=j===E?0n:((I2.has(j)||j===16)?1000n*T:T);
  const q=rr.indexOf(j);if(q>=0)tt=XI[q];
  for(const [p,v] of scol[j])for(const [r,w] of scol[j])M[p][r]+=tt*v*w;
 }
 const [a,A]=adjugate(M), K0=scol.slice(0,16).map(col=>scol.slice(0,16).map(col2=>col.reduce((s,[i,x])=>s+col2.reduce((ss,[j,y])=>ss+x*A[i][j]*y,0n),0n)));
 const d=K0[E][E],h0=K0[E],ad=a*d;
 if(a<=0n||d<=0n)throw 'nonpositive determinant';
 const T2=T*T;
 let nsum=0n;
 for(let j=1;j<=7;j++){
  const b=BigInt(j),q=8n-b;
  const K=K0.map((row,i)=>row.map((x,k)=>T2*(8n*x*d-b*h0[i]*h0[k])));
  const v=h0.map((x,i)=>i===E?q*T*ad:-b*T*a*x);
  const y0=h0.map((x,i)=>i===E?q*T2*d*d:BigInt(flow[i])*8n*T*ad+q*T2*x*d);
  const y1=h0.map((x,i)=>i===E?q*T*ad:-b*T*a*x);
  const kk=-b*a*a;
  pid++;
  function haf(mask){
   if(!mask)return 1n;if(intticks[mask]===pid)return vals[mask];
   const bb=mask&(-mask),i=31-Math.clz32(bb),rest=mask^bb;let out=0n;
   for(let r=rest;r;r&=r-1){const t=r&(-r),k=31-Math.clz32(t);out+=K[i][k]*haf(rest^t)}
   intticks[mask]=pid;return vals[mask]=out;
  }
  let sum=0n,f=new Array(9);
  for(const [src,mr,dd,mask] of mset){
   let H=kk*haf(mask);
   for(let k=0;k<8;k++){
    const i=mr[k],q=2n*v[i];
    for(let m=k+1;m<8;m++){const ii=mr[m];H+=q*v[ii]*haf(mask^(1<<i)^(1<<ii));}
   }
   if(!H)continue;
   f.fill(0n);f[0]=1n;let k=0;
   for(const i of src)for(let r=++k;r>=0;r--)f[r]=y0[i]*f[r]+(r?y1[i]*f[r-1]:0n);
   let S=0n;for(let k=0;k<=8;k++)S+=f[k]*MM[k];
   sum+=dd*H*S;
  }
  nsum+=WW[j-1]*sum;
 }
 if(T===1n){const scale=a**6n*d**6n;if(nsum%scale)throw ['nonintegral numerator',XI];return {a,d,nsum,scaledP:nsum/scale};}
 return {a,d,nsum};
}
function mr(a,p){const pp=BigInt(p),r=a%pp;return Number(r<0n?r+pp:r);}
function approximateBlock(o,T){
 const [a,d,n]=[o.a,o.d,o.nsum].map(x=>Number(x));
 return n/(Number(L*T)*a**14.5*d**13);
}

function oldAB(X,b){
 const mat=Array.from({length:8},()=>Array(8).fill(0n));
 for(let j=0;j<17;j++){
  let t=j===E?b:((I2.has(j)||j===16)?1000n:1n);
  const i=rr.indexOf(j);if(i>=0)t=X[i];
  for(const [p,v] of scol[j])for(const [r,w] of scol[j])mat[p][r]+=t*v*w;
 }
 const [D,A]=adjugate(mat),V=scol.slice(0,16).map(U=>scol.slice(0,16).map(W=>U.reduce((s,[i,u])=>s+W.reduce((s,[j,v])=>s+u*A[i][j]*v,0n),0n)));
 const h=V[E], d=h[E], a=D-b*d;
 return [D,a,d,V,h];
}
function integerB(X,b){
 const [D,a,d,V,h]=oldAB(X,b);
 const chi=h.map((t,i)=>i===E?a:-b*t), Q=-b*a;
 const y0=h.map((t,i)=>i===E?d:BigInt(flow[i])*D+t);
 const y1=h.map((t,i)=>i===E?a:-b*t);
 let sum=0n;
 pid++;
 function haf(mask){
  if(!mask)return 1n;if(intticks[mask]===pid)return vals[mask];
  const bb=mask&(-mask),i=31-Math.clz32(bb),rest=mask^bb;let out=0n;
  for(let r=rest;r;r&=r-1){const t=r&(-r),k=31-Math.clz32(t);out+=V[i][k]*haf(rest^t)}
  intticks[mask]=pid;return vals[mask]=out;
 }
 const f=new Array(9);
 for(const [src,mr,sg,mask] of mset){
  let H=Q*haf(mask);
  for(let i=0;i<8;i++){
   const a=mr[i],w=2n*chi[a];
   if(w)for(let j=i+1;j<8;j++){const c=mr[j];H+=w*chi[c]*haf(mask^(1<<a)^(1<<c));}
  }
  if(!H)continue;
  f.fill(0n);f[0]=1n;let k=0;
  for(const i of src)for(let r=++k;r>=0;r--)f[r]=y0[i]*f[r]+(r?y1[i]*f[r-1]:0n);
  let S=0n;for(let k=0;k<=8;k++)S+=f[k]*MM[k];
  sum+=sg*H*S;
 }
 const d0=b*D**5n;
 if(sum%d0)throw ['D5 integer valuation failed',X.map(String),String(b)];
 return sum/d0;
}
function polyB(X,check=false){
 let grid=[1n,2n,3n,4n,5n,6n,7n].map(b=>integerB(X,b));
 const poly=Array(7).fill(0n);let falling=[1n],fac=1n;
 for(let i=0;i<=6;i++){
  const c=grid[0]*(720n/fac);
  for(let k=0;k<falling.length;k++)poly[k]+=c*falling[k];
  if(i<6){const j=BigInt(i+1);falling=falling.concat(0n).map((q,k,A)=>(k?A[k-1]:0n)-j*q);grid=grid.slice(1).map((v,j)=>v-grid[j]);fac*=j;}
 }
 const out=poly.map(x=>{if(x%720n)throw 'not integer monomial coefficient';return x/720n});
 if(check){const lhs=out.reduce((s,x,i)=>s+x*8n**BigInt(i),0n),rhs=integerB(X,8n);if(lhs!==rhs)throw 'b cap failure'}
 return out;
}
function hafFactory(V){
 pid++;
 return function haf(mask){
  if(!mask)return 1n;if(intticks[mask]===pid)return vals[mask];
  const t0=mask&(-mask),i=31-Math.clz32(t0),r0=mask^t0;let z=0n;
  for(let r=r0;r;r&=r-1){const t=r&(-r),j=31-Math.clz32(t);z+=V[i][j]*haf(r0^t);}
  intticks[mask]=pid;return vals[mask]=z;
 };
}

const pc=new Uint8Array(65536);
for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
const em=1<<E;
const eligible=(s,k)=>s+k>=1&&s+k<=7&&2*s+k<=8;
function leadingAll(X,powers){
 const [D,a,d,U,h]=oldAB(X,0n),max=Math.max(...powers);
 const haf=hafFactory(U),alpha=h.map((v,i)=>i===E?d:a*BigInt(flow[i])+v), memo=new Map([[0,1n]]);
 function prod(mask){
  const t=memo.get(mask);if(t!==undefined)return t;
  const b=mask&-mask,i=31-Math.clz32(b),z=h[i]*prod(mask^b);memo.set(mask,z);return z;
 }
 const S=Array.from({length:5},()=>Array(max+1).fill(0n));
 const f=Array(max+1);
 const c=Array(5);
 for(const [src,mr,sg,mask] of mset){
  const oldReturnInSource=(mask&em)===0;
  f.fill(0n);f[0]=1n;let n=0;
  for(const i of src){
   const a=oldReturnInSource&&i===E?0n:alpha[i],v=oldReturnInSource&&i===E?1n:h[i];
   for(let k=Math.min(++n,max);k>=0;k--)f[k]=a*f[k]+(k?v*f[k-1]:0n);
  }
  if(powers.every(k=>f[k]===0n))continue;
  c.fill(0n);
  if(oldReturnInSource){
   for(let sub=mask;;sub=(sub-1)&mask){
    if((pc[sub]&1)===0){const s=pc[sub]>>1;if(powers.some(k=>eligible(s,k)))c[s]+=prod(sub)*haf(mask^sub);}
    if(!sub)break;
   }
  }else{
   const base=mask^em;
   for(let sub=base;sub;sub=(sub-1)&base)if(pc[sub]&1){
    const s=(pc[sub]+1)>>1;if(powers.some(k=>eligible(s,k)))c[s]+=prod(sub)*haf(base^sub);
   }
  }
  for(let s=0;s<5;s++)if(c[s]){
   const w=sg*c[s];for(const k of powers)if(eligible(s,k)&&f[k])S[s][k]+=w*f[k];
  }
 }
 return powers.map(k=>S.map((r,s)=>{
  const z=(s+k)%2?-(2n**BigInt(s))*r[k]:2n**BigInt(s)*r[k],den=a**BigInt(s+3);
  if(z%den)throw ['nonintegral direct minimal source power',X,s,k];
  return z/den;
 }));
}

function mreduce(x){const p=BigInt(P),v=x%p;return Number(v<0n?v+p:v);}
function fullCompactGrid(X,j,max=4){
 const [_,a0,d0,U,H]=oldAB(X,0n),a=mreduce(a0),d=mreduce(d0);
 const J=d*inv(a)%P,q=j[0]*inv(j[1])%P,t=q*inv(J)%P,Q=mod(1-q);
 const h=H.map(x=>mreduce(x)*inv(a)%P),V=U.map((row,i)=>row.map((z,k)=>mod(mreduce(z)*inv(a)%P-t*h[i]%P*h[k]%P)));
 const y0=h.map((z,i)=>i===E?Q*J%P:mod(flow[i]+Q*z%P));
 const b=h.map((z,i)=>i===E?Q:mod(-t*z));
 const hafM=new Map([[0,1]]),prodM=new Map([[0,1]]);
 function haf(mask){
  if(hafM.has(mask))return hafM.get(mask);
  const z=mask&-mask,i=31-Math.clz32(z),m=mask^z;let w=0;
  for(let r=m;r;r&=r-1){const p=r&-r,j=31-Math.clz32(p);w=mod(w+V[i][j]*haf(m^p)%P);}
  hafM.set(mask,w);return w;
 }
 function prod(mask){
  if(prodM.has(mask))return prodM.get(mask);
  const p=mask&-mask,i=31-Math.clz32(p),z=b[i]*prod(mask^p)%P;
  prodM.set(mask,z);return z;
 }
 const S=Array.from({length:5},()=>Array(max+1).fill(0)),f=Array(max+1),c=Array(5);
 for(const [src,mr,sg,mask] of mset){
  f.fill(0);f[0]=1;let n=0;
  for(const i of src)for(let k=Math.min(++n,max);k>=0;k--)
   f[k]=mod(y0[i]*f[k]+(k?b[i]*f[k-1]:0));
  c.fill(0);
  for(let sub=mask;;sub=(sub-1)&mask){
   if((pc[sub]&1)===0){const s=pc[sub]>>1;c[s]=mod(c[s]+prod(sub)*haf(mask^sub)%P);}
   if(!sub)break;
  }
  for(let s=0;s<5;s++){
   const w=mod(Number(sg)*c[s]);
   for(let k=0;k<=max;k++)S[s][k]=mod(S[s][k]+w*f[k]%P);
  }
 }
 return S.map((row,s)=>row.map(z=>mod((s%2?1:-1)*2**s*z)*pow(t,-s)%P*inv(Q)%P));
}
function coeffLagrange(vals,x){
 let out=Array(x.length).fill(0);
 for(let i=0;i<x.length;i++){
  let b=[1],d=1;
  for(let j=0;j<x.length;j++)if(j!==i){
   b=[...Array(b.length+1)].map((_,k)=>mod((b[k-1]??0)-(b[k]??0)*x[j]));
   d=d*mod(x[i]-x[j])%P;
  }
  const t=vals[i]*inv(d)%P;
  out=out.map((v,k)=>mod(v+b[k]*t));
 }
 return out;
}
const Xs=[[1000n,1000n,1000n,1000n],[2000n,3000n,4000n,1000n],[4000n,1000n,2000n,1000n]];
function anchors(){
 const nodes=[1,2,3,4,5,6,7].map(j=>j*inv(8)%P),nex=2*inv(9)%P;
 for(const X of Xs){
  const V=leadingAll(X,[0,1,2,3,4,5,6,7]),samples=nodes.map((_,j)=>fullCompactGrid(X,[j+1,8],7));
  const extra=fullCompactGrid(X,[2,9],7);
  const [_,a,d]=oldAB(X,0n),J=mreduce(d)*inv(mreduce(a))%P;
  let controls=0;
  for(let s=0;s<5;s++)for(let k=0;k<=7;k++){
   const poly=coeffLagrange(samples.map(g=>g[s][k]),nodes),n=s+k-1;
   if(!eligible(s,k)){
    if(V[k][s]||((s+k>0)&&poly.some(z=>z)))throw ['ineligible compact sector nonzero',X,s,k,poly];
   }else{
    const val=mreduce(V[k][s])*pow(mreduce(a),-8)%P*pow(J,-n)%P;
    if(val!==poly[n]||poly.slice(0,n).some(z=>z))throw ['compact minimal coefficient mismatch',X,s,k,val,poly];
    controls++;
   }
   const e=poly.reduce((z,v,p)=>mod(z+v*pow(nex,p)),0);
   if(e!==extra[s][k])throw ['heldout compact Grid q',X,s,k,e,extra[s][k]];
  }
  console.log('full leading scan independent deletion/Wick anchors',P,X.map(String),controls);
 }
}

const fs=require('node:fs'),crypto=require('node:crypto');
const mode=process.argv[2]??'check';
if(mode==='check'){
 anchors();
 const t=Date.now();for(let j=0;j<24;j++)leadingAll(Xs[j%3],[1,2,3,4]);
 console.log('direct old deletion production benchmark ms/node',(Date.now()-t)/24);
}else if(mode==='slice'){
 const ix=Number(process.argv[3]),fn=process.argv[4];if(ix<0||ix>7||ix%1||!fn)throw 'usage slice i path';
 const d=[],t=Date.now();
 for(let j=0;j<512;j++){
  const X=[BigInt(ix),BigInt(j>>6),BigInt((j>>3)%8),BigInt(j%8)];
  d.push(leadingAll(X,[1,2,3,4]).map(r=>r.map(z=>z.toString(36))));
 }
 const raw=JSON.stringify(d);fs.writeFileSync(fn+'.tmp',raw);fs.renameSync(fn+'.tmp',fn);
 console.log('lead source k1..4 slab',ix,raw.length,crypto.createHash('sha256').update(raw).digest('hex'),Date.now()-t);
}else throw 'unknown mode';

