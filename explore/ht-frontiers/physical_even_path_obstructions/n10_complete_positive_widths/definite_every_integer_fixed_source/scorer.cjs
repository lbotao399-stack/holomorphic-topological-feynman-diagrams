const PRIME=Number(process.env.EVEN_PROBE_PRIME||1000003);
const lo=Number(process.argv[3]||1), hi=Number(process.argv[4]||lo);
const ZVALUES=Array.from({length:hi-lo+1},(_,i)=>lo+i);
const FULLCHECK=process.argv[5]==='check';
const OUTPUT=o=>console.log(JSON.stringify(o.Q??o));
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

const DM=3628800n;
const factB=Array.from({length:24},(_,k)=>Array.from({length:k},(_,j)=>BigInt(j+1)).reduce((a,b)=>a*b,1n));
const signedMin=minors.map(([j,k,v,mask])=>[j,BigInt(v>P/2?v-P:v),mask]);
const BC=cc.map(v=>v.map(BigInt));
const pop=new Uint8Array(65536);for(let j=1;j<65536;j++)pop[j]=pop[j>>1]+(j&1);
const now=()=>Date.now();
function exDiv(a,b){const q=a/b;if(q*b!==a)throw ['non-exact quotient',a.toString(),b.toString()];return q}
function dot(a,b){let r=0n;for(let i=0;i<a.length;i++)if(a[i]&&b[i])r+=a[i]*b[i];return r}
function matRaw(xs){
 const Wids=[X,Y,7,12],W=Object.fromEntries(Wids.map((v,i)=>[v,xs[i]]));
 return Array.from({length:8},(_,i)=>Array.from({length:8},(_,k)=>{
   let t=0n;for(let j=0;j<17;j++)if(j!==E) t+=(W[j]??(I2.has(j)||j===16?1000n:1n))*BC[j][i]*BC[j][k];
   return t;
 }));
}
function fractionFreeAdj(A){
 const n=A.length,Q=A.map((r,i)=>r.concat(Array.from({length:n},(_,j)=>i===j?1n:0n)));let prev=1n;
 for(let k=0;k<n;k++){
  const p=Q[k][k];if(!p)throw "bad positive old pivot";
  for(let i=0;i<n;i++)if(i!==k){
   const x=Q[i][k];for(let j=0;j<2*n;j++)if(j!==k)Q[i][j]=exDiv(p*Q[i][j]-x*Q[k][j],prev);Q[i][k]=0n;
  }
  prev=p;
 }
 const a=prev,adj=Q.map(r=>r.slice(n));
 if(Q.some((r,i)=>r.slice(0,n).some((x,j)=>x!==(i===j?a:0n))))throw "bareiss final";
 if(A.some((r,i)=>adj[0].some((_,j)=>r.reduce((s,x,k)=>s+x*adj[k][j],0n)!==(i===j?a:0n))))throw "adj check";
 return [a,adj];
}
function deleteData(xs){
 const [a,U]=fractionFreeAdj(matRaw(xs)), t=U.map(r=>dot(r,BC[E])),d=dot(t,BC[E]);
 const V=U.map((r,i)=>r.map((v,j)=>exDiv(d*v-t[i]*t[j],a)));
 const forms=W=>{const h=BC.slice(0,16).map(v=>W.map(r=>dot(r,v)));return h.map(v=>BC.slice(0,16).map(u=>dot(u,v)));};
 const k0=forms(U),k1=forms(V);if(k1[E].some(x=>x))throw "return adjugate invariance";
 return {a,d,k0,k1,h:k0[E]};
}
function conv(a,b){
 const r=Array(9).fill(0n);
 for(let i=0;i<9;i++)for(let j=0;j<9-i;j++)r[i+j]+=a[i]*b[j];
 return r;
}
const RS=Array.from({length:8},(_,i)=>i+1);
const moment=RS.map(r=>{
 let a=Array.from({length:9},(_,j)=>1000n**BigInt(j)*exDiv(DM,factB[j]));
 const u=Array.from({length:9},(_,j)=>exDiv(DM,factB[j+1]));
 for(let j=0;j<2*r;j++)a=conv(a,u);
 return a.map((v,j)=>exDiv(v*factB[j],DM**BigInt(2*r)));
});
const falling=RS.map(r=>{const a=[1n];for(let j=0;j<4;j++)a.push(a[j]*BigInt(2*(r-j)));return a});
function allAt(o,b){
 const {a,d,k0,k1,h}=o,D=a+b*d;
 const K=k0.map((r,i)=>r.map((x,j)=>x+b*k1[i][j]));
 const beta=h.map((x,i)=>i===E?a:-b*x);
 const alp=h.map((x,i)=>i===E?d:x+BigInt(flow[i])*D);
 const H=new Array(65536);H[0]=[1n];
 function mark(mask){
  if(H[mask])return H[mask];
  const bt=mask&-mask,i=31-Math.clz32(bt),R=mask^bt,m=pop[mask]>>1,odd=pop[mask]&1;
  const f=Array(m+1).fill(0n),t=mark(R);
  for(let j=0;j<=m;j++)f[j]=odd?beta[i]*t[j]:j?beta[i]*t[j-1]:0n;
  for(let bits=R;bits;bits&=bits-1){
   const v=bits&-bits,j=31-Math.clz32(v),u=mark(R^v),c=K[i][j];
   if(c)for(let l=0;l<m;l++)f[l]+=c*u[l];
  }
  return H[mask]=f;
 }
 const L=Array.from({length:5},()=>Array(9).fill(0n)),f=Array(9).fill(0n);
 for(const [curr,sgn,mask] of signedMin){
  const g=mark(mask);
  f.fill(0n);f[0]=1n;let t=0;
  for(const i of curr){for(let j=++t;j>=0;j--)f[j]=alp[i]*f[j]+(j?beta[i]*f[j-1]:0n);}
  for(let l=0;l<=4;l++){
   const c=sgn*g[l];if(c){for(let k=0;k<=8;k++)L[l][k]+=c*f[k];}
  }
 }
 for(let l=0;l<=4;l++)for(let k=9-2*l;k<=8;k++)if(L[l][k])throw "signed source degree";
 const D5=D**5n;
 return RS.map((r,i)=>{
  let total=0n,s=Math.min(4,r);
  for(let l=0;l<=s;l++){
   const ml=L[l].reduce((z,x,k)=>z+x*moment[i][k],0n);
   const u=exDiv(ml,b**BigInt(l))*a**BigInt(s-l)*falling[i][l];
   total+=l%2?-u:u;
  }
  return exDiv(total,D5);
 });
}
function interpInteger(vals){
 vals=vals.slice();const coeff=Array(7).fill(0n);let B=[1n];
 for(let k=0;k<=6;k++){
  const q=720n/factB[k]*vals[0];for(let j=0;j<B.length;j++)coeff[j]+=q*B[j];
  vals=vals.slice(1).map((v,j)=>v-vals[j]);
  const Q=Array(B.length+1).fill(0n);for(let j=0;j<B.length;j++){Q[j]-=BigInt(k+1)*B[j];Q[j+1]+=B[j];}B=Q;
 }
 return coeff.map(x=>exDiv(x,720n));
}

const fs=require("node:fs"),crypto=require("node:crypto");
const sourceSHA=crypto.createHash("sha256").update(fs.readFileSync(__filename)).digest("hex");
function sample(oldp,held){
 if(oldp.length!==4)throw "bad four-width input";
 const tt=now(),o=deleteData(oldp),values=[],bt=[];
 for(let j=1n;j<=7n;j++){const st=now();values.push(allAt(o,j));bt.push(now()-st);}
 const q=RS.map((_,i)=>interpInteger(values.map(v=>v[i])));
 for(const b of held){const st=now(),hv=allAt(o,b);
  if(q.some((Q,i)=>Q.reduceRight((v,x)=>v*b+x,0n)!==hv[i]))throw ['held-out b mismatch',String(b),oldp.map(String)];bt.push(now()-st);}
 return {old:oldp.map(String),a:String(o.a),d:String(o.d),ms:now()-tt,bms:bt,heldB:held.map(String),qpBits:q.map(v=>Math.max(...v.map(x=>(x<0n?-x:x).toString(2).length))),qRScaledByCube:q.map(v=>v.map(String))};
}
const mode=process.argv[2]||"probe";
function coord(idx){return [1331,121,11,1].map(t=>BigInt(Math.floor(idx/t)%11));}
if(mode==="probe"){
 const old=(process.argv[3]??"1,1,1,1").split(",").map(BigInt);
 const holds=(process.argv[4]??"8,13,67").split(",").map(BigInt);
 console.log(JSON.stringify({p:P,...sample(old,holds)}));
} else if(mode==="grid"){
 const shard=Number(process.argv[3]),count=Number(process.argv[4]),file=process.argv[5];
 if(!file||!Number.isInteger(shard)||!Number.isInteger(count)||shard<0||shard>=count)throw "grid args";
 const info={kind:"header",version:"definite-even-11grid-r1-8-v1",sourceSHA,shard,count,N:14641,side:11,cubeScale:String(DM),sourceXi:1000,g0:1};
 let fd=fs.openSync(file,"a+"),size=fs.fstatSync(fd).size,at=0,lastComplete=0,next=shard,foundHeader=false;
 const buffer=Buffer.alloc(1<<20);let pending="";
 function checkLine(l,writeComplete){
  if(!foundHeader){
    if(l!==JSON.stringify(info))throw "different grid header/config (not a compatible resume)";
    foundHeader=true;
  }else{
    const row=JSON.parse(l);if(row.index!==next||row.old.join(",")!==coord(next).map(String).join(",")||row.qRScaledByCube.length!==8)throw ['bad resume index',row.index,next];
    next+=count;
  }
  lastComplete+=Buffer.byteLength(l)+1;
 }
 while(at<size){
  const l=fs.readSync(fd,buffer,0,Math.min(buffer.length,size-at),at);if(l<=0)throw "short read";
  at+=l;pending+=buffer.toString("utf8",0,l);
  let j;while((j=pending.indexOf("\n"))>=0){const ln=pending.slice(0,j);pending=pending.slice(j+1);checkLine(ln);}
 }
 if(lastComplete<size){fs.ftruncateSync(fd,lastComplete);console.log(JSON.stringify({truncated_partial_row:size-lastComplete}));}
 if(!foundHeader){fs.writeSync(fd,JSON.stringify(info)+"\n");fs.fsyncSync(fd);next=shard;}
 const start=Date.now(),init=next;let seen=0;
 console.log(JSON.stringify({kind:"start",file,shard,count,index:next,utc:new Date().toISOString(),sourceSHA}));
 for(let idx=next;idx<14641;idx+=count){
  const hold=(idx%101===0||idx===14640)?[8n,BigInt(9+((idx*433+19)%83)),BigInt(97+((idx*829+31)%97))]:[];
  const row={index:idx,...sample(coord(idx),hold)};
  fs.writeSync(fd,JSON.stringify(row)+"\n");
  if((++seen)%64===0){
    fs.fsyncSync(fd);
    const rss=process.memoryUsage().rss;
    console.log(JSON.stringify({kind:"checkpoint",shard,idx,seen,from:init,elapsedMs:Date.now()-start,rowMs:row.ms,utc:new Date().toISOString(),rss}));
    if(rss>384*1024*1024)throw "384 MiB RSS hard checkpoint limit exceeded";
  }
 }
 fs.fsyncSync(fd);fs.closeSync(fd);
 console.log(JSON.stringify({kind:"done",shard,seen,from:init,elapsedMs:Date.now()-start,utc:new Date().toISOString()}));
}else throw "unknown scorer mode";

