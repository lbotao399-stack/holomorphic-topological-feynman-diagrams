const PRIME=Number(process.argv[2]||1000003);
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
const mom=Array.from({length:9},(_,k)=>{
 let s=0;for(let j=0;j<=k;j++)s=mod(s+choose[k][j]*pow(1000,k-j)%P*mod(pow(2,j+2)-2)%P*inv((j+1)*(j+2)%P));return s;
});
const ht=new Float64Array(65536), tick=new Int32Array(65536);let epoch=0;
function bsum(x,y,b){
 const U=det(M(x,y,b),true);if(!U)return null;
 const [D,A]=U,K=Array.from({length:16},()=>Array(16).fill(0)),hh=[], vv=[], yy=[];
 const J=form(A,E,E), Q=mod(1-b*J);
 for(let j=0;j<16;j++){
  hh[j]=form(A,j,E);
  vv[j]=j===E?Q:mod(-b*hh[j]);
  yy[j]=j===E?[J,Q]:[mod(flow[j]+hh[j]),mod(-b*hh[j])];
  for(let k=j+1;k<16;k++)K[j][k]=K[k][j]=form(A,j,k);
 }
 const qq=mod(-b*Q);epoch++;
 function haf(mask){
  if(!mask)return 1;if(tick[mask]===epoch)return ht[mask];
  const first=mask&(-mask),i=31-Math.clz32(first),rest=mask^first;let a=0;
  for(let m=rest;m;m&=m-1){const bb=m&(-m),j=31-Math.clz32(bb);a=(a+K[i][j]*haf(rest^bb))%P}
  tick[mask]=epoch;return ht[mask]=a;
 }
 let sum=0,f=Array(9).fill(0);
 for(const [src,mr,d,mark] of minors){
  let H=qq*haf(mark)%P;
  for(let i=0;i<8;i++){
   const m1=mr[i], a=2*vv[m1]%P;
   if(a)for(let j=i+1;j<8;j++){const m2=mr[j];H=(H+a*vv[m2]%P*haf(mark^(1<<m1)^(1<<m2)))%P;}
  }
  if(!H)continue;
  f.fill(0);f[0]=1;let k=0;
  for(const j of src){let [a,c]=yy[j];for(let t=++k;t>=0;t--)f[t]=(a*f[t]+(t?c*f[t-1]:0))%P}
  let ss=0;for(let j=0;j<9;j++)ss=(ss+f[j]*mom[j])%P;
  sum=(sum+H*d%P*ss)%P;
 }
 return sum*pow(D,8)%P*inv(b)%P;
}
function value(c,x){let r=0;for(let i=c.length-1;i>=0;i--)r=(r*x+c[i])%P;return r}
function interp(samples){
 let G=[],prod=[1];
 for(const [x,y] of samples){
  const a=mod(y-value(G,x))*inv(value(prod,x))%P;
  G.push(0);for(let j=0;j<prod.length;j++)G[j]=(G[j]+a*prod[j])%P;
  prod.push(0);for(let j=prod.length-1;j>=0;j--)prod[j]=mod((j?prod[j-1]:0)-x*prod[j]);
 }return G;
}

const pop=new Uint8Array(65536);
for(let j=1;j<65536;j++)pop[j]=pop[j>>1]+(j&1);
const dataH=new Uint32Array(65536*5), seenH=new Uint32Array(65536);let Hepoch=0;
const Rs=Array.from({length:11},(_,i)=>i+1);
function polyMul8(a,b){
 const c=new Uint32Array(9);
 for(let i=0;i<=8;i++)if(a[i])for(let j=0;j<=8-i;j++)if(b[j])c[i+j]=(c[i+j]+a[i]*b[j])%P;
 return c;
}
const u0=Array.from({length:9},(_,j)=>inv(fact[j+1]));
const exp0=Array.from({length:9},(_,j)=>pow(1000,j)*inv(fact[j])%P);
const momR=Rs.map(r=>{let a=exp0;for(let j=0;j<2*r;j++)a=polyMul8(a,u0);return a.map((x,k)=>x*fact[k]%P)});
if(mom.some((x,j)=>x!==momR[0][j]))throw 'r1 moments';
const ffR=Rs.map(r=>{let a=[1];for(let j=0;j<4;j++)a.push(a[j]*mod(-2*(r-j))%P);return a});
function compactPoint(x,y,z,w=1){
 const R=det(M(x,y,0,z,w),true);if(!R)throw 'bad deletion node';
 const [a,A]=R,K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>form(A,i,j)));
 const J=K[E][E],d=a*J%P;if(!d)throw 'bad contraction node';
 const h0=K.map(v=>v[E]);return {a,d,J,invJ:inv(J),h0,K};
}
function oldData(o,s){
 const Q0=mod(1-s);if(!s||!Q0)throw 'invalid compact node';
 const th=s*o.invJ%P;
 const K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>mod(o.K[i][j]-th*o.h0[i]%P*o.h0[j])));
 const beta=o.h0.map((h,j)=>j===E?Q0:mod(-th*h));
 const alp=o.h0.map((h,j)=>j===E?Q0*o.J%P:mod(flow[j]+Q0*h));
 return {Q0,th,K,beta,alp};
}
function grouped(o,s,check=false){
 const {Q0,th,K,beta,alp}=oldData(o,s);Hepoch++;
 function H(mask){
  let q=mask*5;if(seenH[mask]===Hepoch)return q;
  seenH[mask]=Hepoch;
  if(!mask){dataH[0]=1;return 0;}
  const p=pop[mask],odd=p&1,m=p>>1;
  const bb=mask&-mask,i=31-Math.clz32(bb),rest=mask^bb;
  const R=H(rest);
  for(let j=0;j<=m;j++)dataH[q+j]=odd?(beta[i]*dataH[R+j])%P:(j?beta[i]*dataH[R+j-1]%P:0);
  for(let rem=rest;rem;rem&=rem-1){
   const bt=rem&-rem,j=31-Math.clz32(bt);
   const base=H(rest^bt),c=K[i][j];if(!c)continue;
   for(let l=0;l<m;l++)dataH[q+l]=(dataH[q+l]+c*dataH[base+l])%P;
  }
  return q;
 }
 const L=Array.from({length:5},()=>Array(9).fill(0));
 const f=Array(9).fill(0);
 for(const [src,,sign,mark] of minors){
  const q=H(mark);
  f.fill(0);f[0]=1;let t=0;
  for(const j of src){
   const a=alp[j],b=beta[j];
   for(let k=++t;k>=0;k--)f[k]=(a*f[k]+(k?b*f[k-1]:0))%P;
  }
  for(let j=0;j<=4;j++){
   const d=sign*dataH[q+j]%P;if(!d)continue;
   for(let k=0;k<=8;k++)L[j][k]=(L[j][k]+d*f[k])%P;
  }
 }
 if(check) for(let j=0;j<=4;j++)for(let k=9-2*j;k<=8;k++)if(L[j][k])throw ['stack cancellation',s,j,k,L[j][k]];
 const pn=[];for(let j=0,h=inv(Q0),iv=inv(th);j<=4;j++,h=h*iv%P)pn.push(h);
 return Rs.map((r,i)=>{
  let v=0;
  for(let j=0;j<=4;j++){
   let a=0;for(let k=0;k<=8;k++)a=(a+L[j][k]*momR[i][k])%P;
   v=(v+a*pn[j]%P*ffR[i][j])%P;
  }return v;
 });
}
function rawCount(o,s,r){
 const {Q0,th,K,beta,alp}=oldData(o,s),mom=momR[r-1],qq=mod(-th),cache=new Map;
 function hh(S,n){
  if(!S){if(n&1)return 0;let a=1;for(let j=n-1;j>=1;j-=2)a=a*j%P*qq%P;return a;}
  const E=S+65536*n;
  if(cache.has(E))return cache.get(E);
  const a=S&-S,i=31-Math.clz32(a),rest=S^a;
  let total=n?n*beta[i]%P*hh(rest,n-1)%P:0;
  for(let ss=rest;ss;ss&=ss-1){const bb=ss&-ss,j=31-Math.clz32(bb);total=(total+K[i][j]*hh(rest^bb,n))%P}
  cache.set(E,total);return total;
 }
 let total=0,f=Array(9).fill(0);
 for(const [src,,s,mask] of minors){
  const h=hh(mask,2*r);if(!h)continue;
  f.fill(0);f[0]=1;let k=0;
  for(const j of src){for(let t=++k;t>=0;t--)f[t]=(alp[j]*f[t]+(t?beta[j]*f[t-1]:0))%P}
  let m=0;for(let j=0;j<=8;j++)m=(m+f[j]*mom[j])%P;
  total=(total+h*s%P*m)%P;
 }
 let den=pow(th,r)*Q0%P;
 for(let j=1;j<2*r;j+=2)den=den*j%P;
 return mod((r%2?-1:1)*total*inv(den));
}
function qR(r){let a=1;for(let j=0;j<=6;j++)a=a*mod(r+3*half+j)%P;return a}
function evalpoint(x,y,z){
 const o=compactPoint(x,y,z),start=Date.now();
 const points=Array.from({length:9},(_,i)=>i+2);
 const ray=points.map(s=>grouped(o,s,true));
 const res=Rs.map((r,i)=>{
  const p=interp(points.slice(0,7).map((s,j)=>[s,ray[j][i]]));
  for(let j=7;j<points.length;j++)if(value(p,points[j])!==ray[j][i])throw ['s degree',r,x,y,z];
  let t=0;for(let n=0;n<=6;n++){
   let q=fact[n];for(let j=n+1;j<=6;j++)q=q*mod(r+3*half+j)%P;
   t=(t+p[n]*q)%P;
  }return t*inv(o.d)%P;
 });
 const P7=interp(Rs.slice(0,8).map((r,j)=>[r,res[j]]));
 for(let j=8;j<Rs.length;j++)if(value(P7,Rs[j])!==res[j])throw ['r degree',x,y,z];
 if(x===1&&y===1&&z===1){const fp={1000003:702196,1000033:310011}[P];if(res[0]!==mod(-fp*qR(1)))throw ['positive germ Beta anchor',P,res[0]];}
 for(const [i,s] of [[0,2],[1,3],[2,4]]){
  Z=z;
  const b=s*o.invJ%P*inv(mod(1-s))%P;
  const Praw=bsum(x,y,b);
  if(ray[i][0]!==mod(-Praw*pow(mod(1-s),6)%P*pow(o.a,-8)))throw ['pinned r1 b comparator',x,y,z,s,ray[i][0],Praw];
  for(let r=2;r<=4;r++)if(ray[i][r-1]!==rawCount(o,s,r))throw ['recursive direct Hafnian comparator',r,s,x,y,z];
 }
 console.log(JSON.stringify({P,x,y,z,oldPoints:points.length,compactResultR1:res[0],degree7check:res.slice(-3),cpuTileMs:Date.now()-start}));
}
for(const pt of [[1,1,1],[2,3,4],[4,1,2]])evalpoint(...pt);
const o=compactPoint(2,3,4);
let now=Date.now(),ret=0;
for(let i=0;i<100;i++)ret^=grouped(o,i%9+2)[0];
console.log(JSON.stringify({P,per100CompactNodeMs:Date.now()-now,ret}));
