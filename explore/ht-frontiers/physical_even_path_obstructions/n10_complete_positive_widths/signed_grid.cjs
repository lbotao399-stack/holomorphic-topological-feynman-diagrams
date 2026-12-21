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

const sourceScale=L;
{

const choose=(n,k)=>{let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
const H=8,N=4096,L=5040n;
const stir=[[1n]];
for(let k=1;k<H;k++){
 const p=stir[k-1],q=Array(k+1).fill(0n);
 for(let j=0;j<p.length;j++){q[j]-=BigInt(k-1)*p[j];q[j+1]+=p[j];}
 stir.push(q);
}
const fac=[1n];for(let t=1;t<H;t++)fac.push(fac[t-1]*BigInt(t));
const W=Array.from({length:H},(_,j)=>Array.from({length:H},(_,i)=>{
 let v=0n;
 for(let k=Math.max(i,j);k<H;k++)v+=(k-i)%2?-choose(k,i)*stir[k][j]*(L/fac[k]):choose(k,i)*stir[k][j]*(L/fac[k]);
 return v;
}));
function interp4(A){
 let a=A.slice();
 for(let axis=0;axis<4;axis++){
  const step=8**axis,block=8*step,temp=Array(N);
  for(let k=0;k<N;k+=block)for(let j=0;j<step;j++)for(let p=0;p<8;p++){
   let s=0n;for(let i=0;i<8;i++)s+=W[p][i]*a[k+j+i*step];
   temp[k+j+p*step]=s;
  }
  a=temp;
 }
 return a.map(x=>{if(x%(L**4n))throw 'not integer old monomial coefficient';return x/(L**4n)});
}
const betaScale=765765n;const beta=[90090n,12012n,3696n,2016n,1792n,2560n,6144n], bscale=765765n, momScale=1260n;
const bernScale=25740n, compactMeasure=9n**4n;
function digs(x,base,len=4){let a=[];for(let j=0;j<len;j++){a.unshift(x%base);x=Math.floor(x/base)}return a}
function ind(a,base){return a.reduce((p,x)=>p*base+x,0)}
function to14(arr,base=8){return arr.flatMap((v,i)=>v?[[ind(digs(i,base),14),v]]:[]);}
function multDet(a,b){
 const d=new Map();
 for(const [i,u] of a)for(const [j,v] of b)d.set(i+j,(d.get(i+j)||0n)+u*v);
 return Array.from(d).filter(q=>q[1]);
}
function detPowers(A,D,n){let t=[[0,1n]];for(let i=0;i<6;i++)t=multDet(t,i<n?A:D);return t;}
function mergeBPow(B,A,D){
 const out=Array(14**4).fill(0n);
 for(let n=0;n<7;n++){
  const T=detPowers(A,D,n),V=to14(B[n]).map(([i,x])=>[i,x*beta[n]]);
  for(const [i,v] of V)for(const [j,t] of T)out[i+j]+=v*t;
 }
 return out;
}
const fullScale=bernScale**4n*bscale*momScale;

function parse36(s){
 let i=s[0]==='-'?1:0,x=0n;
 for(;i<s.length;i++){
  const c=s.charCodeAt(i),p=(c<=57)?c-48:c-87;x=x*36n+BigInt(p);
 }
 return s[0]==='-'?-x:x;
}
function oldDetControls(){
 const aa=[],dd=[];
 for(let m=0;m<16;m++){
  const [D,a,d]=oldAB(digs(m,2).map(BigInt),0n);aa.push(a);dd.push(d);
 }
 const af=aa[0],df=dd[0];
 for(let k=0;k<4;k++)for(let i=0;i<16;i++)if(i&(1<<k)){
  aa[i]-=aa[i^(1<<k)];dd[i]-=dd[i^(1<<k)];
 }
 const a=aa.map((v,i)=>[ind(digs(i,2),14),v]),d=dd.map((v,i)=>[ind(digs(i,2),14),v]);
 return {af,df,aa,dd,a,d};
}
function evaluate(A,X){
 const powX=X.map(x=>Array.from({length:14},(_,j)=>x**BigInt(j)));
 let y=0n;
 for(let k=0;k<A.length;k++)if(A[k]){
  const I=digs(k,14);
  y+=A[k]*I.reduce((v,j,t)=>v*powX[t][j],1n);
 }
 return y;
}
function reconstruct(grid){
 if(grid.length!==8||grid.some(s=>s.length!==512))throw 'integer grid shape';
 const p=grid.flat().map(row=>row.map(parse36));
 const B=Array.from({length:7},(_,n)=>interp4(p.map(row=>row[n])));
 const D0=oldDetControls();
 const Q=mergeBPow(B,D0.a,D0.d),scale=betaScale*momScale;
 const Xs=[[1n,1n,1n,1n],[8n,2n,5n,9n],[1000n,1000n,1000n,1000n]];
 for(const X of Xs){
  const u=compactNumerator(X,1n);
  if(sourceScale*evaluate(Q,X)!==scale*u.scaledP)throw 'full polynomial direct compact arithmetic mismatch';
 }
 const Lc=25740n,mulX=Array.from({length:14},(_,n)=>9n**BigInt(n)*(Lc/choose(13,n)));
 const Qb=Q.map((v,k)=>v*digs(k,14).reduce((x,i)=>x*mulX[i],1n));
 const Scl=scale*Lc**4n;
 const A0=D0.aa.map((v,k)=>v*9n**BigInt(digs(k,2).reduce((a,b)=>a+b,0)));
 const D1=D0.dd.map((v,k)=>v*9n**BigInt(digs(k,2).reduce((a,b)=>a+b,0)));
 return {P:Qb,scale:Scl,a0:D0.af,d0:D0.df,A0,D1,msNote:'verified full Q at three fresh anchors'};
}


const fs=require('node:fs'),hash=x=>require('node:crypto').createHash('sha256').update(x).digest('hex');
const mode=process.argv[2]??'full';
if(mode==='spot'){
 if(process.argv.length!==7)throw 'usage: node replay.js spot X Y Z W';
 const X=process.argv.slice(3).map(BigInt);
 console.log(JSON.stringify({X:X.map(String),B:polyB(X,true).map(x=>x.toString(36))}));
 process.exit(0);
}
const grid=[];
if(mode==='grid'){
 const input=process.argv[3], buf=fs.readFileSync(input);
 const x=JSON.parse(input.endsWith('.gz')?require('node:zlib').gunzipSync(buf):buf),s=JSON.stringify(x);
 if(s.length!==2654078||hash(s)!=='c76dcbbbb2dd1d48b0b0660143a93637e5694884c6b85c1a790db4c3d1711835')throw 'canonical raw lattice hash mismatch';
 grid.push(...x);
}else if(mode==='full'){
 for(let x=0;x<8;x++){
  let slab=[];
  for(let j=0;j<512;j++){
   const t=[BigInt(x),BigInt(j>>6),BigInt((j>>3)%8),BigInt(j%8)];
   slab.push(polyB(t,j%64===0).map(q=>q.toString(36)));
  }
  grid.push(slab);
  console.log('raw exact slab complete',x,slab.length);
 }
}else throw 'mode must be spot, grid or full';
const q=JSON.stringify(grid);
if(q.length!==2654078||hash(q)!=='c76dcbbbb2dd1d48b0b0660143a93637e5694884c6b85c1a790db4c3d1711835')throw 'source reconstructed lattice hash mismatch';
const Q=reconstruct(grid);
const compact=JSON.stringify({P:Q.P.map(x=>x.toString(36)),scale:String(Q.scale),a0:String(Q.a0),d0:String(Q.d0),A0:Q.A0.map(String),D1:Q.D1.map(String)});
if(compact.length!==6620580||hash(compact)!=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')throw 'correct full compact tensor hash not rebuilt';
for(const [flag,data] of [['--emit',compact],['--emit-grid',JSON.stringify(grid)]]){
 const i=process.argv.indexOf(flag);if(i>=0){if(!process.argv[i+1])throw 'missing output path';fs.writeFileSync(process.argv[i+1],data);}
}
if(Q.P.filter(x=>x<0n).length!==32755||Q.P.filter(x=>x>0n).length!==5661)throw 'global control census';
{

const S=1n<<176n;const ZERO=[0n,0n],ONE=[S,S];
function fl(a,b){if(b<=0n)throw 'invalid floor denominator';let c=a/b;return (a<0n&&a%b!==0n)?c-1n:c;}
function ce(a,b){return -fl(-a,b);}
function ratio(a,b){if(b<0n){a=-a;b=-b;}return [fl(a*S,b),ce(a*S,b)];}
function add(x,y){return [x[0]+y[0],x[1]+y[1]]}
function sub(x,y){return [x[0]-y[1],x[1]-y[0]]}
function neg(x){return [-x[1],-x[0]]}
function mul(x,y){
 const [a,b]=x,[c,d]=y;let lo,hi;
 if(a>=0n&&c>=0n){lo=a*c;hi=b*d;}
 else if(a>=0n&&d<=0n){lo=b*c;hi=a*d;}
 else if(b<=0n&&c>=0n){lo=a*d;hi=b*c;}
 else if(b<=0n&&d<=0n){lo=b*d;hi=a*c;}
 else {const v=[a*c,a*d,b*c,b*d];lo=v.reduce((x,y)=>x<y?x:y);hi=v.reduce((x,y)=>x>y?x:y);}
 return [fl(lo,S),ce(hi,S)];
}
function inv(x){
 if(x[0]<=0n)throw 'reciprocal of nonpositive interval';
 return [fl(S*S,x[1]),ce(S*S,x[0])];
}
function ipow(x,n){if(n<0)return ipow(inv(x),-n);let y=ONE;while(n){if(n%2)y=mul(y,x);if(n>1)x=mul(x,x);n=Math.floor(n/2);}return y;}
function sqrtfloor(n){if(n<=0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function sqrti(x){if(x[0]<0n)throw 'negative sqrt interval';const q=sqrtfloor(x[0]*S),r=sqrtfloor(x[1]*S);return [q,r*r===x[1]*S?r:r+1n];}
function min(a,b){return a<b?a:b;}
function max(a,b){return a>b?a:b;}
const abs=x=>x<0n?-x:x;
function imaxabs(x){return max(abs(x[0]),abs(x[1]));}
function scaleInt(x,num,den){
 if(num<0n)return neg(scaleInt(x,-num,den));
 return [fl(x[0]*num,den),ce(x[1]*num,den)];
}
function choose(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;}
function ibinomNegative(num,den,k){let a=1n,b=1n;for(let i=0;i<k;i++){a*=-(num+BigInt(i)*den);b*=den*BigInt(i+1);}return ratio(a,b)}
const iScale=2**176;
function toReal(x){return x.map(y=>Number(y)/iScale)}
function digits(i,base){const a=[];for(let k=0;k<4;k++){a.unshift(i%base);i=Math.floor(i/base);}return a;}
function axisTransform(grid,dims,axis,T,n2){
 const step=dims.slice(axis+1).reduce((p,d)=>p*d,1),n=dims[axis],block=n*step,N=grid.length;
 let result=[];
 for(let b=0;b<N;b+=block)for(let j=0;j<n2;j++)for(let i=0;i<step;i++){
  let q=ZERO;
  for(let k=0;k<n;k++)q=add(q,mul(T[j][k],grid[b+i+k*step]));
  result.push(q);
 }
 return result;
}
const blossomCache=new Map();
function blossom(n, a,p){
 const key=n+":"+a+":"+p;
 if(blossomCache.has(key))return blossomCache.get(key);
 const den=2n**BigInt(p), l=BigInt(a), h=l+1n;
 const W=Array.from({length:n+1},(_,j)=>{
  let P=[1n];
  for(let i=0;i<n;i++){
   const t=i<n-j?l:h, q=den-t;
   P=[...Array(P.length+1)].map((_,k)=>(P[k]??0n)*q+(P[k-1]??0n)*t);
  }
  return P;
 });
 const out=[W,den**BigInt(n)];blossomCache.set(key,out);return out;
}
function restrictOne(A,n,axis,cell){
 const [a,p]=cell;
 if(p===0)return A;
 const [W,den]=blossom(n,a,p);
 const q=n+1,step=q**(3-axis),block=q*step,B=Array(A.length);
 for(let k=0;k<A.length;k+=block)for(let j=0;j<q;j++)for(let i=0;i<step;i++){
  let lo=0n,hi=0n;
  for(let m=0;m<q;m++){
   const f=A[k+i+m*step],w=W[j][m];
   lo+=f[0]*w;hi+=f[1]*w;
  }
  B[k+i+j*step]=[fl(lo,den),ce(hi,den)];
 }
 return B;
}
function restrict4(A,n,c){for(let i=0;i<4;i++)A=restrictOne(A,n,i,c[i]);return A;}
const momCache=new Map();
function moments(n,cell){
 const key=n+":"+cell[0]+":"+cell[1];
 if(momCache.has(key))return momCache.get(key);
 const [a,p]=cell, den=2n**BigInt(p),gap=den-BigInt(a),h=ratio(1n,den),root=sqrti(ratio(gap,den)),factor=mul(h,root);
 let M=[];
 if(gap===1n){
  let u=ratio(2n,BigInt(2*n+3));
  for(let i=0;i<=n;i++){
   M.push(mul(u,factor));
   if(i<n)u=scaleInt(u,BigInt(2*(n-i)),BigInt(2*(n-i)+1));
  }
 }else{
  const lam=ratio(1n,gap), fac=inv(sub(ONE,lam));
  for(let i=0;i<=n;i++){
   let u=ratio(1n,BigInt(n+1)),total=ZERO,c=ONE,ap=ONE;
   for(let k=1;k<=86;k++){
    c=k===1?ratio(1n,2n):scaleInt(c,BigInt(2*k-3),BigInt(2*k));
    ap=mul(ap,lam);
    u=scaleInt(u,BigInt(i+k),BigInt(n+k+1));
    const addend=mul(mul(c,ap),u);
    if(k<86)total=add(total,addend);
    else total=[total[0],total[1]+mul(addend,fac)[1]];
   }
   let v=sub(ratio(1n,BigInt(n+1)),total);
   if(v[0]<0n)v[0]=0n;
   M.push(mul(v,factor));
  }
 }
 momCache.set(key,M);return M;
}


function proveSignXY(P,cx,cy){
 const oa=cx[1]===0?null:blossom(13,...cx),ob=cy[1]===0?null:blossom(13,...cy);
 let A=P, den=1n;
 for(const [axis,O] of [[0,oa],[1,ob]]){
  if(O===null)continue;
  const [weights,b]=O;
  const n=14,s=n**(3-axis),q=s*n,B=Array(A.length);den*=b;
  for(let k=0;k<A.length;k+=q)for(let j=0;j<n;j++)for(let i=0;i<s;i++){
   let x=0n;for(let l=0;l<n;l++)x+=A[k+i+l*s]*weights[j][l];
   B[k+j*s+i]=x;
  }
  A=B;
 }
 let pos=0,neg=0,zero=0,mn=A[0],mx=A[0];
 for(const v of A){if(v>0n)pos++;else if(v<0n)neg++;else zero++;if(v<mn)mn=v;if(v>mx)mx=v;}
 return {pos,neg,zero,mn:String(mn),mx:String(mx),den:String(den),cx,cy};
}
const receipts=[[[0,3],[0,3]],[[0,3],[1,3]]].map(([x,y])=>proveSignXY(Q.P,x,y));
for(const r of receipts)if(r.neg!==38416||r.pos!==0||r.zero!==0||r.den!=='302231454903657293676544')throw 'negative-domain certificate';
console.log('ALL OLD XY SIGN BOXES PASS',receipts);
}}
