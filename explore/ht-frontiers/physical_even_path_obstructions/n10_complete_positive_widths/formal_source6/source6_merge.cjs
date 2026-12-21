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

function wickSix(V,y0,y1,factor){
 pid++;
 function haf(mask){
  if(!mask)return 1n;if(intticks[mask]===pid)return vals[mask];
  const bb=mask&(-mask),i=31-Math.clz32(bb),rest=mask^bb;let out=0n;
  for(let r=rest;r;r&=r-1){const t=r&(-r),k=31-Math.clz32(t);out+=V[i][k]*haf(rest^t);}
  intticks[mask]=pid;return vals[mask]=out;
 }
 const f=Array(7),deg=6;let total=0n;
 for(const [src,mr,sg,mask] of mset){
  const H=factor*haf(mask);if(!H)continue;
  f.fill(0n);f[0]=1n;let j=0;
  for(const i of src)for(let k=Math.min(++j,deg);k>=0;k--)f[k]=y0[i]*f[k]+(k?y1[i]*f[k-1]:0n);
  total+=sg*H*f[deg];
 }
 return total;
}
function b6raw(X,b){
 const [D,a,d,V,h]=oldAB(X,b);
 const y0=h.map((v,i)=>i===E?d:BigInt(flow[i])*D+v),y1=h.map((v,i)=>i===E?a:-b*v);
 const T=wickSix(V,y0,y1,-b*a),den=b*D**5n;
 if(T%den)throw 's0 D5 formal divisibility';
 return T/den;
}
function Bs(X,ext=false){
 const u=b6raw(X,1n),v=b6raw(X,2n);
 if(v%32n)throw 's0 at b=2 fails b5';
 const b6=v/32n-u,b5=2n*u-v/32n;
 if(ext&&b6raw(X,3n)!==3n**5n*b5+3n**6n*b6)throw 's0 heldout b=3';
 return [b5,b6];
}
function halfCompactAnchor(X,B){
 const [D,a,d,V,h]=oldAB(X,0n),fac=2n*a*d;
 const U=V.map((row,i)=>row.map((v,j)=>2n*d*v-h[i]*h[j]));
 const y0=h.map((v,i)=>i===E?d*d:fac*BigInt(flow[i])+d*v),y1=h.map((v,i)=>i===E?a*d:-a*v);
 const T=wickSix(U,y0,y1,-2n);
 const [b5,b6]=B;
 if(T*64n*a**3n*d**6n!==(d*b5+a*b6)*fac**12n)throw ['wrong independent compact half-return phase or normalization',X];
 const formal=720n*a*b6+180n*d*b5,phys=720n*a*b6+300n*d*b5;
 // Independently compare Beta degree-5/6 components against the same C5,C6
 // compact densities at r=0 or r=1, using exact cleared common a^(7/2)d^7.
 if(formal!==900n*d*b5+720n*(a*b6-d*b5)||phys!==1020n*d*b5+720n*(a*b6-d*b5))throw 'formal Beta normalization';
 return [formal,phys];
}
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

const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib'),crypto=require('node:crypto');
const dir=process.argv[2]??'.';
const grid=[0,1,2,3,4,5,6,7].flatMap(i=>JSON.parse(fs.readFileSync(path.join(dir,"slab_"+i+".json"),'utf8')).map(r=>r.map(parse36)));
if(grid.length!==4096)throw 'signed formal lattice is incomplete';
const B=[0,1].map(j=>interp4(grid.map(row=>row[j])));
const O=oldDetControls(),A6=detPowers(O.a,O.d,6),A5D=detPowers(O.a,O.d,5);
const P=Array(14**4).fill(0n),lhs=[A5D,A6],wt=[180n,720n],N6=1000n**6n;
for(let k=0;k<2;k++)for(const [i,w] of to14(B[k]))for(const [j,d] of lhs[k])P[i+j]+=wt[k]*N6*w*d;
for(const X of [[1n,1n,1n,1n],[8n,2n,5n,9n],[1000n,1000n,1000n,1000n]]){
 const raw=Bs(X,true),[p0,p1]=halfCompactAnchor(X,raw),[_,a]=oldAB(X,0n);
 if(evaluate(P,X)!==N6*a**5n*p0)throw ['direct formal compact P_* check',X];
}
const bin=Array.from({length:14},(_,k)=>choose(13,k));
const Lc=25740n,sc=Lc**4n,t=Array.from({length:14},(_,k)=>9n**BigInt(k)*(Lc/bin[k]));
const a0=O.af,d0=O.df,A0=O.aa.map((v,i)=>v*9n**BigInt(digs(i,2).reduce((a,b)=>a+b,0))),D1=O.dd.map((v,i)=>v*9n**BigInt(digs(i,2).reduce((a,b)=>a+b,0)));
const P0=P.map((x,i)=>x*digs(i,14).reduce((s,j)=>s*t[j],1n));
const Q={P:P0.map(x=>x.toString(36)),scale:String(sc),a0:String(a0),d0:String(d0),A0:A0.map(String),D1:D1.map(String),sourcePower:0,sourceReference:1000};
const raw=JSON.stringify(Q),hh=crypto.createHash('sha256').update(raw).digest('hex');
fs.writeFileSync(path.join(dir,'source_compact_0.json.gz'),zlib.gzipSync(raw,{level:7}));
console.log('FORMAL R0 SOURCE6 COMPACT',raw.length,hh);
if(process.argv[3]){
 const D=process.argv[3],q=JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(D,'pure_lambda','source_compact_6.json.gz')))),
       full=q.P.map(parse36),qs=BigInt(q.scale),den=9n**52n*qs;
 const Xs=[[1n,1n,1n,1n],[3n,2n,5n,4n],[7n,7n,7n,7n]];
 const Num=[5n,7n,9n,11n,13n,15n,17n].reduce((a,b)=>a*b,1n),De=2n**7n;
 for(const X of Xs){
  const data=JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(D,'lambda_slab_'+X[0]+'.json.gz'))));
  const row=data[Number(X[1]*64n+X[2]*8n+X[3])];
  const b5=parse36(row[5][6]),b6=parse36(row[6][6]),[_,a,d]=oldAB(X,0n);
  const Xw=X.map(x=>bin.map((k,j)=>k*x**BigInt(j)*9n**BigInt(13-j)));
  const v=full.reduce((p,z,i)=>p+z*digs(i,14).reduce((u,j,k)=>u*Xw[k][j],1n),0n);
  if(v*Num!==N6*a**5n*(300n*d*b5+720n*a*b6)*den*De)throw ['independent actual r1 complete normalization anchor',X];
 }
 console.log('ACTUAL r=1 PURE SOURCE6 NORMALIZATION ANCHORS 3/3');
}
}
