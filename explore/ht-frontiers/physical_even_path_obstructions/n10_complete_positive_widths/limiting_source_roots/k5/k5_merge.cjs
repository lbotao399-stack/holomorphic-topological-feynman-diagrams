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
function currentCoeff(src,y0,y1,k,forceReturn){
 const f=Array(k+1).fill(0n);f[0]=1n;let l=0;
 for(const i of src){
  const a=(i===E&&forceReturn)?0n:y0[i],b=(i===E&&forceReturn)?1n:y1[i];
  for(let j=Math.min(k,++l);j>=0;j--)f[j]=a*f[j]+(j?b*f[j-1]:0n);
 }
 return f[k];
}
function leadingAtDeletion(X,k){
 const [D,a,d,V,h]=oldAB(X,0n);
 const haf=hafFactory(V),aa=h.map((v,i)=>i===E?d:a*BigInt(flow[i])+v);
 const T=[0n,0n];
 for(const [src,mr,sg,mask] of mset){
  const R=src.includes(E),F=currentCoeff(src,aa,h,k,R)*sg;
  if(!F)continue;
  if(R)T[0]+=F*haf(mask);
  let H=0n;
  for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
   const u=mr[i],v=mr[j];if(!R&&u!==E&&v!==E)continue;
   H+=(u===E?1n:h[u])*(v===E?1n:h[v])*haf(mask^(1<<u)^(1<<v));
  }
  T[1]+=F*H;
 }
 return T.map((v,s)=>{
  const sign=(s+k)%2?-1n:1n;
  const z=sign*2n**BigInt(s)*v,den=a**BigInt(s+3);
  if(z%den)throw ['formal minimal coefficient has denominator',X,k,s];
  return z/den;
 });
}
function signedRb(X,b,k){
 const [D,a,d,V,h]=oldAB(X,b),haf=hafFactory(V),mark=h.map((v,i)=>i===E?a:-b*v);
 const y0=h.map((v,i)=>i===E?d:D*BigInt(flow[i])+v),y1=mark;
 const T=[0n,0n];
 for(const [src,mr,sg,mask] of mset){
  const F=currentCoeff(src,y0,y1,k,false)*sg, U=(-b*a)*haf(mask);
  let M=0n;
  for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
   const a=mr[i],c=mr[j];
   M+=2n*mark[a]*mark[c]*haf(mask^(1<<a)^(1<<c));
  }
  T[0]+=F*U;T[1]+=F*M;
 }
 const d0=b*D**5n;
 return T.map(v=>{if(v%d0)throw 's0/s1 signed divisibility';return v/d0;});
}
function anchor(X,k){
 const lo=leadingAtDeletion(X,k),fst=k-1,snd=k;
 const b1=signedRb(X,1n,k),b2=signedRb(X,2n,k),b3=signedRb(X,3n,k);
 const v0=[b1[0],b2[0]/2n**BigInt(fst),b3[0]/3n**BigInt(fst)];
 const b06=(v0[2]-2n*v0[1]+v0[0])/2n, b05=v0[1]-v0[0]-3n*b06,b04=v0[0]-b05-b06;
 const b16=b2[1]/2n**BigInt(snd)-b1[1], b15=b1[1]-b16;
 if(k!==5)throw 'anchors currently pinned to k5';
 if(lo[0]!==b04||lo[1]!==b15)throw ['direct leading versus independent b-polynomial mismatch',X,lo,b04,b15];
 const v=signedRb(X,8n,k);
 if(v[0]!==8n**4n*b04+8n**5n*b05+8n**6n*b06||v[1]!==8n**5n*b15+8n**6n*b16)throw 'independent b=8 check';
 const [_,a,d]=oldAB(X,0n),P=1000n**5n*(24n*lo[0]*a**4n*d**2n+120n*lo[1]*a**5n*d);
 return {X:X.map(String),s0:lo[0].toString(36),s1:lo[1].toString(36),p:P.toString(36),b8Heldout:true};
}
function higherAnchors(X){
 const [_,a,d]=oldAB(X,0n);
 const L6=leadingAtDeletion(X,6),L7=leadingAtDeletion(X,7);
 const U=signedRb(X,1n,6), V=signedRb(X,2n,6), E6=signedRb(X,8n,6);
 const b06=V[0]/32n-U[0],b05=U[0]-b06,b16=U[1];
 if(E6[0]!==8n**5n*b05+8n**6n*b06||E6[1]!==8n**6n*b16||
    L6[0]!==b05||L6[1]!==b16)throw ['k6 direct slope mismatch',X];
 const r0=720n*a*b06+180n*d*b05,r1=720n*a*(b06+b16)+300n*d*b05;
 if(r1-r0!==120n*d*L6[0]+720n*a*L6[1])throw ['k6 independent formal S6 slope mismatch',X];
 const U7=signedRb(X,1n,7),V7=signedRb(X,8n,7);
 if(U7[0]!==L7[0]||V7[0]!==8n**6n*L7[0]||U7[1]||V7[1]||L7[1])throw ['k7 anchor or mixed sector cap',X];
 return {r6slope: (a**5n*1000n**6n*(r1-r0)).toString(36),r7:(720n*a**6n*1000n**7n*L7[0]).toString(36)};
}
const Xs=[[1n,1n,1n,1n],[8n,2n,5n,9n],[1000n,1000n,1000n,1000n]];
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

const fs=require('node:fs'),crypto=require('node:crypto'),path=require('node:path'),zlib=require('node:zlib');
const dir=process.argv[2]??'.';
const raw=Array.from({length:8},(_,i)=>JSON.parse(fs.readFileSync(path.join(dir,'slab_'+i+'.json'),'utf8'))).flat().map(q=>q.map(parse36));
if(raw.length!==4096)throw 'incomplete source k5 old lattice';
const [B0,B1]=[0,1].map(k=>interp4(raw.map(x=>x[k])));
const D=oldDetControls(),out=Array(14**4).fill(0n);
const kweight=[[B0,detPowers(D.a,D.d,4),24n],[B1,detPowers(D.a,D.d,5),120n]];
for(const [B,Q,w] of kweight)for(const [i,b] of to14(B))for(const [j,a] of Q)out[i+j]+=1000n**5n*w*b*a;
for(const X of Xs)if(evaluate(out,X)!==parse36(anchor(X,5).p))throw ['original heldout source k5 merge mismatch',X];
const C0=25740n,WW0=Array.from({length:14},(_,i)=>9n**BigInt(i)*(C0/choose(13,i)));
const Q={P:out.map((v,j)=>(v*digs(j,14).reduce((x,i)=>x*WW0[i],1n)).toString(36)),scale:String(C0**4n),a0:String(D.af),d0:String(D.df),
 A0:D.aa.map((v,i)=>String(v*9n**BigInt(digs(i,2).reduce((x,j)=>x+j,0)))),
 D1:D.dd.map((v,i)=>String(v*9n**BigInt(digs(i,2).reduce((x,j)=>x+j,0)))),sourcePower:0,sourceReference:1000};
const s=JSON.stringify(Q),p=path.join(dir,'source_compact_0.json.gz');
fs.writeFileSync(p,zlib.gzipSync(s,{level:7}));console.log('LEADING SOURCE K5 COMPACT',s.length,crypto.createHash('sha256').update(s).digest('hex'));
}
