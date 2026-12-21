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

function makeWZGrid(src){
 const get=(z,w)=>src[64+8*z+w].map(parse36);
 const Qn=Array.from({length:7},(_,n)=>{
  const p=Array.from({length:64},(_,i)=>get(i>>3,i%8)[n]);
  const t=p.map((_,i)=>W[i>>3].reduce((r,x,j)=>r+x*p[8*j+(i%8)],0n));
  return t.map((_,i)=>{let q=W[i%8].reduce((r,x,j)=>r+x*t[8*(i>>3)+j],0n);if(q%(L*L))throw 'nonintegral joint 2D coefficient';return q/(L*L);});
 });
 const aa=[],dd=[];
 for(let q=0;q<4;q++){
  const [D,a,d]=oldAB([1n,1n,BigInt(q>>1),BigInt(q%2)],0n);aa.push(a);dd.push(d);
 }
 const a0=aa[0],d0=dd[0];
 for(let k=0;k<2;k++)for(let i=0;i<4;i++)if(i&(1<<k)){aa[i]-=aa[i^(1<<k)];dd[i]-=dd[i^(1<<k)];}
 const ap=aa.map((x,i)=>[14*(i>>1)+(i%2),x]),dp=dd.map((x,i)=>[14*(i>>1)+(i%2),x]);
 const q=Array(196).fill(0n);
 for(let n=0;n<7;n++){
  const z=detPowers(ap,dp,n);
  for(let i=0;i<64;i++)for(const [j,x] of z)q[14*(i>>3)+(i%8)+j]+=beta[n]*x*Qn[n][i];
 }
 for(const [z,w] of [[0n,0n],[1n,1n],[9n,13n]]){
  const lhs=q.reduce((r,x,i)=>r+x*z**BigInt(Math.floor(i/14))*w**BigInt(i%14),0n);
  if(lhs*sourceScale!==betaScale*momScale*compactNumerator([1n,1n,z,w]).scaledP)throw 'signed 2D compact anchor mismatch';
 }
 const mulX=Array.from({length:14},(_,n)=>9n**BigInt(n)*(bernScale/choose(13,n)));
 const P=q.map((x,i)=>x*mulX[Math.floor(i/14)]*mulX[i%14]);
 return {P,scale:betaScale*momScale*bernScale**2n,a0,d0,
 A0:aa.map((x,i)=>x*9n**BigInt((i>>1)+(i%2))),
 D1:dd.map((x,i)=>x*9n**BigInt((i>>1)+(i%2)))};
}

const src=Array(128);
for(let z=0;z<8;z++)for(let w=0;w<8;w++)
 src[64+8*z+w]=polyB([1n,1n,BigInt(z),BigInt(w)],(z+w)%3===0).map(x=>x.toString(36));
const Q=makeWZGrid(src);
const mn=Q.P.reduce((a,b)=>a<b?a:b),mx=Q.P.reduce((a,b)=>a>b?a:b);
if(Q.P.length!==196||Q.P.some(c=>c>=0n)||Q.scale!==639268261271640000n||
 String(mn)!=="-14212379226629665181784817410777692443245052840539237271390237567020484483430456169782592292979354946666453369830616524398607215785285982620515977694229082996294940105208888138440383656970277889093874738259736874087827125364910909798709895074322244544716800000"||String(mx)!=="-128447657997047109380692619244429982160099036568449893092823784359951517994557346461807128335522420756482531683672593075290983355812375232435788543509727622868111367004058048486490455818751739820953073977639357824471579126906259225481472000")throw 'incorrect full-domain signed controls';
console.log({controls:Q.P.length,strictlyNegative:Q.P.length,scale:String(Q.scale),min:String(mn),max:String(mx)});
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
function digits(i,base){const a=[];for(let k=0;k<2;k++){a.unshift(i%base);i=Math.floor(i/base);}return a;}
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
 const q=n+1,step=q**(1-axis),block=q*step,B=Array(A.length);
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
function restrict4(A,n,c){for(let i=0;i<2;i++)A=restrictOne(A,n,i,c[i]);return A;}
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

function dotWeight(A,degree,c){
 let a=A,d=[degree+1,degree+1];
 for(let axis=0;axis<2;axis++){
  a=axisTransform(a,d,axis,[moments(degree,c[axis])],1);d[axis]=1;
 }
 return a[0];
}
function minmax(A){
 let lo=A[0][0],hi=A[0][1];
 for(const x of A){lo=min(lo,x[0]);hi=max(hi,x[1]);}
 return [lo,hi];
}
function splitAxis(A,D){
 let axis=0,best=-1;
 for(let a=0;a<2;a++){
  const H=1<<(1-a);
  const [al,ah]=minmax(A),[dl,dh]=minmax(D);
  let e=0;
  for(let i=0;i<4;i++)if((i&H)===0){
   const da=imaxabs(sub(A[i|H],A[i])),dd=imaxabs(sub(D[i|H],D[i]));
   e=Math.max(e,8.5*Number(da)/Number(al+ah)+7*Number(dd)/Number(dl+dh));
  }
  if(e>best){axis=a;best=e;}
 }
 return axis;
}
function fden(a,d){return inv(mul(mul(ipow(a,8),sqrti(a)),ipow(d,7)));}
function binomTail(rho,K){
 const rhoI=[rho,rho];
 const term=mul(ibinomNegative(31n,2n,K+1),ipow(rhoI,K+1));
 const pos=(K+1)%2?neg(term):term;
 const r=scaleInt(rhoI,BigInt(33+2*K),BigInt(2*(K+2)));
 if(r[1]>=S)return null;
 return mul(pos,inv(sub(ONE,r)))[1];
}
const factors4=Array.from({length:4},(_,i)=>digits(i,2));
const flat=(ds,d)=>ds.reduce((p,a)=>p*d+a,0);
const ones16=Array(4).fill(ONE);
function mul1(P,n,Q){
 const d=n+2,dd=BigInt(n+1)**2n,R=Array.from({length:d**2},()=>ZERO);
 for(let i=0;i<P.length;i++){
  const I=digits(i,n+1);
  for(let j=0;j<4;j++){
   const J=factors4[j],k=flat(I.map((x,t)=>x+J[t]),d);
   let w=1n;for(let t=0;t<2;t++)w*=BigInt(J[t]?I[t]+1:n+1-I[t]);
   R[k]=add(R[k],scaleInt(mul(P[i],Q[j]),w,dd));
  }
 }
 return R;
}
function taylor(A,D,K){
 const C=Array.from({length:(K+1)**2},()=>ZERO);
 let O=[ONE];
 for(let k=0;k<=K;k++){
  let Q=O;
  for(let l=0;l<=K-k;l++){
   let R=Q;for(let d=k+l;d<K;d++)R=mul1(R,d,ones16);
   const coef=mul(ibinomNegative(17n,2n,k),ibinomNegative(7n,1n,l));
   for(let m=0;m<C.length;m++)C[m]=add(C[m],mul(R[m],coef));
   if(k+l<K)Q=mul1(Q,k+l,D);
  }
  if(k<K)O=mul1(O,k,A);
 }
 return C;
}
const PMcache=new Map();
function projMom(n,K,c){
 const key=[n,K,...c].join(':');
 if(PMcache.has(key))return PMcache.get(key);
 const M=moments(n+K,c),P=Array.from({length:K+1},(_,j)=>Array.from({length:n+1},(_,i)=>scaleInt(M[i+j],choose(n,i)*choose(K,j),choose(n+K,i+j))));
 PMcache.set(key,P);return P;
}
function dotProjection(P,C,n,K,c){
 let a=P, d=[n+1,n+1];
 for(let axis=0;axis<2;axis++){
  a=axisTransform(a,d,axis,projMom(n,K,c[axis]),K+1);d[axis]=K+1;
 }
 return a.reduce((s,x,i)=>add(s,mul(x,C[i])),ZERO);
}
function boundsForCell(A,D,P,c,n=13,cap=5){
 const a=restrict4(A,1,c),d=restrict4(D,1,c),p=restrict4(P,n,c);
 const Ar=minmax(a),Dr=minmax(d);
 const pp=dotWeight(p.map(x=>[max(x[0],0n),max(x[1],0n)]),n,c);
 const nn=dotWeight(p.map(x=>[max(-x[1],0n),max(-x[0],0n)]),n,c);
 const direct=sub(mul(pp,fden(Ar,Dr)),mul(nn,fden(Ar,Dr)));
 const axis=splitAxis(a,d);
 if(!cap)return {bounds:direct,axis,mode:0};
 const abar=(Ar[0]+Ar[1])/2n,dbar=(Dr[0]+Dr[1])/2n;
 const a0=[abar,abar],d0=[dbar,dbar];
 const AI=inv(a0),DI=inv(d0),Ac=a.map(v=>sub(mul(v,AI),ONE)),Dc=d.map(v=>sub(mul(v,DI),ONE));
 const rho=max(...[Ac,Dc].map(T=>T.reduce((v,x)=>max(v,imaxabs(x)),0n)));
 const iv=fden(a0,d0);
 const M=[pp[0]+nn[0],pp[1]+nn[1]];
 let K=null,tail=null;
 for(let k=2;k<=cap;k++){
  const rem=binomTail(rho,k);
  if(rem===null)continue;
  const err=mul(mul(M,iv),[0n,rem])[1];
  if(err*3n<direct[1]-direct[0]){K=k;tail=err;break;}
 }
 if(K===null)return {bounds:direct,axis,mode:0};
 const subpoly=taylor(Ac,Dc,K),base=mul(iv,dotProjection(p,subpoly,n,K,c));
 const temp=[base[0]-tail,base[1]+tail];
 const ie=[max(direct[0],temp[0]),min(direct[1],temp[1])];
 if(ie[0]>ie[1])throw 'disjoint direct and Taylor bounds';
 return {bounds:ie,axis,mode:K};
}

function loadControls(R){
 const sqrtA=sqrti([R.a0*S,R.a0*S]), den=R.scale*R.a0**8n*R.d0**7n, num=10n**12n*9n**2n;
 const isqrtA=inv(sqrtA);
 const P=R.P.map(x=>mul(ratio(x*num,den),isqrtA));
 const A=R.A0.map(x=>ratio(x,R.a0)),D=R.D1.map(x=>ratio(x,R.d0));
 return {P,A,D,n:13};
}
function runLeaf(U, c, cap=5){
 const B=boundsForCell(U.A,U.D,U.P,c,U.n,cap);
 return {c,lo:B.bounds[0],hi:B.bounds[1],axis:B.axis,mode:B.mode};
}
function width(q){return q.hi-q.lo}
class Heap{
 constructor(A){this.q=[];for(const a of A)this.push(a);}
 push(a){
  const q=this.q;q.push(a);let n=q.length-1;
  while(n){const p=(n-1)>>1;if(width(q[p])>=width(q[n]))break;[q[p],q[n]]=[q[n],q[p]];n=p;}
 }
 pop(){
  const q=this.q;if(!q.length)throw 'empty heap';
  const a=q[0],e=q.pop();if(!q.length)return a;
  q[0]=e;let j=0;
  for(;;){
   const l=2*j+1,r=l+1;if(l>=q.length)break;
   const c=(r<q.length&&width(q[r])>width(q[l]))?r:l;
   if(width(q[j])>=width(q[c]))break;[q[j],q[c]]=[q[c],q[j]];j=c;
  }
  return a;
 }
}
function adapt(U, cap, budget, resume=null, onStep=null){
 const root=[[0,0],[0,0]];
 const H=new Heap(resume?resume.map(t=>({c:t.c,lo:BigInt(t.lo),hi:BigInt(t.hi),axis:t.axis,mode:t.mode})): [runLeaf(U,root,cap)]);
 let lo=H.q.reduce((s,t)=>s+t.lo,0n),hi=H.q.reduce((s,t)=>s+t.hi,0n),work=0,t0=Date.now();
 for(;work<budget;work++){
  const a=H.pop(),i=a.axis,c=a.c,k=c[i][0],p=c[i][1],l=c.slice(),r=c.slice();
  if(p>25)throw 'deep-binning pause for audit';
  l[i]=[2*k,p+1];r[i]=[2*k+1,p+1];
  const L=runLeaf(U,l,cap),R=runLeaf(U,r,cap);
  lo+=L.lo+R.lo-a.lo;hi+=L.hi+R.hi-a.hi;
  H.push(L);H.push(R);
  if(onStep&&(work+1)%10===0)onStep({step:work+1,leaves:H.q.length,value:toReal([lo,hi]),mode:[L.mode,R.mode],ms:Date.now()-t0});
 }
 return {steps:work,lo:String(lo),hi:String(hi),S:String(S),ms:Date.now()-t0,leaf:H.q.map(t=>({c:t.c,lo:String(t.lo),hi:String(t.hi),axis:t.axis,mode:t.mode}))};
}

const U=loadControls(Q), box=adapt(U,7,1200,null,null);
if(box.lo!=="-25267247063613437431467454091191112829920397945646601"||box.hi!=="-21323925212891233373585548270992254098570436280142731"||box.S!=="95780971304118053647396689196894323976171195136475136")throw 'adaptive outward interval mismatch';
console.log({steps:box.steps,lo:box.lo,hi:box.hi,scale:`10^12 * ${box.S}`});
}
}
