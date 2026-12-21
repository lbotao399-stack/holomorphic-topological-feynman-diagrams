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
function bpoly(x,y){
 const arr=[];
 for(let b=1;b<32&&arr.length<7+(CHECK?2:0);b++){const t=bsum(x,y,b);if(t!==null)arr.push([b,t]);}
 if(arr.length<7+(CHECK?2:0))return null;
 const pp=interp(arr.slice(0,7));
 if(arr.slice(7).some(([b,v])=>value(pp,b)!==v))throw 'b degree';
 return pp;
}
function quart(y){
 const a0=det(M(0,y,0)), a1=mod(det(M(1,y,0))-a0), d0=mod(det(M(0,y,1))-a0), d1=mod(det(M(1,y,1))-a0-a1-d0);
 const U=det(M(0,y,0),true);if(!U||!d1)return null;
 const ell=a0*form(U[1],X,E)%P;
 if(mod(a1*d0-a0*d1-1000*ell%P*ell)!==0)throw 'minor identity';
 return [a0,a1,d0,d1,ell];
}
const beta=Array.from({length:7},(_,n)=>{let x=fact[n];for(let j=0;j<=n;j++)x=x*inv(mod(nu-n-1+j))%P;return x;});
function xres(y){
 const q=quart(y);if(!q)return null;
 const [aa0,aa1,dd0,dd1,ell]=q, xs=mod(-dd0*inv(dd1)), as=mod(aa0+aa1*xs);if(!as||!ell)return null;
 const rr=[];
 for(let x=1;x<32&&rr.length<8+(CHECK?1:0);x++){const bb=bpoly(x,y);if(bb)rr.push([x,bb]);}
 if(rr.length<8+(CHECK?1:0))return null;
 let R=0;
 for(let n=0;n<7;n++){
  const cc=interp(rr.slice(0,8).map(([x,r])=>[x,r[n]]));
  if(CHECK&&value(cc,rr[8][0])!==rr[8][1][n])throw 'x degree';
  let S=0;for(let j=0;j<=n;j++){
   let ep=0;for(let k=j;k<=7;k++)ep=(ep+cc[k]*choose[k][j]%P*pow(xs,k-j))%P;
   S=(S+ep*bin(mod(n+1-nu),n-j)%P*pow(aa1*inv(as)%P,n-j))%P;
  }
  R=(R+S*pow(as,n-8)%P*pow(dd1,-n-1)%P*beta[n])%P;
 }
 return [R,R*pow(dd1,6)%P*pow(ell,16)%P];
}

const ZV=typeof ZVALUES==='undefined'?[1]:ZVALUES;
function rowZ(z){
 Z=z;
 const q0=quart(0),q1=quart(1);
 if(!q0||!q1)return null;
 const le=mod(q1[4]-q0[4]), de=mod(q1[3]-q0[3]);
 if(!le)return null;
 const ys=mod(-q0[4]*inv(le)),ds=mod(q0[3]+de*ys);
 if(!ds)return null;
 const UL=ds*le%P;
 const samples=[];
 for(let y=1;y<80&&samples.length<21+(CHECK?3:0);y++){const q=xres(y);if(q)samples.push([y,q[1],q[0]]);}
 if(samples.length<21+(CHECK?3:0))return null;
 const pp=interp(samples.slice(0,21).map(([y,v])=>[y,v]));
 if(samples.slice(21).some(([y,v])=>value(pp,y)!==v))throw ['y degree',z];
 let R=0;
 for(let j=0;j<=16;j++){
  let ppj=0;for(let i=j;i<pp.length;i++)ppj=(ppj+pp[i]*choose[i][j]%P*pow(ys,i-j))%P;
  R=(R+ppj*bin(mod(-11*half),16-j)%P*pow(de*inv(ds)%P,16-j))%P;
 }
 R=R*pow(ds,-6)%P*pow(le,-17)%P;
 if(z===1){
  if(samples[0][2]!==({1000003:511407,1000033:926309}[P]))throw ['xAnchor',samples[0]];
  if(R!==({1000003:520717,1000033:477406}[P]))throw ['yAnchor',R];
 }
 return {P,z,le,UL,F:UL*R%P,R,ys,ds};
}
const T=[Date.now()];
for(const z of ZV){
 let Q=rowZ(z);
 OUTPUT({Q,ms:Date.now()-T[0]});T[0]=Date.now();
}
