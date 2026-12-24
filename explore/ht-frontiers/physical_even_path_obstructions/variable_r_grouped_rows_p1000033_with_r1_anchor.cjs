const PRIME=Number(process.argv[2]||1000003);
const lo=Number(process.argv[3]||1), hi=Number(process.argv[4]||lo);
const SKIP=new Set((process.env.SKIP_Z||'').split(',').filter(Boolean).map(Number));
const ZVALUES=Array.from({length:hi-lo+1},(_,i)=>lo+i).filter(z=>!SKIP.has(z));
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

const KCOUNT=8;
const LEVEL=process.env.CHECK==='1'?1:0;
const PINNED_P2={"1":838560,"2":529895,"3":869270,"4":384744,"5":255409,"6":922681,"7":578323,"8":890394,"9":907662,"10":459088,"11":895935,"12":562801,"13":742895,"14":904979,"15":807123,"16":400710,"17":913026,"18":991750,"19":878942,"20":424093,"21":832746,"22":549019,"23":745235,"24":330988,"25":739792,"26":111864,"27":983846,"28":847902,"29":527636,"30":510106,"31":323371,"32":305046,"33":428052,"34":676372,"35":720426,"36":904873,"37":789528,"38":844300,"39":550646,"40":403915,"41":159792,"42":814500,"43":691295,"44":507906,"45":661462,"46":998760,"47":257422};
const PINNED={"1":102085,"2":283983,"3":361147,"4":563742,"5":315033,"6":468294,"7":666840,"8":825972,"9":816839,"10":197814,"11":474404,"12":285565,"13":699599,"14":823512,"15":21870,"16":867943,"17":844746,"18":505469,"19":975687,"20":523266,"21":944029,"22":587885,"23":156626,"24":990988,"25":158955,"26":507737,"27":41407,"28":211190,"29":138479,"30":376238,"31":369153,"32":52950,"33":848970,"34":432264,"35":27235,"36":908604,"37":17253,"38":793138,"39":93391,"40":444644,"41":559882,"42":603325,"43":524541,"44":18252,"45":703608,"46":50737,"47":62059};
const bpBeta=Rs.slice(0,KCOUNT).map(r=>Array.from({length:7},(_,n)=>{
 let a=fact[n];for(let j=0;j<6-n;j++)a=a*mod(r+3*half+j)%P;
 return a;
}));
const qBeta=Rs.slice(0,KCOUNT).map(r=>qR(r));
function groupedBp(x,y,z,heldCheck=false){
 const AA=det(M(x,y,0,z,1),true);if(!AA)return null;
 const [a,A]=AA,K=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>form(A,i,j)));
 const J=K[E][E],d=a*J%P;if(!d)return null;
 const o={a,d,J,invJ:inv(J),h0:K.map(v=>v[E]),K};
 const pos=Array.from({length:7+(heldCheck?2:0)},(_,j)=>j+2);
 const vals=pos.map(s=>grouped(o,s,heldCheck));
 const res=Array.from({length:KCOUNT},(_,i)=>{
  const p=interp(pos.slice(0,7).map((s,k)=>[s,vals[k][i]]));
  if(heldCheck)for(let k=7;k<pos.length;k++)if(value(p,pos[k])!==vals[k][i])throw ['s degree',z,y,x,i];
  const BB=[];
  for(let n=0;n<=6;n++){
   let b=0;for(let j=0;j<=n;j++)b=(b+p[j]*choose[6-j][n-j])%P;
   BB.push(b*pow(a,11-n)%P*pow(d,n)%P);
  }
  return BB;
 });
 if(heldCheck&&x===1&&y===1&&z===1){
  let R=0;for(let n=0;n<=6;n++)R=(R+res[0][n]*bpBeta[0][n]%P*pow(a,n-11)%P*pow(d,-n-1))%P;
  const known=({1000003:702196,1000033:310011})[P];
  if(known&&R!==mod(-known*qBeta[0]))throw ['b basis normalized anchor',R];
 }
 return res;
}
function quart(z,y){
 const a0=det(M(0,y,0,z)), a1=mod(det(M(1,y,0,z))-a0), d0=mod(det(M(0,y,1,z))-a0), d1=mod(det(M(1,y,1,z))-a0-a1-d0);
 const U=det(M(0,y,0,z),true);if(!U||!d1)return null;
 const ell=a0*form(U[1],X,E)%P;
 if(mod(a1*d0-a0*d1-1000*ell%P*ell)!==0)throw ['minor identity',z,y];
 return [a0,a1,d0,d1,ell];
}
function residueX(z,y,isCheck=false){
 const q=quart(z,y);if(!q)return null;
 const [a0,a1,d0,d1,ell]=q, xs=mod(-d0*inv(d1)),as=mod(a0+a1*xs);
 if(!as||!ell)return null;
 const rr=[];
 for(let x=1;x<40&&rr.length<12+(isCheck?1:0);x++){
  const r=groupedBp(x,y,z,isCheck&&x===1&&y===1);
  if(r)rr.push([x,r])
 }
 if(rr.length<12+(isCheck?1:0))return null;
 const fac=pow(d1,7)*pow(ell,22)%P;
 return Array.from({length:KCOUNT},(_,l)=>{
  let R=0;
  for(let n=0;n<=6;n++){
   const c=interp(rr.slice(0,12).map(([x,z])=>[x,z[l][n]]));
   if(isCheck&&value(c,rr[12][0])!==rr[12][1][l][n])throw ['x degree bound',z,y,l,n];
   let A=0;
   for(let j=0;j<=n;j++){
    let e=0;for(let p=j;p<=11;p++)e=(e+c[p]*choose[p][j]%P*pow(xs,p-j))%P;
    A=(A+e*bin(mod(n-23*half),n-j)%P*pow(a1*inv(as)%P,n-j))%P;
   }
   R=(R+A*pow(as,n-11)%P*pow(d1,-n-1)%P*bpBeta[l][n])%P;
  }
  if(z===1&&y===1&&l===0){
   const known=({1000003:511407,1000033:926309})[P];
   if(known&&R!==mod(-known*qBeta[0]))throw ['r1 exact x anchor',R,mod(-known*qBeta[0])];
  }
  return R*fac%P;
 });
}
function rowZR(z,isCheck=false){
 const q0=quart(z,0),q1=quart(z,1);if(!q0||!q1)return null;
 const le=mod(q1[4]-q0[4]),de=mod(q1[3]-q0[3]);if(!le)return null;
 const ys=mod(-q0[4]*inv(le)),ds=mod(q0[3]+de*ys);if(!ds)return null;
 const UL=ds*le%P;
 const arr=[];
 for(let y=1;y<100&&arr.length<29+(isCheck?2:0);y++){
  const q=residueX(z,y,isCheck);
  if(q)arr.push([y,q])
 }
 if(arr.length<29+(isCheck?2:0))return null;
 const fac=pow(ds,-7)*pow(le,-23)%P;
 const F=Array.from({length:KCOUNT},(_,l)=>{
  const p=interp(arr.slice(0,29).map(([y,v])=>[y,v[l]]));
  if(arr.slice(29).some(([y,v])=>value(p,y)!==v[l]))throw ['y degree bound',z,l];
  let R=0;for(let j=0;j<=22;j++){
   let ej=0;for(let i=j;i<p.length;i++)ej=(ej+p[i]*choose[i][j]%P*pow(ys,i-j))%P;
   R=(R+ej*bin(mod(-13*half),22-j)%P*pow(de*inv(ds)%P,22-j))%P;
  }
  R=R*fac%P;
  if(z===1&&l===0){
   const known=({1000003:520717,1000033:477406})[P];
   if(known&&R!==mod(-known*qBeta[0]))throw ['r1 exact y anchor',R,mod(-known*qBeta[0])];
  }
  return UL*R%P;
 });
 if(P===1000033&&PINNED_P2[z]!==undefined&&F[0]!==mod(-PINNED_P2[z]*qBeta[0]))throw ['p2 old full r1 row',z,F[0],mod(-PINNED_P2[z]*qBeta[0])];
 if(P===1000003&&PINNED[z]!==undefined&&F[0]!==mod(-PINNED[z]*qBeta[0]))throw ['complete pinned r1 absolute row',z,F[0],mod(-PINNED[z]*qBeta[0])];
 return {P,z,le,UL,F};
}
for(const z of ZVALUES){
 let now=Date.now(),data=rowZR(z,LEVEL===1);
 if(data){data.ms=Date.now()-now;data.utc=new Date().toISOString();console.log(JSON.stringify(data));}
 else console.log(JSON.stringify({P,z,skip:true}));
}
