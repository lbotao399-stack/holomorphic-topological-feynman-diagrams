'use strict';
const fs=require('fs'),path=require('path'),crypto=require('crypto'),vm=require('vm');
const F='ht_mixed_K5_mode_zero_B52_directed_replay_20261221.cjs';
const src=fs.readFileSync(path.join(__dirname,F),'utf8');
const HASH='26b2cb3bc47585bd23d134d8473fc65bbfaf90d2dbbce83948ae6ed10f8723ae';
if(crypto.createHash('sha256').update(src).digest('hex')!==HASH)throw Error('parent source mismatch');
const pos=(s,t)=>{const i=s.indexOf(t);if(i<0)throw Error('template splice missing: '+t);return i;};
let lib=src.slice(pos(src,'// IEEE binary64'),pos(src,'const st=Date.now();'));
const once=(a,b)=>{const n=pos(lib,a);if(lib.indexOf(a,n+a.length)>=0)throw Error('ambiguous splice');lib=lib.slice(0,n)+b+lib.slice(n+a.length);};
once('function site(B0,J0,p,q,nm,refine) {','function site(B0,J0,p,q,nm,refine,wanted) {');
once('for(let a=0;a<B0;a++)for(let b=0;b<B0;b++){','for(let a=0;a<B0;a++)for(let b=0;b<B0;b++){\n  if(!wanted.has(a*B0+b))continue;');
const k0=pos(lib,' const ids=new Set(parents.map'),k1=lib.indexOf('\n',k0);
lib=lib.slice(0,k0)+' const ids=new Set(refine ? parents.map((_,i)=>i) : []);'+lib.slice(k1);
once('function evalAll(B0,J0,NM,refine,siteRef){\n const siteData=[[3,1],[3,2],[1,4]].map(([p,q],a)=>site(B0,J0,p,q,NM,a===siteRef?refine:0));',
     'function pairArrays(siteData){\n const NM=1;');
const t0=pos(lib,'  const z=vectorDot(');
lib=lib.slice(0,t0)+'  return {Li,Lj,Lk,fx,gy:M0[2],w};\n }\n}\n module.exports={site,pairArrays};';

const oldExports={exports:{}};
vm.runInNewContext(lib,{module:oldExports,Math,Float64Array},{filename:F+':base-pairs'});
const pre=String.raw`
 const sh=V(C(3),C(11));let hz=sh,hp=sh;
 for(let j=1;j<=17;j++){hp=M(hp,m(sh));hz=A(hz,V(hp,C(2*j+1)));}
 const hLo=M(C(2),hz)[0], delta=V(C(4),C(12*20**5-1));
 const common=V(M(C(2),C(hLo)),M(pi,A(O,delta)));
 const qS=C(1.75), terms=[];
 for(let j=-40;j<=28;j++){
  let w=O;for(let l=0;l<Math.abs(j);l++)w=M(w,qS);
  if(j<0) w=I(w);
  const la=I(A(O,m(w)));
  terms.push({la,co:M(M(common,w),la)});
 }
 function stieltjesLo(a,b){
   let sum=Z;
   for(const {la,co} of terms){
     const Q=B(O,M(la,C(a))),D=M(la,C(b));
     const rad=B(m(Q),m(D));if(rad[0]<=0)throw Error('shifted Lorentz radicand');
     sum=A(sum,V(co,A(Q,rt(rad))));
   }
   return Math.max(0,sum[0]);
 }
`;
once('function pairArrays(siteData){',pre+'function pairArrays(siteData){');
once('g=Math.max(0,z[0]);','g=Math.max(0,z[0],stieltjesLo(Q0,B0));');
const newExports={exports:{}};
vm.runInNewContext(lib,{module:newExports,Math,Float64Array},{filename:F+':new-pairs'});
const {site,pairArrays}=oldExports.exports;
const rationalPairs=newExports.exports.pairArrays;
const bx=+(process.argv[2]||24),bank=+(process.argv[3]||64),take=+(process.argv[4]||4);
if(![bx,bank,take].every(Number.isInteger)||bx<1||bx>64||bank<4||bank>128||take<1||take>bx)
 throw Error('small scout only');
const n=52,J=12;
function eligibleR(a,b) {
 const t=Math.max(Math.abs(2*a/n-1),Math.abs(2*(a+1)/n-1));
 const v=Math.max(Math.abs(2*b/n-1),Math.abs(2*(b+1)/n-1));
 // The actual chosen set is checked with integer endpoint coordinates below.
 return ((1-t*t)*(1-v*v))/((1+t*t)*(1+v*v));
}
function exactHeightFilter(id,D){
 const a=Math.floor(id/n),b=id%n;
 const t=BigInt(Math.max(Math.abs(2*a-n),Math.abs(2*(a+1)-n)));
 const v=BigInt(Math.max(Math.abs(2*b-n),Math.abs(2*(b+1)-n)));
 const w=BigInt(n*n);
 return BigInt(D)*(w-t*t)*(w-v*v)>=(w+t*t)*(w+v*v);
}
function bankCells(p,q,limit,D,xrank) {
 const z=[];
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  const id=a*n+b;
  if(!exactHeightFilter(id,D))continue;
  const t=(2*a+1-n)/n,v=(2*b+1-n)/n,T=1+t*t,V=1+v*v,e=(1-v*v)/V;
  let score=(1-t)**(4-q)*(1+t)**(4-p)*e**3/
     (((1-v)**2+t*t*(1+v)**2)*T**(p+q===4?2:1.5));
  if(xrank){
    // A cheap deterministic concentration scout; not part of certificate.
    score*=1+.25/(.12+eligibleR(a,b));
  }
  z.push([id,score]);
 }
 return z.sort((a,b)=>b[1]-a[1]||a[0]-b[0]).slice(0,limit).map(r=>r[0]).sort((a,b)=>a-b);
}
function dens(a,b,p,q){
 const t=(2*a+1-n)/n,v=(2*b+1-n)/n,T=1+t*t,V=1+v*v,e=(1-v*v)/V;
 return (1-t)**(4-q)*(1+t)**(4-p)*e**3/
     (((1-v)**2+t*t*(1+v)**2)*T**(p+q===4?2:1.5));
}
function joint(k,spare=false){
 const out=[];
 for(let a=0;a<n;a++)for(let b=0;b<n;b++){
  const id=a*n+b;if(!exactHeightFilter(id,128)||(spare&&(id>=1172&&id<=1541||id>=1642&&id<=2263)))continue;
  out.push([id,dens(a,b,3,1)*dens(a,b,3,2)*dens(a,b,1,4)]);
 }
 return out.sort((a,b)=>b[1]-a[1]||a[0]-b[0]).slice(0,k).map(z=>z[0]).sort((a,b)=>a-b);
}

const x=joint(bx),y=joint(bank),u=joint(bank,true);
if(u.some(id=>id>=1172&&id<=1541||id>=1642&&id<=2263))throw Error('old accepted u support overlap');
if(![...x,...y,...u].every(i=>exactHeightFilter(i,128)))throw Error('height filter mismatch');
const sy=site(n,J,3,2,1,0,new Set(y)),su=site(n,J,1,4,1,0,new Set(u));
const sx=site(n,J,3,1,1,0,new Set(x));
const base=pairArrays([sx,sy,su]),child=rationalPairs([sx,sy,su]);
if(base.Li!==x.length||child.Li!==x.length||base.Lj!==y.length||base.Lk!==u.length)
 throw Error('dimensional coverage');
const blob=x=>Buffer.from(x.buffer,x.byteOffset,x.byteLength);
if(!blob(base.fx).equals(blob(child.fx))||!blob(base.w).equals(blob(child.w)))throw Error('unchanged factor mismatch');
let improved=0;
for(let j=0;j<base.gy.length;j++){
 if(!(child.gy[j]>=base.gy[j]))throw Error('nonmonotone rational minorant');
 improved+=child.gy[j]>base.gy[j];
}
const buf=new ArrayBuffer(8), V=new DataView(buf), MK=(1n<<52n)-1n;
function dyad(x){
 if(!(x>=0&&Number.isFinite(x)))throw Error('not a nonnegative finite dyad');
 if(x===0)return [0n,0];
 V.setFloat64(0,x,false);const b=V.getBigUint64(0,false);
 const E=Number((b>>52n)&2047n),v=b&MK;
 return E ? [v+(1n<<52n),E-1075] : [v,-1074];
}
function accum(z,m,e) {
 if(m===0n)return;
 if(e<z[1]){z[0]<<=BigInt(z[1]-e);z[1]=e;}
 z[0]+=m<<BigInt(e-z[1]);
}
function rowExact(o,i){
 const z=[0n,0];
 for(let j=0;j<o.Lj;j++){
  const [a,ea]=dyad(o.w[i*o.Lj+j]);
  for(let k=0;k<o.Lk;k++){
   const [b,eb]=dyad(o.fx[i*o.Lk+k]),[c,ec]=dyad(o.gy[j*o.Lk+k]);
   accum(z,a*b*c,ea+eb+ec-5); // exact normalized mode0 coefficient factor 1/32
  }
 }
 return z;
}
function format(z,places,upper=false){
 let a=z[0]*10n**BigInt(places),b=1n;
 if(z[1]<0)b<<=BigInt(-z[1]);else a<<=BigInt(z[1]);
 let t=a/b,r=a%b;
 if(upper&&r>0n)t++;
 if(!upper&&r<0n)t--;
 const s=(t<0n?'-':'')+(t<0n?-t:t).toString().padStart(places+1,'0');
 return s.slice(0,-places)+'.'+s.slice(-places);
}
const all=[];
for(let i=0;i<x.length;i++){
 const p=rowExact(base,i),z=rowExact(child,i);
 const d=[0n,0];accum(d,z[0],z[1]);accum(d,-p[0],p[1]);
 all.push({id:x[i],p,z,d,approx:Number(d[0])*2**d[1]});
}
const good=all.filter(r=>r.d[0]>0n).sort((a,b)=>b.approx-a.approx||a.id-b.id);
const inc=[0n,0];
for(const z of good.slice(0,take))accum(inc,z.d[0],z.d[1]);
const old=crypto.createHash('sha256');
for(const a of [base.fx,base.gy,base.w])old.update(blob(a));
const newh=crypto.createHash('sha256');
for(const a of [child.fx,child.gy,child.w])newh.update(blob(a));
console.log(JSON.stringify({B:n,J,bx,bank,take,x,y,u,positiveRows:good.length,improvedPairs:improved,parentSliceDyadicSHA:old.digest('hex'),
 childSliceDyadicSHA:newh.digest('hex'),chosen:good.slice(0,take).map(a=>({id:a.id,parentUpper:format(a.p,22,true),
 childLower:format(a.z,22),gainLower:format(a.d,22)})),incrementLower:format(inc,22),allGainLower:(()=>{const zz=[0n,0];for(const row of good)accum(zz,row.d[0],row.d[1]);return format(zz,22);})()}));
