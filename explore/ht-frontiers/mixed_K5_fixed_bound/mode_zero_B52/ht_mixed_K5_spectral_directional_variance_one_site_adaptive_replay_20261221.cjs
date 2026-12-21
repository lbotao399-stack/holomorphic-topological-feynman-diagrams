'use strict';
const fs=require('fs'),path=require('path'),os=require('os'),cp=require('child_process');
if(!process.env.K5_DOT_HELPER)throw Error('set exact helper path');
function vectorDot(fx,gy,w,Li,Lj,Lk) {
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'k5dot-'));
 try{
  const files=['fx','gy','w'].map(x=>path.join(dir,x));
  [fx,gy,w].forEach((a,i)=>fs.writeFileSync(files[i],Buffer.from(a.buffer,a.byteOffset,a.byteLength)));
  const z=+cp.execFileSync(process.env.K5_DOT_HELPER,[[Li,Lj,Lk].map(String),files].flat(),{encoding:'utf-8'}).trim();
  if(!(Number.isFinite(z)&&z>=0))throw Error('bad helper output');
  return z;
 }finally{fs.rmSync(dir,{recursive:true});}
}
// IEEE binary64 interval operations, widened by >4 ulps of relative margin.
const e=2**-50,tiny=2**-1022;
const dn=x=>x-Math.abs(x)*e-tiny,up=x=>x+Math.abs(x)*e+tiny;
const C=x=>[x,x],Z=C(0),O=C(1), A=(x,y)=>[dn(x[0]+y[0]),up(x[1]+y[1])],
 B=(x,y)=>[dn(x[0]-y[1]),up(x[1]-y[0])];
function M(x,y){if(x[0]>=0&&y[0]>=0)return [dn(x[0]*y[0]),up(x[1]*y[1])];const a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))];}
function I(x){if(x[0]<=0)throw Error('positive interval expected');return [dn(1/x[1]),up(1/x[0])];}
const V=(x,y)=>M(x,I(y)),m=(n)=>{let a=Math.abs(n[0]),b=Math.abs(n[1]);const l=Math.min(a,b),h=Math.max(a,b);return [n[0]<=0&&n[1]>=0?0:dn(l*l),up(h*h)];};
function rt(x){if(x[1]<0)throw Error('negative sqrt');const lo=x[0]<=0?0:dn(Math.sqrt(x[0])),hi=up(Math.sqrt(x[1]));if((lo>0&&up(lo*lo)>x[0])||dn(hi*hi)<x[1])throw Error('sqrt enclosure check');return [lo,hi];}
const maxabs=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
function pos(x){return [Math.max(0,x[0]),Math.max(0,x[1])];}
const pi=[3.141592653589793,3.141592653589794]; // rational bounds verified by Machin in accompanying proof.
const J=(v,i=-1)=>[v,i===0?O:Z,i===1?O:Z,Z,Z], JC=n=>J(C(n));
const ja=(a,b)=>a.map((x,i)=>A(x,b[i])), jb=(a,b)=>a.map((x,i)=>B(x,b[i]));
function jm(a,b){return [M(a[0],b[0]),A(M(a[1],b[0]),M(a[0],b[1])),A(M(a[2],b[0]),M(a[0],b[2])),
 A(A(M(a[3],b[0]),M(a[0],b[3])),M(C(2),M(a[1],b[1]))),
 A(A(M(a[4],b[0]),M(a[0],b[4])),M(C(2),M(a[2],b[2])))];}
const jp=(...x)=>x.reduce(jm,JC(1));
function cm(a,h,f,g){return [h,M(a[1],f),M(a[2],f),A(M(f,a[3]),M(g,m(a[1]))),A(M(f,a[4]),M(g,m(a[2])))];}
function ji(a){const h=I(a[0]),h2=m(h);return cm(a,h,M(C(-1),h2),M(C(2),M(h,h2)));}
function jr(a){const h=rt(a[0]),v=I(h);return cm(a,h,M(C(.5),v),M(C(-.25),M(v,m(v))));}
function jq(a){let b=jm(a,a);b[0]=m(a[0]);return b;}
const one=JC(1);
function pow(a,n){let b=one;for(let i=0;i<n;i++)b=jm(b,a);return b;}
// Rational disk coordinates. Moments t-angle, v-angle jointly integrated by tensor midpoint.
function siteJet(t,v,p,q,fac,nm){
 const t2=jq(t),v2=jq(v),T=ja(one,t2),Vv=ja(one,v2),Ti=ji(T),Vi=ji(Vv),
  cos=jm(jb(one,t2),Ti),vv=jb(one,v), vp=ja(one,v), e=jm(jb(one,v2),Vi);
 const xx=jp(JC(2),t,Ti), yy=jp(cos,JC(2),v,Vi),R=jm(cos,e);
 const den=ja(jq(vv),jm(t2,jq(vp)));let P;
 if(den[0][0]<=0)throw Error('corner');
 P=jp(J(fac),pow(jb(one,t),4-q),pow(ja(one,t),4-p),pow(e,3),ji(den));
 P=jm(P,p+q===4?jq(Ti):jm(Ti,jr(Ti)));
 const out=[];
 for(let i=0;i<nm;i++){out.push(P,jm(P,xx),jm(P,yy),jm(P,R),jm(P,jq(xx)),jm(P,jq(yy)),jp(P,xx,yy),jm(P,jq(R)),jp(P,xx,R),jp(P,yy,R));P=jm(P,jq(R));}return out;
}
function siteRange(t,v,p,q,fac,nm){
 const T=A(O,m(t)),Vv=A(O,m(v)),cos=V(pos(B(O,m(t))),T), e=V(pos(B(O,m(v))),Vv);
 const x=V(M(C(2),t),T), y=M(cos,V(M(C(2),v),Vv)), R=M(cos,e);
 const vv=pos(B(O,v)),vp=pos(A(O,v)), den=A(m(vv),M(m(t),m(vp)));
 const ratio=den[0]>0?pos(V(m(vv),den)):[0,1];
 ratio[1]=Math.min(1,ratio[1]);
 const ef=M(vv,M(M(V(vp,Vv),V(vp,Vv)),V(vp,Vv)));
 const pp=(a,n)=>{let y=O;for(let i=0;i<n;i++)y=M(y,a);return y;};
 let w=M(M(M(fac,pp(pos(B(O,t)),4-q)),pp(pos(A(O,t)),4-p)),M(ef,ratio));
 w=M(w,p+q===4?m(I(T)):M(I(T),rt(I(T))));
 const out=[];for(let i=0;i<nm;i++){out.push(w,M(w,x),M(w,y),M(w,R),M(w,m(x)),M(w,m(y)),M(w,M(x,y)),M(w,m(R)),M(w,M(x,R)),M(w,M(y,R)));w=M(w,m(R));}
 return out;
}
function site(B0,J0,p,q,nm,refine) {
 const P=2**Math.floor((p+q)/2),pr=V(C(4),M(pi,p+q===4?C(P):M(C(P),rt(C(2)))));
 const parents=[];let cells=0;
 const N=B0*J0,h=V(C(1),C(N)),dx=M(C(2),h),vol=m(dx),h2=V(m(h),C(6));
 const grid=Array.from({length:N+1},(_,i)=>V(C(2*i-N),C(N)));
 const makeBox=(i,j,k)=>{
   const tt=[grid[i][0],grid[i+k][1]],vv=[grid[j][0],grid[j+k][1]],T=A(O,m(tt)),W=A(O,m(vv));
   const co=V(pos(B(O,m(tt))),T);
   return [V(M(C(2),tt),T),M(co,V(M(C(2),vv),W)),M(co,V(pos(B(O,m(vv))),W))];
 };
 const normalize=(sum)=>{
   const moments=[];
   for(let n=0;n<nm;n++){const w=sum[10*n];moments.push(w[0]>0?[w[0],...sum.slice(10*n+1,10*n+10).map(z=>V(z,w))]:[0,Z,Z,Z,Z,Z,Z,Z,Z,Z]);}
   return moments;
 };
 for(let a=0;a<B0;a++)for(let b=0;b<B0;b++){
  let sum=Array(10*nm).fill(Z);
  let ch=refine?Array.from({length:4},()=>Array(10*nm).fill(Z)):[];
  for(let i=a*J0;i<(a+1)*J0;i++)for(let j=b*J0;j<(b+1)*J0;j++){
   const t=[grid[i][0],grid[i+1][1]],v=[grid[j][0],grid[j+1][1]];
   const raw=siteRange(t,v,p,q,pr,nm); let out=raw;
   if(!(t[0]<=0&&t[1]>=0&&v[1]>=1)){
    const tn=V(C(2*i+1-N),C(N)),vn=V(C(2*j+1-N),C(N));
    const R=siteJet(J(t,0),J(v,1),p,q,pr,nm),C0=siteJet(J(tn,0),J(vn,1),p,q,pr,nm);
    out=raw.map((z,k)=>{const E=M(h2,[0,up(maxabs(R[k][3])+maxabs(R[k][4]))])[1];return [Math.max(z[0],dn(C0[k][0][0]-E)),Math.min(z[1],up(C0[k][0][1]+E))];});
   }
   const vals=out.map(z=>M(vol,z));
   sum=sum.map((x,k)=>A(x,vals[k]));
   if(refine){let bidx=(i-a*J0>=J0/2?2:0)+(j-b*J0>=J0/2?1:0);ch[bidx]=ch[bidx].map((x,k)=>A(x,vals[k]));}
   cells++;
  }
  const box=makeBox(a*J0,b*J0,J0);
  const mom=normalize(sum),mid=x=>(x[0]+x[1])*.5;
  const score=mom[0][0]*[1,2,3].reduce((v,i)=>v+Math.max(0,mid(mom[0][i===1?4:i===2?5:7])-mid(mom[0][i])**2),0);
  parents.push({mom,box,ch,score,a,b});
 }
 const ids=new Set(parents.map((p,i)=>[p.score,i]).sort((x,y)=>y[0]-x[0]).slice(0,refine).map(p=>p[1]));
 const out=[],boxes=[];
 parents.forEach((p,i)=>{
    if(!ids.has(i)){out.push(p.mom);boxes.push(p.box);}
    else for(let k=0;k<4;k++){
      out.push(normalize(p.ch[k]));
      boxes.push(makeBox(p.a*J0+(k&2?J0/2:0),p.b*J0+(k&1?J0/2:0),J0/2));
    }
 });
 return {out,boxes,cells};
}
function sin0(x){let s=x,y=x,x2=m(x);for(let k=1;k<=12;k++){y=V(M(y,x2),C((2*k)*(2*k+1)));s=k%2?B(s,y):A(s,y);}return [dn(s[0]-1e-18),up(s[1]+1e-18)];}
function evalAll(B0,J0,NM,refine,siteRef){
 const siteData=[[3,1],[3,2],[1,4]].map(([p,q],a)=>site(B0,J0,p,q,NM,a===siteRef?refine:0));
 const X=siteData.map(x=>x.out),Ls=X.map(x=>x.length), modes=[],pairs=[];
 function betaCredit(a){
   let v=C(3/8),pow=O,mu=C(3/8);
   for(let k=1;k<=8;k++){
    pow=M(pow,C(a));mu=M(mu,V(C(2*k+3),C(2*k+4)));
    v=A(v,M(C(k+1),M(pow,mu)));
   }
   return v[0];
 }
 for(const [i,j] of [[0,1],[0,2],[1,2]]){
   const nr=Ls[i],nc=Ls[j], bi=siteData[i].boxes,bj=siteData[j].boxes;
   const qMax=new Float64Array(nr*nc),cRatLo=new Float64Array(nr*nc),cRatHi=new Float64Array(nr*nc),
      betaFac=i===1?new Float64Array(nr*nc):null;
   for(let a=0;a<nr;a++)for(let b=0;b<nc;b++){
    const x=bi[a],y=bj[b];
    const At=M(C(.5),A(O,A(M(x[0],y[0]),M(x[1],y[1]))));
    const Q=B(O,At),Ct=M(C(.5),M(x[2],y[2])),h=a*nc+b;
    if(betaFac)betaFac[h]=betaCredit(Math.max(0,Math.min(1,At[0])));
    qMax[h]=Math.min(1,Q[1]);
    cRatLo[h]=Math.max(0,Math.min(1,V(C(Ct[0]),C(Q[1]))[0]));
    cRatHi[h]=Q[0]>0?Math.min(1,V(C(Ct[1]),C(Q[0]))[1]):1;
   }
   pairs.push([qMax,cRatLo,cRatHi,betaFac]);
 }

 const JT=512, JV=1024, Jtab=[];
 const ip=(x,n)=>{let y=O;for(let j=0;j<n;j++)y=M(y,x);return y;};
 for(let n=0;n<NM;n++){
   const Jrow=new Float64Array(JT+1),weights=[],ratios=[];
   for(let j=0;j<JV;j++){
     const a=C(j/JV),b=C((j+1)/JV),k=2*n+1;
     const w=B(V(B(ip(b,k),ip(a,k)),C(k)),V(B(ip(b,k+2),ip(a,k+2)),C(k+2)));
     const w1=B(V(B(ip(b,k+1),ip(a,k+1)),C(k+1)),V(B(ip(b,k+3),ip(a,k+3)),C(k+3)));
     const vm=C(Math.max(a[0],V(w1,w)[0]));
     weights.push(Math.max(0,w[0]));ratios.push(V(m(vm),B(O,m(vm))));
   }
   for(let j=0;j<=JT;j++){
     let q=0;const rr=C(1-j/JT);
     for(let l=0;l<JV;l++){const w=rt(A(O,M(rr,ratios[l])))[0];q=Math.max(0,dn(q+dn(w*weights[l])));}
     Jrow[j]=q;
   }Jtab.push(Jrow);
 }
 for(let n=0;n<NM;n++){
  const M0=[]; let pi0=0;
  for(const [i,j] of [[0,1],[0,2],[1,2]]){
   const [qMax,cRatLo,cRatHi,betaFac]=pairs[pi0++];
   const T=new Float64Array(Ls[i]*Ls[j]);let h=0;
   for(const p of X[i])for(const q of X[j]){
    const [wm,x,y,r,xx,yy,xy,rr,xr,yr]=p[n],[wn,a,b,s,aa0,bb0,ab0,ss0,ar,br]=q[n];
    const aa=M(C(.5),A(O,A(M(x,a),M(y,b)))), bb=M(C(.5),M(r,s));
    const Q0=Math.max(0,aa[0]),B0=Math.max(0,bb[0]);
    if(!wm||!wn){h++;continue;}
    const f=t=>{
     const Q=B(O,M(C(t),C(Q0))), B1=M(C(t),C(B0));
     const D=B(m(Q),m(B1));if(D[0]<=0)throw Error('mean outside Lorentz cone');
     let inv=I(A(Q,rt(D))),base=M(C(t),inv),power=1;
     for(let i=0;i<n;i++)power=Math.max(0,dn(power*base[0]));
     return Math.max(0,dn(inv[0]*power));
    };
    let g=0;
    
    if(i===1){
      const Q=B(O,C(Q0)),B1=C(B0),DD=B(m(Q),m(B1));if(DD[0]<=0)throw Error('elliptic mean outside Lorentz cone');
      const H=A(Q,rt(DD)), inv=I(H), lam=m(M(B1,inv)), u=Math.max(0,Math.min(1,lam[1]));
      const v=Math.min(JT-1,Math.floor(u*JT)), k=C((v+1)/JT), s0=M(C(JT),B(k,C(u)));
      // J_n is concave in m; chord of two certified lower endpoint values is a lower at m.
      const J=A(M(s0,C(Jtab[n][v])),M(B(O,s0),C(Jtab[n][v+1])));
      const z=M(M(V(C(2*(n+1)),pi),ip(inv,n)),M(rt(M(C(2),inv)),J));
      g=Math.max(0,z[0]);

    }else g=f(1);
    const Dp=A(M(x,a),M(y,b));
    const Dp2=A(A(M(xx,aa0),M(yy,bb0)),M(C(2),M(xy,ab0)));
    const vq=pos(M(C(.25),B(Dp2,m(Dp)))), vc=pos(M(C(.25),B(M(rr,ss0),m(M(r,s)))));
    const t0=A(vq,vc);
    let lambda=0;
    if(i===1){
      lambda=Math.max(0,M(C(.25*betaFac[h]),t0)[0]);
    }else{
      const qm=m(C(qMax[h]));
      lambda=Math.max(0,V(M(C(.25),t0),qm)[0]);
      const u0=(cRatLo[h]+cRatHi[h])*.5, rU=Math.max(up(cRatHi[h]-u0),up(u0-cRatLo[h]));
      const dmax=rt(pos(B(O,m(C(cRatLo[h])))))[1];
      const d0=C(dmax), k1=I(M(qm,M(m(d0),d0)))[0], k2=I(M(qm,A(O,d0)))[0];
      const cov=M(C(.25),B(M(Dp,M(r,s)),A(M(xr,ar),M(yr,br))));
      const Avar=pos(A(B(vq,M(C(2*u0),cov)),M(m(C(u0)),vc)));
      for(const e of [.25,.5,.75]){
        const C1=M(C(k1),C(1-e));
        const C2=B(C(k2),M(M(C(k1),B(I(C(e)),O)),m(C(rU))));
        const trial=A(M(C1,Avar),M(C2,vc))[0];
        lambda=Math.max(lambda,trial);
      }
    }
    const eta=Math.max(0,M(C((n+1)*.5),C(lambda))[0]);
    const gain=Math.max(1,A(A(O,C(eta)),M(C(.5),m(C(eta))))[0]);
    g=Math.max(0,M(C(gain),C(g))[0]);
    T[h++]=g;
   }M0.push(T);
  }

  const [Li,Lj,Lk]=Ls,fx=new Float64Array(Li*Lk);
  for(let i=0;i<Li;i++)for(let k=0;k<Lk;k++)fx[i*Lk+k]=Math.max(0,dn(X[2][k][n][0]*M0[1][i*Lk+k]));
  for(const T of [fx,M0[2]])for(const v of T){
      if(v!==0&&(!(v>=1e-90)||v>1e20))throw Error('verified normal dot product envelope');
  }
  const w=new Float64Array(Li*Lj);
  for(let i=0;i<Li;i++)for(let j=0;j<Lj;j++)
    w[i*Lj+j]=Math.max(0,dn(dn(X[0][i][n][0]*X[1][j][n][0])*M0[0][i*Lj+j]));
  const z=vectorDot(fx,M0[2],w,Li,Lj,Lk);
  modes.push(V(C(z),C(32*8**n*(n+1)))[0]);
 }
 let total=modes.reduce((x,y)=>dn(x+y),0);
 const res=A(M(C(4),M(rt(pi),A(O,V(m(pi),C(6))))),M(C(256),M(M(pi,rt(pi)),C(total))));
 return {B0,J0,NM,refine,siteRef,siteCells:siteData.map(s=>s.cells),leaves:Ls,modes,total,lower:res[0]};
}
const st=Date.now();
let B0=+process.argv[2]||14,J0=+process.argv[3]||5,NM=+process.argv[4]||2;
if(![B0,J0,NM].every(Number.isInteger)||B0<1||J0<1||NM<1||B0>44||B0*J0>528||NM>4)throw Error('bounded structural benchmark');
const refine=+process.argv[5]||0,siteRef=+process.argv[6]||0;
if(refine<0||B0*B0+3*refine>2800||(refine&&J0%2)||siteRef<0||siteRef>2)throw Error('adaptive cap');
console.log(JSON.stringify({...evalAll(B0,J0,NM,refine,siteRef),ms:Date.now()-st}));
