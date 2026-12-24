'use strict';
console.log(JSON.stringify((()=>{const fine=false, N=50,X=96,BINS=512;let ANG=320;
const TIME=Date.now(), limit=(stage)=>{if(Date.now()-TIME>85000)throw Error('time cap at '+stage);};
const BMAX=96,DS=512,NS=8192,guard=2e-11;
// exp(-x) with alternating Taylor after range reduction; allowance covers arithmetic and tail.
function em(x){if(x>=48)return 0;if(x<=0)return 1;let y=x/64,s=1,a=1;for(let i=1;i<=20;i++){a*=(-y)/i;s+=a}for(let i=0;i<6;i++)s*=s;return s;}
const elo=x=>Math.max(0,em(x)-1e-11), ehi=x=>Math.min(1,em(x)+1e-11);
const Iv=(x,y)=>{let pad=guard*(1+Math.max(Math.abs(x),Math.abs(y)));return [x-pad,y+pad]},A2=(a,b)=>Iv(a[0]+b[0],a[1]+b[1]),V2=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return Iv(Math.min(...v),Math.max(...v))};
const S2=(a,b)=>Iv(a[0]-b[1],a[1]-b[0]),nc=x=>[x,x],sq=a=>a[0]>=0?Iv(a[0]**2,a[1]**2):a[1]<=0?Iv(a[1]**2,a[0]**2):[0,Math.max(a[0]**2,a[1]**2)+guard];
const P2=(a,n)=>{let r=nc(1);for(let i=0;i<n;i++)r=V2(r,a);return r;};
const sqt=(x)=>{let y=Math.sqrt(Math.max(0,x)),l=Math.max(0,y-2e-12),h=y+2e-12;if(l*l>x+1e-24||h*h<x)throw Error('sqrt rounding');return [l,h];};
const rv=(a,b)=>V2(a,Iv(1/b[1],1/b[0]));
const t0=11/20,t2=11/16,ZMAX=96,RMAX=24;
const expI=x=>[elo(Math.max(0,x[1])),ehi(Math.max(0,x[0]))];
const sqPi=[sqt(3.14159265358979)[0],sqt(3.14159265358980)[1]], PI=Iv(3.14159265358979,3.14159265358980),AB=V2(nc(227/512),PI);
let phi=1,fact1=1;for(let n=1;n<=24;n++){fact1*=(-1)/n;phi+=fact1/(2*n+1);}
const PHI1=Iv(phi,phi);
function active(t,r0,r1){
 const T=Iv(t,t),T2=sq(T),oneI=nc(1),Y=Iv(r0*r0,r1*r1),eps=V2(T2,Y),TY=V2(T,Y),K=A2(nc(.25),eps),ki=rv(oneI,K),base=V2(A2(oneI,T2),Y);
 const a=1-t,b=1+t,hm=V2(nc(a),expI(V2(nc(a*a),Y))),hp=V2(nc(b),expI(V2(nc(b*b),Y)));
 const x=1/t;let fphi=x,term=x;for(let n=1;n<=32;n++){term*=(-x*x)/n;fphi+=term/(2*n+1);}const PHI=Iv(fphi,fphi);
 let val=V2(nc(-1/32),S2(V2(nc(81),V2(PHI,A2(hm,hp))),V2(PHI1,S2(hm,hp))));
 function xp(s,r){if(s===0)return [0,0];if(r===0)return [.5,.5];return rv(V2(nc(s),sqt(.25+t*t*r*r)),sqt(s*s+4*t*t*r*r));}
 for(let j=0;j<ANG;j++){
   const s0=j/ANG,s1=(j+1)/ANG,sq0=s0*s0,sq1=s1*s1;
   const min=xp(s0,r1),max=xp(s1,r0),x=[Math.max(0,min[0]),Math.min(.5,max[1])];
   const ep0=t*t*r0*r0,ep1=t*t*r1*r1, rho=Iv((ep0+sq0/4)/(.25+ep0),(ep1+sq1/4)/(.25+ep1));
   const V=V2(nc(2),V2(TY,rho)),E2=expI(V2(nc(2),V)),C=V2(nc(.5),A2(oneI,E2)),S=V2(nc(.5),S2(oneI,E2)),G=A2(oneI,V2(T,V));
   for(const sign of [-1,1]){
     const th=A2(nc(.5),V2(nc(sign),x)),aa=sq(S2(oneI,th)),R=V2(rho,A2(V2(nc(1/(t*t)),sq(th)),aa));
     const X=S2(A2(base,R),nc(.5)),W=S2(V2(T,V2(X,C)),V2(G,S)),E=expI(S2(A2(base,R),V));
     const fac=V2(nc(1/(4*ANG)),V2(P2(A2(nc(.5),th),4),V2(ki,E)));
     val=A2(val,V2(fac,W));
   }
 }
 return val;
}


const wa=25/16,wb=500/313;
const toPv=(u,v)=>[Math.max(0,u),Math.max(0,v)], unit=x=>[Math.max(0,x[0]),Math.min(1,x[1])];
const Lsum=(...a)=>a.reduce(A2,nc(0));
const JA=(v,d=nc(0),dd=nc(0))=>[v,d,dd], JC=x=>JA(nc(x)), Jplus=(a,b)=>a.map((x,i)=>A2(x,b[i])),Jneg=a=>a.map(x=>[-x[1],-x[0]]),Jsub=(a,b)=>Jplus(a,Jneg(b));
const Jmul=(a,b)=>[V2(a[0],b[0]),A2(V2(a[1],b[0]),V2(a[0],b[1])),Lsum(V2(a[2],b[0]),V2(nc(2),V2(a[1],b[1])),V2(a[0],b[2]))];
const Jscale=(a,w)=>a.map(x=>V2(x,w));
function Phi(w){let f=w,v=w;for(let k=1;k<=32;k++){v*=-w*w/k;f+=v/(2*k+1);}return f;}
function beam(u,L){
 const s=sq(u),p=V2(L,s),e=expI(p);
 return JA(V2(u,e),V2(S2(nc(1),V2(nc(2),p)),e),V2(V2(V2(L,u),S2(V2(nc(4),p),nc(6))),e));
}
function Aw(r,w0,w1){
 const W=Iv(w0,w1),W2=sq(W),L=Iv(r*r,r*r),K=Iv(.25+r*r,.25+r*r),KI=rv(nc(1),K);
 const p=JA(Iv(Phi(w0),Phi(w1)),expI(W2),V2(V2(nc(-2),W),expI(W2)));
 const B0=beam(S2(W,nc(1)),L),B1=beam(A2(W,nc(1)),L);
 let val=Jscale(Jsub(Jscale(Jmul(p,Jplus(B0,B1)),nc(81)),Jscale(Jsub(B0,B1),PHI1)),nc(-1/32));
 const e=r*r;
 function x(s){if(s===0)return nc(0);return rv(V2(nc(s),sqt(.25+e)),sqt(s*s+4*e));}
 for(let k=0;k<320;k++){
  const s0=k/320,s1=(k+1)/320,x0=x(s0),x1=x(s1),X=[Math.max(0,x0[0]),Math.min(.5,x1[1])];
  const rho=unit(Iv((e+s0*s0/4)/(.25+e),(e+s1*s1/4)/(.25+e)));
  for(const sign of [-1,1]){
   const th=unit(A2(nc(.5),V2(nc(sign),X))),h1=V2(rho,sq(th)),h2=V2(rho,sq(S2(nc(1),th))),F=P2(A2(nc(.5),th),4),I2=V2(nc(2),A2(L,h1));
   for(const sig of [-1,1]){
    const E=sig<0?Lsum(V2(L,sq(S2(W,nc(1)))),V2(nc(2),V2(W,V2(L,S2(nc(1),rho)))),V2(W2,h1),h2):
      Lsum(V2(L,A2(A2(W2,nc(1)),V2(nc(2),V2(W,rho)))),V2(W2,h1),h2);
    const e1=V2(nc(2),A2(V2(L,A2(W,V2(nc(sig),rho))),V2(W,h1)));
    const Q=S2(A2(E,V2(nc(sig),W)),nc(.5)),Q1=A2(e1,nc(sig)),X0=expI(E);
    const Y=JA(V2(Q,X0),V2(S2(Q1,V2(Q,e1)),X0),
      V2(S2(A2(V2(S2(Q,nc(2)),sq(e1)),V2(S2(nc(1),Q),I2)),V2(nc(2*sig),e1)),X0));
    val=Jplus(val,Jscale(Y,V2(nc(1/(8*320)),V2(KI,F))));
   }
  }
 }
 return val;
}
const sample=[1/4096,1/64,.25,1,3,8],c=(wa+wb)/2,out=[];
for(const r of sample){
 const band=Aw(r,wa,wb),pt=Aw(r,c,c),old=V2(nc(c),active(1/c,c*r,c*r)),i=pt[0];
 if(Math.max(old[0],i[0])>Math.min(old[1],i[1]))throw Error("w-to-t normalization mismatch");
 out.push({r,band,pt,old});
}
return out;
})()));
