"use strict";
const S=10n**32n, up=(x,y)=>(x+y-1n)/y;
function sqrtUp(x){let lo=0n,hi=1n;while(hi*hi<x)hi*=2n;
 while(hi-lo>1n){const m=(lo+hi)/2n;if(m*m>=x)hi=m;else lo=m;}return hi;}
function srlo(a,b=1n){return sqrtUp(up(S*S*a,b))-1n;}
function srhi(a,b=1n){return sqrtUp(up(S*S*a,b));}
function unitlog(a,b){
 const p=a-b,q=a+b;let t=0n; const J=80;
 for(let j=0;j<J;j++){const m=BigInt(2*j+1);t+=up(2n*S*p**m,q**m*m);}
 const m=BigInt(2*J+1);
 return t+up(2n*S*p**m*q*q,q**m*m*(q*q-p*p));
}
function loghi(a,b=1n){let k=0n;while(a>2n*b){k++;b*=2n;}return k*unitlog(2n,1n)+unitlog(a,b);}
function B(a,b){
 const L=loghi(b,a),I=up(L*(b*b-a*a)-2n*S*(b*b+a*a)+4n*S*a*b,4n*a*b);
 return up(56n*srhi(355n,113n)*srhi(b,a)*b*b*I,15n*a*a*S*S);
}
function bound(K,a,b){
 const n=BigInt(K+1),root=srlo(n);
 const jf=up(srhi(355n,113n*n)*(2n*S+loghi(106n*n,333n)),S);
 const jo=up(3n*srhi(710n,113n)*S,root)+up(4n*srhi(2n)*(2n*S+loghi(n)),n*S);
 const Jf=jf<up(4n*S,3n)?jf:up(4n*S,3n), Jo=jo<up(14n*S,9n)?jo:up(14n*S,9n);
 const v=up((up(32n*355n*Jf,113n)+256n*Jo)*b*S,(b-a)*root);
 return 3n*B(a,b)+v;
}
function fmt(x,d=9n){const y=up(x,S/10n**d),z=10n**d;return (y/z)+"."+String(y%z).padStart(Number(d),"0");}

function unitloglo(a,b){
 const p=a-b,q=a+b;let t=0n;for(let j=0;j<40;j++){const m=BigInt(2*j+1);t+=2n*S*p**m/(q**m*m);}return t;
}
function loglo(a,b=1n){let k=0n;while(a>2n*b){k++;b*=2n;}return k*unitloglo(2n,1n)+unitloglo(a,b);}
function Vlog(a,D){
 const n=(D*D-a*a),m=-2n*S*(D*D+a*a)+4n*S*a*D,den=4n*a*D;
 return [(loglo(D,a)*n+m)/den,up(loghi(D,a)*n+m,den)];
}
const D=1000n, vs=[],zp=[],G=[];
for(let a=350n;a<=D;a++){
 const i=Number(a),r=srlo(a,D);
 vs[i]=Vlog(a,D);
 zp[i]=up(S*S*D*D,r*a*a);
 G[i]=a===D?null:up(S*S*D,r*(D-a));
}
function Bn(K){
 const N=BigInt(K+1),den=7n*(S*333n/106n)*srlo(333n,106n)*srlo(N);
 const p=up(64n*S**4n,den), C=up(56n*srhi(355n,113n),15n);
 const out=[];
 let total=0n;
 for(let i=999;i>=350;i--){
  const gg=G[i+1]===null?S:up(p*(G[i]>G[i+1]?G[i]:G[i+1]),S),cap=gg<S?gg:S;
  total+=up((vs[i][1]-vs[i+1][0])*zp[i]*cap*C,S**3n);
  out[i]=total;
 }return out;
}


const eps=2**-49,tiny=2**-1022;
const U=x=>x+Math.abs(x)*eps+tiny,Dn=x=>x-Math.abs(x)*eps-tiny;
const P=(x,y)=>U(x*y),Dl=(x,y)=>Dn(x*y),Q=(x,y)=>U(x/y),
 SU=x=>U(Math.sqrt(Math.max(0,x))),SL=x=>Math.max(0,Dn(Math.sqrt(Math.max(0,x))));
const piU=3.141592653589794,piL=3.141592653589793;
// Rational check: e^(1/2) exceeds a positive Taylor polynomial.
let f18=1n;for(let i=2n;i<=18n;i++)f18*=i;
const dt=(1n<<18n)*f18;let pt=0n,f=1n;
for(let i=0n;i<=18n;i++){if(i>1n)f*=i;pt+=dt/((1n<<i)*f);}
if(pt*606530659712635n<=dt*1000000000000000n)throw Error("critical height maximum not certified");
function powU(x,n){let q=1;while(n){if(n&1)q=P(q,x);x=P(x,x);n>>=1;}return q;}
function eU(x){return Math.min(1,Q(1,powL(Dn(1+Dn(x/128)),128)));}
function powL(x,n){let q=1;while(n){if(n&1)q=Dl(q,x);x=Dl(x,x);n>>=1;}return q;}
function rep(K,a,ng=192,nq=512,nz=128) {
 const k=a/100,kl=Dn(k),ku=U(k),l0=Dn(1-ku),u0=U(1-kl),N=K+1;
 const bn=Bn(K)[10*a],b3=Number(3n*bn)/Number(S);
 const Ts=[];
 for(let v=0;v<nz;v++){
  if(v===0){Ts.push(1);continue;}
  const t=Dn(v/nz); let s=0;
  for(let l=0;l<nq;l++){
   const q=Dn(l/nq),q2=Math.max(0,Dl(q,q));
   const den=Dn(Dl(l0,l0)+Dl(Dl(4,kl),q2));
   const top=P(SU(U(1-q2)),powU(U(1-Dl(t,q2)),N));
   s=U(s+Q(top,den));
  }
  Ts.push(Math.min(1,Q(P(Q(P(4,u0),piL),s),nq)));
 }

 const H=Array.from({length:ng},(_,i)=>{
 if(!i)return .606530659712635;
 const nn=BigInt(ng*ng),bb=BigInt((i+1)*(i+1));
 const E=U(Number(loghi(nn+bb,nn))/Number(S)), L=U(Number(loghi(BigInt(ng),BigInt(i)))/Number(S));
 const L2=Dn(Number(loglo(2n,1n))/Number(S)),lo=Dn(i/ng),hi=U((i+1)/ng);
 const g=U(Q(E,Dl(2,lo))+P(hi,Math.max(0,U(L+U(U(E-L2)/2)))));
 return Math.min(.606530659712635,P(hi,U(.5+L)),g);});
 let X=0,O0=0;
 for(let i=0;i<ng;i++)for(let j=0;j<=i;j++){
  const rl=Math.max(0,Dn(i/ng)),ru=U((i+1)/ng),sl=Math.max(0,Dn(j/ng)),su=U((j+1)/ng);
  const dr=Math.max(0,Dn(rl-su)), er=eU(Dl(N/4,Dl(dr,dr)));
  const bprod=Dl(SL(Dn(1-P(ru,ru))),SL(Dn(1-P(su,su))));

  let an=1;
  if(rl>0&&bprod>0){

    let F=Q(P(U(1+P(rl,rl)),U(1+SU(U(1-Dl(rl,rl))))),Dl(4,rl));
    const d=Q(SU(U(1-Dl(rl,rl))),Dn(1+rl));
    const p=Q(SU(U(1-Dl(sl,sl))),Dn(1+sl));
    const q=P(d,p);
    if(q<1){
     const h=powU(q,4),d0=Dn(1-h);
     if(d0>0){
      const d1=P(P(U(1+ru),U(1+su)),q);
      const d3=P(P(U(1-rl),U(1-sl)),powU(q,3));
      const W=Q(U(U(1+h)+P(.5,U(d1+d3))),d0);
      F=Math.min(F,P(.5,W));
     }
    }
    const xi0=Dl(N,bprod), F0=Q(SU(piU),SL(xi0));
    const F1=U(Q(P(2,F0),3)+P(Q(4,3),eU(Dl(.25,xi0))));
    const F2=U(Q(F0,SL(2))+eU(Dl(.5,xi0)));
    an=Math.min(1,P(F,Math.min(F0,F1,F2)));
    const ap=P(.25,P(U(1+ru),U(1+su)));
    if(ap<=.5){
      // Positive wrapped-Cauchy majorant in Fourier coefficients.
      for(const [l,cosLo,cosHi] of [[1/8,SL(Dl(.5,Dn(1+SL(.5)))),SU(P(.5,U(1+SU(.5))))],
            [1/6,SL(.75),SU(.75)],[1/4,SL(.5),SU(.5)]]){
        const cc=Math.min(1,U(U(U(1+l)*.25+P(P(.5,U(1-l)),ap))+Q(P(.5,l),cosLo)));
        const ee=eU(Dl(Dl(.5,xi0),Dn(1-cosHi)));
        an=Math.min(an,U(cc+P(U(1-cc),ee)));
      }
    }
  }
  const t=Ts[Math.max(0,Math.min(nz-1,Math.floor(Dl(Dl(rl,sl),nz))))];
  const vol=Q(Q(P(Q(1,ng),Q(1,ng)),Dn(1+Dl(rl,rl))),Dn(1+Dl(sl,sl)));
  const val=P(P(P(vol,t),an),er);
  const rat=i===j||j===i-1||rl===0?1:Math.min(1,Q(su,rl));
  X=U(X+P(P(i===j?1:2,val),rat));
  O0=U(O0+P(val,i===j?H[i]:U(H[i]+H[j])));
 }
 const value=U(U(P(P(16,P(piU,SU(piU))),X)+P(P(128,SU(piU)),O0))+U(b3));
 return {K,a,b3,X,O0,value};
}
for(const K of [100,128,256,512,768,1000]){
 let best=null;
 for(const a of [46,50,54,58,62,66]){const v=rep(K,a);if(best===null||v.value<best.value)best=v;}
 console.log(JSON.stringify(best));
}
