'use strict';
const e0=2**-49, tiny=2**-100;
const I=x=>[x,x], oL=x=>x-e0*Math.abs(x)-tiny, oU=x=>x+e0*Math.abs(x)+tiny;
const out=(x,y)=>[oL(x),oU(y)], A=(a,b)=>out(a[0]+b[0],a[1]+b[1]), S=(a,b)=>out(a[0]-b[1],a[1]-b[0]), N=a=>[-a[1],-a[0]];
const M=(a,b)=>{let p=a[0]*b[0],q=a[0]*b[1],r=a[1]*b[0],s=a[1]*b[1];return out(Math.min(p,q,r,s),Math.max(p,q,r,s));};
const clip=a=>[Math.max(0,a[0]),Math.max(0,a[1])], unit=a=>[Math.max(0,a[0]),Math.min(1,a[1])];
const Q=a=>a[0]>=0?out(a[0]*a[0],a[1]*a[1]):a[1]<=0?out(a[1]*a[1],a[0]*a[0]):[0,oU(Math.max(a[0]*a[0],a[1]*a[1]))];
const D=(a,b)=>{if(!(b[0]>0))throw Error("den");return M(a,out(1/b[1],1/b[0]));};
const Rt=x=>{const a=Math.sqrt(Math.max(0,x[0])),b=Math.sqrt(x[1]),l=Math.max(0,a*(1-2**-47)-tiny),u=b*(1+2**-47)+tiny;
  const v=l===0?0:oU(l*l);if(v>x[0]&&x[0]>0||oL(u*u)<x[1])throw Error("sqrt certificate");return [l,u];};
const PI=[3.14159265358979,3.14159265358980],SP=Rt(PI),ONE=I(1),Z=I(0),TWO=I(2);
function getPhi(x){
 let t=I(x),f=t,xx=Q(t);
 for(let k=1;k<=36;k++){t=D(M(t,N(xx)),I(k));f=A(f,D(t,I(2*k+1)));}
 return [S(f,D(M(t,xx),I(37*75)))[0],f[1]];
}
const phi1=getPhi(1);
const CE0=new Float64Array(48*4096+1), CE1=new Float64Array(48*4096+1);
{
 // Rigorous endpoint table via alternating Taylor for exp(-1/4096), then exact interval multiplication.
 const D0=4096,z0=I(1/D0);let t=ONE,z=ONE;
 for(let k=1;k<=8;k++){t=D(M(t,N(z0)),I(k));z=A(z,t);}
 const p=[S(z,D(M(t,z0),I(9)))[0],z[1]];
 let a=ONE;
 for(let j=0;j<=48*D0;j++){CE0[j]=a[0];CE1[j]=a[1];a=M(a,p);}
}
function ept(t){
 if(t<=0)return ONE;if(t>=48)return [0,2**-68];
 const i=Math.floor(t*4096),b=t-i/4096,a=[CE0[i],CE1[i]];
 // 0<=b<1/4096 dyadic exact by Sterbenz; alternating degree 2 with sign-known cubic error.
 const bq=Q(I(b)),up=A(S(ONE,I(b)),M(I(.5),bq));
 return M(a,[S(up,D(M(bq,I(b)),I(6)))[0],up[1]]);
}
const ep=t=>[ept(t[1])[0],ept(t[0])[1]];

const Iv=out,A2=A,V2=M,S2=S,nc=I,sq=Q,rv=D,expI=ep,PHI1=phi1;
const JA=(v,d=nc(0),c=nc(0))=>[v,d,c], jc=x=>JA(nc(x)), jv=x=>JA(x);
const jadd=(a,b)=>[A2(a[0],b[0]),A2(a[1],b[1]),A2(a[2],b[2])];
const jneg=a=>a.map(x=>[-x[1],-x[0]]), jsub=(a,b)=>jadd(a,jneg(b));
const jmul=(a,b)=>[V2(a[0],b[0]),A2(V2(a[1],b[0]),V2(a[0],b[1])),A2(A2(V2(a[2],b[0]),V2(a[0],b[2])),V2(nc(2),V2(a[1],b[1])))];
function jinv(a){
 if(a[0][0]<=0)throw Error('invalid radial inverse');
 const b=rv(nc(1),a[0]),b2=sq(b),b3=V2(b,b2);
 return [b,V2([-a[1][1],-a[1][0]],b2),S2(V2(nc(2),V2(sq(a[1]),b3)),V2(a[2],b2))];
}
function jexp(a){const E=expI(a[0]);return [E,V2([-a[1][1],-a[1][0]],E),V2(S2(sq(a[1]),a[2]),E)];}
function jpow(a,n){let v=jc(1);for(let i=0;i<n;i++)v=jmul(a,v);return v;}



const td=(v,d=jc(0),e=jc(0))=>[v,d,e],tc=x=>td(jc(x)),tv=x=>td(jv(x));
const tadd=(a,b)=>td(jadd(a[0],b[0]),jadd(a[1],b[1]),jadd(a[2],b[2]));
const tneg=a=>td(jneg(a[0]),jneg(a[1]),jneg(a[2])),tsub=(a,b)=>tadd(a,tneg(b));
const tmul=(a,b)=>td(jmul(a[0],b[0]),jadd(jmul(a[1],b[0]),jmul(a[0],b[1])),jadd(jadd(jmul(a[2],b[0]),jmul(a[0],b[2])),jmul(jc(2),jmul(a[1],b[1]))));
function tinv(a){
 const v=jinv(a[0]),v2=jmul(v,v);
 return td(v,jneg(jmul(v2,a[1])),jsub(jmul(jc(2),jmul(jmul(v2,v),jmul(a[1],a[1]))),jmul(v2,a[2])));
}
function texp(a){const v=jexp(a[0]);return td(v,jneg(jmul(v,a[1])),jmul(v,jsub(jmul(a[1],a[1]),a[2])));}
const tp=(a,n)=>{let v=tc(1);for(let i=0;i<n;i++)v=tmul(v,a);return v;};

const wl=25/16,wu=500/313,W=td(jv(Iv(wl,wu)),jc(1)),W2=tmul(W,W);
const M0=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
function ang(Y,H,S){
 const K=tadd(tc(.25),Y),IK=tinv(K),rho=tmul(tadd(Y,tmul(tc(.25),tmul(S,S))),IK),A=tsub(tc(1),H);
 const E0=tmul(rho,tadd(tmul(W2,tmul(H,H)),tmul(A,A)));
 const B=tmul(tadd(W2,tc(1)),Y),X=tmul(tc(2),tmul(W,tmul(Y,rho)));
 const Eplus=tadd(E0,tadd(B,X));
 const Z=tsub(W,tc(1));
 const Eminus=tadd(E0,tadd(tmul(Y,tmul(Z,Z)),tmul(tc(2),tmul(W,tmul(Y,tsub(tc(1),rho))))));
 const Pp=tmul(tsub(tadd(Eplus,W),tc(.5)),texp(Eplus)),Pm=tmul(tsub(tsub(Eminus,W),tc(.5)),texp(Eminus));
 return tmul(tmul(tc(1/8),tmul(IK,tp(tadd(tc(.5),H),4))),tadd(Pp,Pm));
}
function scalar(Y){
 function Phi(t){return getPhi(t);}
 const i=Iv(wl,wu),E=expI(sq(i)),h=td(jv([Phi(wl)[0],Phi(wu)[1]]),jv(E),jv(V2(nc(-2),V2(i,E))));
 const am=tsub(W,tc(1)),ap=tadd(W,tc(1)),s=tmul(am,texp(tmul(tmul(am,am),Y))),p=tmul(ap,texp(tmul(tmul(ap,ap),Y)));
 return tmul(tc(-1/32),tsub(tmul(tc(81),tmul(h,tadd(s,p))),tmul(tv(PHI1),tsub(s,p))));
}

const results=[];
for(const maxY of [1/256,1/64]){
 const K=16,Co=[0,0,0],Do=[0,0,0],y=Iv(0,maxY);
 for(let i=0;i<K;i++)for(let j=0;j<K;j++){
  const h=Iv(i/K,(i+1)/K),S=tv(Iv(j/K,(j+1)/K)),
   a=ang(tv(y),td(JA(h,nc(1))),S),b=ang(td(JA(y,nc(1))),tv(h),S);
  for(let k=0;k<3;k++){Co[k]=Math.max(Co[k],M0(a[k][1]));Do[k]=Math.max(Do[k],M0(b[k][1]));}
 }
 const P=scalar(td(JA(y,nc(1)))).map(x=>M0(x[1]));
 results.push({maxY,headR:Co.map(x=>oU(2*x)),headL:Do.map((x,i)=>oU(2*x+P[i])),P});
}
console.log(JSON.stringify(results));
