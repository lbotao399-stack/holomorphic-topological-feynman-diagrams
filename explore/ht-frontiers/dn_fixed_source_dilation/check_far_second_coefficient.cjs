
"use strict";
const pad=1e-11, PI=[3.14159265358979,3.14159265358980];
const R=x=>[x,x], Iv=(a,b)=>{let e=pad*(1+Math.max(Math.abs(a),Math.abs(b)));return [a-e,b+e];};
const add=(a,b)=>Iv(a[0]+b[0],a[1]+b[1]),sub=(a,b)=>Iv(a[0]-b[1],a[1]-b[0]);
const mul=(a,b)=>{const x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return Iv(Math.min(...x),Math.max(...x));};
const sum=(...x)=>x.reduce(add,R(0));
const sqrt=x=>Iv(Math.sqrt(x[0]),Math.sqrt(x[1])),sqrtPi=sqrt(PI);
const exp=x=>{if(x>=64)return [0,1e-26];if(x<=0)return [1,1];let s=1,p=1;const y=x/128;for(let j=1;j<=30;j++){p*=-y/j;s+=p}for(let j=0;j<7;j++)s*=s;return [Math.max(0,s-pad),Math.min(1,s+pad)];};
const expI=(lo,hi)=>[exp(hi)[0],exp(lo)[1]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const NP=4096, NT=384, NX=192, ER=2048, NR=8*ER, ZMAX=48, NRINT=2048;
const A=[];
const cpL=4/PI[1]/NT,cpH=4/PI[0]/NT;
// Beta-prime both halves at original physical scalar p.
for(let j=0;j<=NP;j++){
 const p=ZMAX*j/NP;let lo=0,hi=0;
 for(let k=0;k<NT;k++){
  const x=k/NT,y=(k+1)/NT,x2=x*x,y2=y*y;
  lo+=cpL*(x2/(1+y2)**2*(1-exp(p*x2)[1])+1/(1+y2)**2*(1-exp(p/y2)[1]));
  hi+=cpH*(y2/(1+x2)**2*(1-exp(p*y2)[0])+1/(1+x2)**2*(1-(x===0?(p===0?1:0):exp(p/x2)[0])));
 }
 A.push([Math.max(0,lo-1e-10),Math.min(1,hi+1e-10)]);
}
function masses(cs,den){
 const n=cs.length;let lcm=1n;for(let i=1n;i<=BigInt(n);i++)lcm=lcm*i/gcd(lcm,i);
 const N=BigInt(NX),pq=lcm*BigInt(den)*N**BigInt(n),sc=10n**20n;
 function prim(i){const x=BigInt(i);let s=0n;for(let k=0;k<n;k++)s+=BigInt(cs[k])*(lcm/BigInt(k+1))*x**BigInt(k+1)*N**BigInt(n-k-1);return s;}
 let out=[],v=prim(0);for(let i=1;i<=NX;i++){
  const next=prim(i),m=next-v;if(m<0n)throw Error('native positive mass');v=next;
  const q=m*sc/pq,z=Number(q)/1e20;out.push([Math.max(0,z-1e-13),z+1e-13]);
 }
 return out;
}
const m0=masses([12,-12,-12,12],5),m1=masses([26,-25,-120,250,-170,39],50);
function Rj(z,m,d){
 let l=d,h=d;
 for(let i=0;i<NX;i++){
  const a=Math.max(0,Math.floor(z*(i/NX)*NP/ZMAX-1e-11)),b=Math.min(NP,Math.ceil(z*((i+1)/NX)*NP/ZMAX+1e-11));
  l+=m[i][0]*A[a][0];h+=m[i][1]*A[b][1];
 }
 return Iv(l,h);
}
const ERLO=Array(NR+1),ERHI=Array(NR+1);ERLO[NR]=0;ERHI[NR]=1e-28;
for(let i=NR-1;i>=0;i--){
 const a=i/ER,b=(i+1)/ER;ERLO[i]=Math.max(0,ERLO[i+1]+exp(b*b)[0]/ER-1e-14);
 ERHI[i]=ERHI[i+1]+exp(a*a)[1]/ER+1e-14;
}
const u=2/sqrtPi[0],l=2/sqrtPi[1];
const zs=[0];for(let k=1;k<=12*64;k++)zs.push(k/64);for(let k=12*16+1;k<=48*16;k++)zs.push(k/16);
const pins=zs.map(z=>[Rj(z,m0,0),Rj(z,m1,.13)]);
const rs=[];
for(let j=0;j<NRINT;j++){
 const a=j/256,b=(j+1)/256,Y=Iv(a*a,b*b),E=expI(a*a,b*b);
 const C=Iv(l*ERLO[(j+1)*8],u*ERHI[j*8]);
 const p0=sum(R(81/32),mul(R(33/16),Y),mul(R(1/4),mul(Y,Y)));
 const p1=sum(R(51),mul(R(36),Y),mul(R(4),mul(Y,Y)));
 const B=sub(mul(sqrtPi,mul(E,p0)),mul(mul(R(1/16),PI),mul(Iv(a,b),mul(p1,C))));
 const BY=sub(mul(R(6),Y),mul(R(4),mul(Y,Y)));const D=mul(mul(R(81/64),sqrtPi),mul(E,BY));
 const G=mul(mul(R(81/32),sqrtPi),E);
 rs.push([a,b,Y,B,D,G]);
}
let total=R(0);
for(let i=0;i<zs.length-1;i++){
 const a=zs[i],b=zs[i+1],Z=Iv(a,b),Z2=mul(Z,Z),E=expI(a,b);
 const P0=[Math.max(0,pins[i][0][0]),pins[i+1][0][1]],P1=[Math.max(0,pins[i][1][0]),pins[i+1][1][1]];
 let q=R(0);
 for(const [r,s,Y,B,D,G] of rs){
  const lo=(a/(a+s*s))**4,hi=(r===0)?1:(b/(b+r*r))**4,K=Iv(lo,hi);
  const vl=(r===0)?0:r*r/(b+r*r),vh=(a===0)?1:s*s/(a+s*s),V=Iv(vl,vh);
  const C=sum(mul(B,sub(R(.5),mul(R(4),V))),D,mul(G,Z));
  const J=sub(mul(P0,C),mul(P1,mul(R(2),mul(Z2,G))));
  q=add(q,mul(K,J));
 }
 total=add(total,mul(mul(E,R((b-a)/256)),q));
}
const exterior=mul(PI,R(227/512*176/525)),full=add(add(total,exterior),Iv(-1e-6,1e-6));
console.log({integral:total,exterior,c2:full,zb:zs.length-1,rb:NRINT});
if(full[0]>0||full[1]<0)console.log("C2_STRICT_SIGN",full[0]>0?"+":"-");
else{console.log("C2_UNRESOLVED");process.exitCode=2;}

