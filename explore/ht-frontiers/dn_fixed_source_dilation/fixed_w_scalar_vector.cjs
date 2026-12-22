'use strict';
function build(){
const precision=384n, H=1n<<precision, pack=1n<<128n, stride=H/pack,N=512,T0=Date.now();
const abs=x=>x<0n?-x:x;
const down=(x,d)=>{if(d<=0n)throw Error("nonpositive divisor");return x>=0n?x/d:-((-x+d-1n)/d);};
const up=(x,d)=>-down(-x,d);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const mul=(a,b,S=H)=>{const p=a.flatMap(x=>b.map(y=>x*y)),l=p.reduce((a,b)=>a<b?a:b),h=p.reduce((a,b)=>a>b?a:b);return[down(l,S),up(h,S)];};
const times=(a,k)=>k>=0n?[k*a[0],k*a[1]]:[k*a[1],k*a[0]];
const plus1=(x,S=H)=>add([S,S],x);
const rational=(n,d,S=H)=>[down(n*S,d),up(n*S,d)];
const divInt=(a,d)=>[down(a[0],d),up(a[1],d)];
const clip=(a,S=H)=>{const p=[a[0]<0n?0n:a[0],a[1]>S?S:a[1]];if(p[1]<p[0])throw Error("clip interval empty");return p;};
const width=a=>a[1]-a[0];
function sqrtFloor(x){if(x<0n)throw Error("sqrt sign");if(x<2n)return x;let b=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let c=(b+x/b)>>1n;if(c>=b)return b;b=c;}}
function atanInv(b,S){
 let lo=0n,hi=0n,B=b,bs=b*b;
 for(let k=0;k<160;k++, B*=bs){const q=BigInt(2*k+1)*B,l=S/q,h=up(S,q);if(k%2){lo-=h;hi-=l;}else{lo+=l;hi+=h;}}
 const tail=up(S,321n*B);
 return [lo,hi+tail]; // even term count 160: next term positive
}
function invSqrtPi(S){
 const pi=sub(times(atanInv(5n,S),16n),times(atanInv(239n,S),4n));
 const low=sqrtFloor(pi[0]*S),high=sqrtFloor(pi[1]*S)+1n;
 return [down(S*S,high),up(S*S,low)];
}
const IP=invSqrtPi(H);
const fact513=Array.from({length:513},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
if(100n**513n*(1n<<400n)>=fact513)throw Error("exact Taylor tail failed");

function packVector(a,b,S,E,G){
 const p=rational(a*a,b*b,S),ap=rational(a,b,S),p2=mul(p,p,S),root=mul(ap,invSqrtPi(S),S);
 const L=clip(sub(plus1(times(root,2n),S),mul(plus1(times(p,2n),S),G,S)),S);
 const Q1=sub(mul(times(plus1(p,S),2n),root,S),mul(mul(p,plus1(add(times(p,2n),[2n*S,2n*S]),S),S),G,S));
 const Q2=sub(mul(sub(add(times(p,4n),times(p2,2n)),[S,S]),root,S),mul(mul(p2,add(times(p,2n),[5n*S,5n*S]),S),G,S));
 const a1=[Q1[0]<0n?0n:Q1[0],Q1[1]>S?S:Q1[1]],a2=[Q2[0]<-2n*S?-2n*S:Q2[0],Q2[1]>0n?0n:Q2[1]];
 if(a1[0]>a1[1]||a2[0]>a2[1])throw Error("physical derivative sign clip inconsistent");
 return [L,a1,a2];
}
function tableNode(m){
 if(m===0)return [[0n,0n],[0n,0n],[0n,0n]];
 const b=BigInt(m),pn=b*b,pd=384n*384n;
 let l=H,h=H,el=H,eh=H,fl=H,fh=H;
 for(let k=1;k<=N;k++){
   const dk=pd*BigInt(k);
   l=down(l*pn,dk);h=up(h*pn,dk);el+=l;eh+=h;
   const df=BigInt(2*k+1),x=down(l,df),y=up(h,df);
   if(k%2){fl-=y;fh-=x;}else{fl+=x;fh+=y;}
 }
 const E=[el,eh+1n], F=[fl-1n,fh], T=mul(rational(2n*b,384n),IP),ef=mul(T,F),G=mul(E,sub([H,H],ef));
 return packVector(b,384n,H,E,G);
}
const GCD=(a,b)=>b?GCD(b,a%b):a;
const oddLCM=Array.from({length:N+1},(_,i)=>2n*BigInt(i)+1n).reduce((a,b)=>a/GCD(a,b)*b,1n);
function anchor(m){
 const S=1n<<512n,Q=384n**2n,b=BigInt(m),P=b*b;
 let e=1n,c=oddLCM,den=1n,power=1n;
 for(let k=1;k<=N;k++){
  const d=BigInt(k)*Q;power*=P;den*=d;
  e=e*d+power;c=c*d+(k%2?-power:power)*(oddLCM/BigInt(2*k+1));
 }
 const erTail=1n<<112n;
 const E=rational(e,den,S),F=rational(c,den*oddLCM,S);
 E[1]+=2n*erTail;F[0]-=erTail;
 const T=mul(rational(2n*b,384n,S),invSqrtPi(S),S),G=mul(E,sub([S,S],mul(T,F,S)),S);
 return packVector(b,384n,S,E,G);
}
const table=[],max=[0n,0n,0n],ck=[1n,3n,5n];
for(let m=0;m<=3840;m++){
 if(Date.now()-T0>65000)throw Error("vector table cap");
 const c=tableNode(m),d=c.map(([a,b],l)=>{let w=b-a;if(w>max[l])max[l]=w;if(w>H/(1n<<72n))throw Error("node box too wide");const u=[down(a,stride),up(b,stride)];ck[l]=(ck[l]*1013n+u[0]+19n*u[1])%1000000009n;return u;});
 table.push(d);
}
const tableMS=Date.now()-T0,points=[1,32,127,383,777,1537,2881,3839,3840],shift=1n<<384n;
for(const m of points){
 const c=anchor(m),v=table[m];for(let l=0;l<3;l++){
  if(v[l][0]*shift>c[l][0]||v[l][1]*shift<c[l][1])throw Error("independent vector exact series miss at "+m+" component "+l);
 }
}
const interp=[75n,1450n,29000n].map(x=>up(x*pack,1944n*128n**4n));
function evalCell(i,x){
 const base=BigInt(i)*pack,v=[128n*x[0]-base,128n*x[1]-base],u=times(clip(v,pack),3n),o=[[0n,0n],[0n,0n],[0n,0n]];
 for(let k=0;k<4;k++){
  let w=[pack,pack],den=1;
  for(let j=0;j<4;j++)if(j!==k){w=mul(w,sub(u,[BigInt(j)*pack,BigInt(j)*pack]),pack);den*=k-j;}
  w=den>0?divInt(w,BigInt(den)):times(divInt(w,BigInt(-den)),-1n);
  for(let l=0;l<3;l++)o[l]=add(o[l],mul(w,table[3*i+k][l],pack));
 }
 return o.map(([a,b],l)=>{
  const x=a-interp[l],y=b+interp[l],lo=l===2?-2n*pack:0n,hi=l===2?0n:pack;
  const v=[x<lo?lo:x,y>hi?hi:y];if(v[0]>v[1])throw Error("scalar bound mismatch");return v;
 });
}
function evalA(x){
 if(x[0]<0n||x[1]>10n*pack||x[1]<x[0])throw Error("invalid input a");
 let lo=128n*x[0]/pack,hi=128n*x[1]/pack;if(lo===1280n)lo=1279n;if(hi===1280n)hi=1279n;
 const out=Array(3).fill(null);
 for(let i=lo;i<=hi;i++){
  const a=i*pack/128n,b=(i+1n)*pack/128n,v=evalCell(Number(i),[x[0]>a?x[0]:a,x[1]<b?x[1]:b]);
  for(let j=0;j<3;j++)out[j]=out[j]?[out[j][0]<v[j][0]?out[j][0]:v[j][0],out[j][1]>v[j][1]?out[j][1]:v[j][1]]:v[j];
 }
 return out;
}
function evalP(p){
 if(p[0]<0n||p[1]>100n*pack)throw Error("p out of table");
 const lo=sqrtFloor(p[0]*pack),hi=sqrtFloor(p[1]*pack)+1n;
 return evalA([lo,hi<10n*pack?hi:10n*pack]);
}
const sent=[];for(const [a,b] of [[0n,1n],[1n,65536n],[1n,17n],[1n,1n],[100n,3n],[96n,1n],[100n,1n]]){
 const v=evalP(rational(a,b,pack));
 for(let l=0;l<3;l++)if(width(v[l])*(l===0?1000000000n:l===1?100000000n:1000000n)>pack)throw Error("vector sentinel target");
 sent.push([a.toString(),b.toString(),v.map(u=>u.map(x=>Number(x)/Number(pack)))]);
}
return {evalA,evalP,pack,rational,receipt:{nodes:table.length,tableMS,elapsed:Date.now()-T0,anchorCount:3*points.length,maximumRawWidthBits:max.map(x=>x.toString(2).length),interpolationPadTicks:interp.map(String),checksums:ck.map(String),sent}};
}
if(require.main===module)console.log(JSON.stringify(build().receipt));
module.exports=build;
