'use strict';
function createScalarTable(){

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
function tableNode(m){
 if(m===0)return [0n,0n];
 const b=BigInt(m),pn=b*b,pd=384n*384n;
 let l=H,h=H,el=H,eh=H,fl=H,fh=H;
 for(let k=1;k<=N;k++){
   const dk=pd*BigInt(k);
   l=down(l*pn,dk);h=up(h*pn,dk);
   el+=l;eh+=h;
   const df=BigInt(2*k+1),x=down(l,df),y=up(h,df);
   if(k%2){fl-=y;fh-=x;}else{fl+=x;fh+=y;}
 }
 const E=[el,eh+1n], F=[fl-1n,fh];
 const T=mul(rational(2n*b,384n),IP),ef=mul(T,F),c=sub([H,H],ef),G=mul(E,c);
 return clip(sub(plus1(T),mul(plus1(rational(2n*pn,pd)),G)));
}
const GCD=(a,b)=>b?GCD(b,a%b):a;
const oddLCM=Array.from({length:N+1},(_,i)=>2n*BigInt(i)+1n).reduce((a,b)=>a/GCD(a,b)*b,1n);
function anchor(m){
 const S=1n<<512n,Q=384n**2n,b=BigInt(m),P=b*b;
 let e=1n,c=oddLCM,den=1n,power=1n;
 for(let k=1;k<=N;k++){
  const d=BigInt(k)*Q;power*=P;den*=d;
  e=e*d+power;
  c=c*d+(k%2?-power:power)*(oddLCM/BigInt(2*k+1));
 }
 const erTail=1n<<112n; // 2^-400 at scale 2^512, conservative for both
 const E=rational(e,den,S),F=rational(c,den*oddLCM,S);
 E[1]+=2n*erTail;F[0]-=erTail;
 const T=mul(rational(2n*b,384n,S),invSqrtPi(S),S),cc=sub([S,S],mul(T,F,S)),g=mul(E,cc,S);
 return clip(sub(plus1(T,S),mul(plus1(rational(2n*P,Q,S),S),g,S)),S);
}
const table=[];
let max=0n,windex=0, rawChecksum=7n, packedChecksum=11n;
for(let m=0;m<=3840;m++){
 if(Date.now()-T0>56000)throw Error("table cap");
 const c=tableNode(m),w=width(c);
 if(w>H/(1n<<80n))throw Error("node box too wide");
 if(w>max){max=w;windex=m;}
 const v=[down(c[0],stride),up(c[1],stride)];
 if(v[1]-v[0]>1n<<48n)throw Error("packed node too wide");
 table.push(v);
 rawChecksum=(rawChecksum*1009n+c[0]+17n*c[1])%1000000007n;
 packedChecksum=(packedChecksum*1013n+v[0]+19n*v[1])%1000000009n;
}
const tableMS=Date.now()-T0;
const points=[1,7,32,127,383,384,777,1537,2881,3839,3840],shift=(1n<<384n);
for(const m of points){
 const c=anchor(m),v=table[m];
 if(v[0]*shift>c[0]||v[1]*shift<c[1])throw Error("independent exact rational series miss at "+m);
}
const interpError=up(75n*pack,1944n*128n**4n);
function evalOnCell(i,x){
 const base=BigInt(i)*pack, v=[128n*x[0]-base,128n*x[1]-base], u=times(clip(v,pack),3n);let out=[0n,0n];
 for(let k=0;k<4;k++){
  let w=[pack,pack],den=1;
  for(let j=0;j<4;j++)if(j!==k){w=mul(w,sub(u,[BigInt(j)*pack,BigInt(j)*pack]),pack);den*=k-j;}
  w=den>0?divInt(w,BigInt(den)):times(divInt(w,BigInt(-den)),-1n);
  out=add(out,mul(w,table[3*i+k],pack));
 }
 return clip([out[0]-interpError,out[1]+interpError],pack);
}
function evalA(x){
 if(x[0]<0n||x[1]>10n*pack||x[1]<x[0])throw Error("invalid input a interval");
 let lo=128n*x[0]/pack,hi=128n*x[1]/pack; if(lo===1280n)lo=1279n;if(hi===1280n)hi=1279n;
 let min=pack,max=0n;
 for(let i=lo;i<=hi;i++){
  const L=i*pack/128n,U=(i+1n)*pack/128n;
  const v=evalOnCell(Number(i),[x[0]>L?x[0]:L,x[1]<U?x[1]:U]);
  if(v[0]<min)min=v[0];if(v[1]>max)max=v[1];
 }
 return [min,max];
}
function evalP(p){
 if(p[0]<0n||p[1]>100n*pack)throw Error("p out of table");
 const l=sqrtFloor(p[0]*pack), u=sqrtFloor(p[1]*pack)+1n;
 return evalA([l,u<10n*pack?u:10n*pack]);
}
const sent=[];
for(const [n,d] of [[0n,1n],[1n,65536n],[1n,17n],[1n,1n],[7n,2n],[100n,3n],[96n,1n],[100n,1n]]){
 const v=evalP(rational(n,d,pack));if(width(v)*1000000000n>pack)throw Error("scalar interpolation wider than target");
 sent.push([n.toString(),d.toString(),Number(v[0])/Number(pack),Number(v[1])/Number(pack)]);
}
return {table,evalA,evalP,rational,pack,receipt:{nodes:table.length,tableMS,elapsed:Date.now()-T0,anchorCount:points.length,windex,maxWidthTicks:String(max),maxWidthPower:precision.toString(),interpolationPadTicks:String(interpError),tableScalePower:"128",rawChecksum:Number(rawChecksum),packedChecksum:Number(packedChecksum),sent}};

}
if(require.main===module)console.log(JSON.stringify(createScalarTable().receipt));
module.exports=createScalarTable;
