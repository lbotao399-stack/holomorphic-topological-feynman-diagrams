
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
function h(x){let L=x,U=x,tl=x,tu=x,a=lo(x,x),b=hi(x,x);for(let j=1n;j<=10n;j++){tl=lo(tl,a)/j;tu=(hi(tu,b)+j-1n)/j;let l=tl/(2n*j+1n),u=(tu+2n*j)/(2n*j+1n);if(j%2n){L-=u;U-=l}else{L+=l;U+=u}}return [L-(hi(tu,b)+10n)/11n/23n-1n,U]}

const NS=512,NY=256,hTop=h(o)[1];
function IminusUpper(q){
 let moment=o,power=o,sum=z;
 for(let n=1n;n<=8n;n++){
  moment=(hi(moment,2n*o*n)+2n*n)/(2n*n+1n);
  power=(hi(power,q)+n-1n)/n;
  sum+=hi(power,moment);
 }
 return sum+8268n; // 3/9! < 8268/10^9
}
let S=z,S1=z,S4=z;
for(let i=0;i<NS;i++){
 let sa=r(4*i,NS),sb=r(4*(i+1),NS),L=lo(sa,sa),U=hi(sb,sb),E=exp(4n*U)[0];
 let pos=z,neg=z;
 for(let j=0;j<NY;j++){
   let a=r(j,NY),b=r(j+1,NY),a2=lo(a,a),b2=hi(b,b),b4=hi(b2,b2),a4=lo(a2,a2);
   let dL=(o-b2)/4n,dH=(o-a2+3n)/4n,Q0=dl(L,L+dH),Q1=dh(U,U+dL),q=hi(Q1,b2);
   let rt=isq(Q0*K), H0=lo(rt,exp(q)[0]);
   let bracket=2n*o-(3n*b2+1n)/2n-(b4+3n)/4n;
   let diff=Q0-IminusUpper(q);
   let C0=3n*a2+a4/4n,C1=3n*b2+(b4+3n)/4n;
   bracket+=diff>=0n?lo(diff,C0):-hi(-diff,C1);
   if(bracket>0n)neg+=lo(H0,bracket);
   let W=2n*o+(3n*b2+1n)/2n;
   pos+=hi(W,hTop-h(rt)[0]);
 }
 let net=pos-lo(E,neg);
 if(net>0n){S+=net;let kp=B=>{let v=o+L/BigInt(B);return dh(o,lo(lo(v,v),lo(v,v)))};S1+=hi(kp(1),net);S4+=hi(kp(4),net);}
}
const up=(4n*S+BigInt(NS*NY)-1n)/BigInt(NS*NY)+18209n*1000n; // tail < .018209
if(1000n*up>=270n*K)throw Error("shared signed profile upper "+String(up));
let den=BigInt(NS*NY), band=(Y,B)=>(4n*Y+den-1n)/den+(5n*BigInt(B)**4n*K+16n*9n*4n**9n-1n)/(16n*9n*4n**9n);
let u1=band(S1,1),u4=band(S4,4);
if(1000n*u1>=191n*K || 1000n*u4>=205n*K) throw Error("band guard");
console.log(String(up),String(u1),String(u4),String(K));
