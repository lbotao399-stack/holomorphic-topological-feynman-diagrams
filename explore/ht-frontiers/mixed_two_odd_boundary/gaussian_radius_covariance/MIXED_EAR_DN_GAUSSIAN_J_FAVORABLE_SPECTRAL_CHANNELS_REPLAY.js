
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
function h(x){let L=x,U=x,tl=x,tu=x,a=lo(x,x),b=hi(x,x);for(let j=1n;j<=10n;j++){tl=lo(tl,a)/j;tu=(hi(tu,b)+j-1n)/j;let l=tl/(2n*j+1n),u=(tu+2n*j)/(2n*j+1n);if(j%2n){L-=u;U-=l}else{L+=l;U+=u}}return [L-(hi(tu,b)+10n)/11n/23n-1n,U]}

const N=512,hTop=h(o)[1];
function pow4lo(x){return lo(lo(x,x),lo(x,x))}
function calc(B){
 let upper=0n;
 for(let i=0;i<N;i++){
  let sa=r((B?4:2)*i,N), sb=r((B?4:2)*(i+1),N),L=lo(sa,sa), H=hi(sb,sb);
  let rad=B?dh(o,pow4lo(o+L/BigInt(B))):exp(4n*L)[1];
  for(let j=0;j<N;j++){
    let y0=r(j,N),y1=r(j+1,N),dL=(o-hi(y1,y1))/4n,dH=(o-lo(y0,y0)+3n)/4n;
    let Q0=dl(L,L+dH),Q1=dh(H,H+dL),q0=isq(Q0*K),q1=isq(Q1*K)+1n;
    let weight=B?2n*o+(3n*hi(y1,y1)+1n)/2n:6n*y1+(hi(hi(y1,y1),y1)+1n)/2n;
    let f=B?hTop-h(q0)[0]:h(hi(y1,q1))[1];
    upper+=hi(hi(rad,weight),f);
  }
 }
 let U=((B?4n:2n)*upper+BigInt(N*N)-1n)/BigInt(N*N);
 // Use 4^-9 rather than float power.
 let tail=B?(5n*BigInt(B)**4n*K+16n*9n*4n**9n-1n)/(16n*9n*4n**9n):1000n;
 return U+tail;
}
let P=calc(0),S1=calc(1),S4=calc(4);
if(1000n*P>=495n*K||1000n*S1>=342n*K||1000n*S4>=411n*K)throw Error("plateau upper "+[P,S1,S4]);
console.log(String(P),String(S1),String(S4),String(K));
