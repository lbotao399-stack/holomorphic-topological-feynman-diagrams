
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
function h(x){let L=x,U=x,tl=x,tu=x,a=lo(x,x),b=hi(x,x);for(let j=1n;j<=10n;j++){tl=lo(tl,a)/j;tu=(hi(tu,b)+j-1n)/j;let l=tl/(2n*j+1n),u=(tu+2n*j)/(2n*j+1n);if(j%2n){L-=u;U-=l}else{L+=l;U+=u}}return [L-(hi(tu,b)+10n)/11n/23n-1n,U]}
function calc(N){let L=0n,U=0n;for(let i=0;i<N;i++){let sa=r(2*i,N),sb=r(2*(i+1),N),la=lo(sa,sa),lb=hi(sb,sb),eL=exp(4n*lb)[0],eU=exp(4n*la)[1];for(let j=0;j<N;j++){let a=r(j,N),b=r(j+1,N),dL=(o-hi(b,b))/4n,dU=(o-lo(a,a)+3n)/4n,Qa=dl(la,la+dU),Qb=lb+dL===0n?o:dh(lb,lb+dL),qL=isq(Qa*K),qU=isq(Qb*K)+1n;
let tL=lo(a,qL),tU=hi(b,qU),Clo=3n*a+lo(lo(a,a),a)/4n,Chi=3n*b+(hi(hi(b,b),b)+3n)/4n;
// Y=2+(9/2)y²+(1/4)y⁴
let Ylo=2n*o+9n*lo(a,a)/2n+lo(lo(a,a),lo(a,a))/4n,Yhi=2n*o+(9n*hi(b,b)+1n)/2n+(hi(hi(b,b),hi(b,b))+3n)/4n;
let AL=lo(lo(o+8n*la,Clo),h(tL)[0]<0n?0n:h(tL)[0]),AU=hi(hi(o+8n*lb,Chi),h(tU)[1]);
let BL=lo(lo(Ylo,qL),exp(hi(tU,tU))[0]),BU=hi(hi(Yhi,qU),exp(lo(tL,tL))[1]);
L+=lo(eL,AL)-hi(eU,BU);U+=hi(eU,AU)-lo(eL,BL)
}}return [L,U]}

const [L,U]=calc(128), den=128n*128n*K;
if(2000n*L < -163n*den || 2000n*U > 20n*den) throw Error("plateau enclosure");
console.log(String(L),String(U),String(den));