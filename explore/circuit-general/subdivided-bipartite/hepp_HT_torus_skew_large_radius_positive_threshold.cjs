// Exact upper bounds for large-radius positivity of the skew reversal shape.
const U=200,V=32,R=20000000000n,S=10n**12n,T=R/20n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const qc=new Map();
function root(n){let z=qc.get(n);if(z===undefined){z=isqrt(n*T*T);qc.set(n,z)}return z}
const q=(u,v)=>BigInt(9*u*u+60*u*v+400*v*v);
let H=0n,J=0n,K=0n,count=0;
for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++)if(u!==v){
 const A=q(u+1,v+1),B=q(u,v+1),C=q(u,v),w=BigInt(Math.abs(u-v));
 let d=(A>B?A:B)*C*C;
 if(B>0n&&4n*A*B*C>d)d=4n*A*B*C;
 const n=w*(B?2n:1n)*400n**3n*S;
 H+=ceil(n,d);K+=ceil(400n*n,C*d);
 const a=root(A),b=root(B),c=root(C);
 J+=ceil(22n*400n*w*(a+b+2n*c)*R**5n*S,7n*C*4n*c*(a+b)*(a+c)**2n*(b+c)**2n);
 count++;
}
H+=S/40n; J+=S/1000n; K+=S/20000n;
if(H>=383n*S||J>=383n*S||K>=2395n*S)throw Error("sum upper too large");
const report={count,scale:String(S),Hupper:String(H),Jupper:String(J),Kupper:String(K),spatialTails:["1/40","1/1000","1/20000"],rhoMin:40};
if(typeof console!=="undefined")console.log(JSON.stringify(report));