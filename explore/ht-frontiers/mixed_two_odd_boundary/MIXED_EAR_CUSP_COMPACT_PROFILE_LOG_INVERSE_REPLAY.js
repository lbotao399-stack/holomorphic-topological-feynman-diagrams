// Portable integer replay of Chebyshev correction and sharp inverse lower examples.
const abs=x=>x<0n?-x:x;
function choose(n,k){let p=1n;for(let j=1n;j<=k;j++)p=p*(n-j+1n)/j;return p;}
const fact=n=>choose(n,n)*Array.from({length:Number(n)},(_,j)=>BigInt(j+1)).reduce((x,y)=>x*y,1n);
let P=[1n],Q=[1n,-2n];
for(let n=1n;n<=64n;n++){
 const norm=Q.reduce((s,x)=>s+abs(x),0n);if(norm>7n**n)throw Error("Chebyshev coefficient norm");
 if(n>=11n){
  let prod=1n,odd=1n;for(let j=0n;j<11n;j++){prod*=n*n-j*j;odd*=2n*j+1n;}
  if(Q[11]*fact(11n)*odd!==(-2n)**11n*prod)throw Error("correction coefficient");
 }
 const R=Array(Q.length+1).fill(0n);
 for(let j=0;j<Q.length;j++){R[j]+=2n*Q[j];R[j+1]-=4n*Q[j];}
 for(let j=0;j<P.length;j++)R[j]-=P[j];
 [P,Q]=[Q,R];
}
for(let n=1n;n<=32n;n++){
 let sums=Array(Number(n)).fill(0n),cum=0n,w1Numer=0n;
 for(let j=0n;j<=n;j++){
  let v=(j%2n?-1n:1n)*choose(n,j);cum+=v;if(j<n)w1Numer+=abs(cum);
  for(let k=0n;k<n;k++)sums[Number(k)]+=v*(n+2n*j)**k;
 }
 if(sums.some(x=>x!==0n)||w1Numer!==2n**(n-1n))throw Error("alternating moments/W1");
}
if(!(196n<217n&&217n<225n)||343n*4096n>=2n**21n||8n*343n>=4096n)throw Error("analytic rates");
console.log("Chebyshev missing-term corrector, exact alternating moment cancellation, W1=1/(2n), quantitative log bases verified.");
