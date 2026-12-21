
const Q=(n,d=1n)=>[n,d], mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],div=(a,b)=>[a[0]*b[1],a[1]*b[0]],add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],sub=(a,b)=>add(a,[-b[0],b[1]]),pow=(a,k)=>[a[0]**k,a[1]**k],gt=(a,b)=>a[0]*b[1]>a[1]*b[0];
const r=Q(1n,10n),r2=pow(r,2n);
const active=mul(Q(40n,693n),div(sub(Q(1n),r),mul(add(Q(1n),r),pow(add(Q(1n),r2),2n))));
const B=div(mul(Q(8n*128n,231n),Q(8n,25n)),mul(sub(Q(1n),r),pow(sub(Q(1n),r2),2n)));
const W=div(mul(mul(Q(32n*640n,1001n),Q(8n,25n)),add(Q(1n),r2)),mul(sub(Q(1n),r),pow(sub(Q(1n),r2),4n)));
const minus=sub(active,mul(Q(2n),add(mul(B,Q(9923n,1000000n)),mul(W,Q(579n,1000000n)))));
const plus=sub(active,mul(Q(2n),add(mul(B,Q(4595n,1000000n)),mul(W,Q(1538n,1000000n)))));
for(let x of [minus,plus])if(!gt(x,Q(1n,250n)))throw Error("pointwise tail margin");
const positive=mul(mul(mul(mul(mul(Q(24n,5n),Q(1n,8n)),Q(3n,8n)),Q(1n,64n)),Q(1n,250n)),Q(1n,6n));
if(!gt(positive,Q(1n,500000n)))throw Error("positive physical window");
if(!(20n**19n>2n*500000n*8n*479001600n*4n**12n))throw Error("explicit large center");
console.log([minus,plus,positive].map(([n,d])=>Number(n)/Number(d)));
