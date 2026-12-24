const Q=(a,b=1n)=>[a,b];
const mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],sub=(a,b)=>[a[0]*b[1]-b[0]*a[1],a[1]*b[1]];
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
for(let v of [Q(128n,729n),Q(49n,250n),mul(mul(Q(9n,10n),Q(100n,81n)),Q(5n,24n))])
 if(!lt(v,Q(1n,4n)))throw Error("negative Wick angular cap");
const mixed=mul(mul(mul(Q(4n),Q(128n,315n)),Q(8n,25n)),Q(1n,20n));
if(!lt(mixed,Q(5n,189n)))throw Error("mixed exceeds one-half active pin");
const residual=sub(Q(10n,189n),mul(Q(2n),mixed));
if(!lt(Q(8n,10000n),residual))throw Error("signed residual not strictly negative");
console.log(Number(residual[0])/Number(residual[1]));
