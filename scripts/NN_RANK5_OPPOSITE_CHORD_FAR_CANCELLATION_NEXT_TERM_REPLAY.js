const Q=(a,b=1n)=>[a,b],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],eq=(a,b)=>a[0]*b[1]===a[1]*b[0];
const beta=mul(Q(128n,315n),Q(6615n,32768n));
if(!eq(beta,Q(21n,256n)))throw Error("Gamma expectation");
const I=mul(Q(-16n),beta),Kprime=mul(Q(1n,63n),I);
if(!eq(I,Q(-21n,16n))||!eq(Kprime,Q(-1n,48n))||!eq(mul(Q(2n),Kprime),Q(-1n,24n)))throw Error("far slope");
console.log("opp NN far cancellation next coefficient -1/24");