const Q=(n,d=1n)=>[n,d],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],eq=(a,b)=>a[0]*b[1]===a[1]*b[0];
const Ec=mul(mul(Q(25n,384n),Q(128n,315n)),Q(16n,11n));
const Kc=mul(Q(8n,11n),Q(5n,189n));
if(!eq(Ec,Q(80n,2079n))||!eq(Kc,Q(40n,2079n))||!eq(mul(Q(-4n),Kc),Q(-160n,2079n)))throw Error("far coefficients");
console.log("opposite chord NN far coefficients 0 and -160/2079");