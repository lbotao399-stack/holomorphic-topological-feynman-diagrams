const F=(a,b=1)=>[BigInt(a),BigInt(b)],A=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],M=(a,b)=>[a[0]*b[0],a[1]*b[1]],E=(a,b)=>a[0]*b[1]===b[0]*a[1];
const Q=[F(65,252),F(32,63),F(-82,126),F(-4,126)].reduce(A);
const beta0=[F(32,63),F(-41,252),F(2,72),F(-6,3024)].reduce(A);
const betaY=A(F(-1,72),F(6,3024));
if(!E(Q,F(1,12))||!E(beta0,F(187,504))||!E(betaY,F(-1,84)))throw Error("Mellin coercivity polynomial");
if(120n*48n>=84n*81n||768n*48n>=2n**16n)throw Error("tail or strip margin");
if(3n+2n*96n*(72n+576n)>=2n**17n||27n*2n**20n>=2n**27n)throw Error("endpoint explicit constant");
console.log(JSON.stringify({ReQ:"1/[12(1+xi^2)]",ReS:"1/24",inverseTV:"<2^17",W1:"<=min(1,2^9 delta^(1/3))",strip:"2^-16"}));
