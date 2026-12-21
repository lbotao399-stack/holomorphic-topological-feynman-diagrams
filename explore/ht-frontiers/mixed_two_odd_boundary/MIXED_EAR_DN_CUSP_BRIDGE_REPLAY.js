const F=(a,b=1)=>[BigInt(a),BigInt(b)],M=(a,b)=>[a[0]*b[0],a[1]*b[1]],D=(a,b)=>[a[0]*b[1],a[1]*b[0]],E=(a,b)=>a[0]*b[1]===a[1]*b[0];
const EU=D(F(1,2),F(6)),EU2=D(M(F(1,2),F(3,2)),F(42)),d1=M(F(-2),EU),d2=M(F(8),EU2),f0=F(65,252);
const c1=D(f0,F(20)),c2=D(d1,F(20)),c3=D(d2,F(240));
if(!E(d1,F(-1,6))||!E(d2,F(1,7))||!E(c1,F(13,1008))||!E(c2,F(-1,120))||!E(c3,F(1,1680)))throw Error("bridge cusp coefficients");
console.log("F'(1)=-1/6, F''(1)=1/7; narrow coefficients 13/1008,-log(2)/120,pi^2/1680.");
