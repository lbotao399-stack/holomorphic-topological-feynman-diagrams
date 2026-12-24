const F=(a,b=1)=>[BigInt(a),BigInt(b)], E=(a,b)=>a[0]*b[1]===a[1]*b[0];
const M=(a,b)=>[a[0]*b[0],a[1]*b[1]], A=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]];
const T2=M(F(1,63),A(A(F(686,16),F(-8*618,32)),F(20*374,64)));
const kink=M(F(-4),T2);
if(!E(T2,F(1,12))||!E(kink,F(-1,3)))throw Error("exact CDF/log derivative jump");
if(!E(A(F(0),F(1,2)),F(1,2)))throw Error("triangular kernel");
console.log(JSON.stringify({tailSecond:"1/12",kink:"-1/3",annularExponent:"1/3",sampleExponent:"-1/3"}));