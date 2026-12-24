// Exact rational constants; analytic tail, Mellin and density steps are in the note.
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n}
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]};
const M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),S=(a,b)=>F(a[0]*b[1]-a[1]*b[0],a[1]*b[1]),E=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const B0=F(63,256),Bprev=F(35,128),tailLead=D(F(1,4),B0),tailSecond=M(M(F(-9),D(Bprev,B0)),F(1,12));
const zetaLinear=M(F(1,40),M(tailLead,F(14))),logTerm=M(F(-1,40),M(F(2),tailSecond));
const zeroDensity=D(S(F(93,1024),F(28,1024)),B0),narrow=M(F(1,20),zeroDensity);
const densityUpper=D(F(1,11),B0),narrowUpper=M(F(1,20),densityUpper);
if(!E(tailLead,F(64,63))||!E(tailSecond,F(-5,6))||!E(zetaLinear,F(16,45))||!E(logTerm,F(1,24))||!E(zeroDensity,F(65,252))||!E(narrow,F(13,1008))||!E(narrowUpper,F(64,3465)))throw Error("exact master scales");
if(3n*11n**5n>=256n*2n*4n**5n)throw Error("Gaussian lower");
console.log([tailLead,tailSecond,zetaLinear,logTerm,zeroDensity,narrow,narrowUpper].map(x=>x.map(String)));
