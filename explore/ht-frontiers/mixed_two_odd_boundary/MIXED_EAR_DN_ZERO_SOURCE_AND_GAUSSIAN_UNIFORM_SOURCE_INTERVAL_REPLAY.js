// Exact arithmetic replay of the conservative Gaussian positivity constants.
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
const C=[1,-4,6,-4,1];
const beta=C.map((c,j)=>Q(2*c,2*j+1)).reduce(A,Q(0));
if(!eq(beta,Q(256,315))||!eq(M(Q(8,189),Q(beta[1],beta[0])),Q(5,96)))throw Error('radial normalization');
const lowerCompact=Q(1,2n*163840n*3n**24n),lowerWide=Q(1,245760n*3n**17n);
if(!gt(lowerCompact,Q(1,10n**17n))||!gt(lowerWide,Q(1,10n**17n)))throw Error('lower amplitude');
if(!gt(Q(256,525*8),Q(1,20)))throw Error('pin lower with e>2 and pi<4');
const Cs=128*(4+16+48),Cm=7*4*24+4*32*2+4*32*3*2,Cw=28*8*6*4+8*8*4*4;
if(Math.max(Cs,Cm,Cw)>=10000||!gt(lowerCompact,M(Q(10000),Q(1,10n**21n))))throw Error('perturbation margin');
console.log({normalization:'5/(96 sqrt(pi))',compactLowerDenominator:String(lowerCompact[1]),wideLowerDenominator:String(lowerWide[1]),Cs,Cm,Cw});
