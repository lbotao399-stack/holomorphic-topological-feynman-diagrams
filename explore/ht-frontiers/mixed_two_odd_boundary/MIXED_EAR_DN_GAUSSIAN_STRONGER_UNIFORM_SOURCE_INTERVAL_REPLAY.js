// Exact native-box improvements for the physical Gaussian uniform source interval.
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
if(!(2n*25n>49n))throw Error('sqrt 2 guard'); // sqrt(2)>7/5 and 1/sqrt(2)<5/7
if(!gt(M(Q(81,256),Q(2,7)),Q(9,100)))throw Error('R mass');
if(!gt(Q(3,16),Q(4,25)))throw Error('pin threshold');
if(!(6655n<35n*192n&&11n**5n<4n**9n))throw Error('elementary e powers');
if(!gt(Q(7,2),A(Q(9,4),Q(49,40)))||!gt(Q(5,4),A(Q(5,8),Q(49,96))))throw Error('combined damping');
const base=[Q(2,5),Q(9,100),Q(1,50),Q(1,12)].reduce(M,Q(1));
const lower=[M(base,Q(1,35)),M(base,Q(1,70)),M(base,Q(1,4))];
const expected=[Q(3,1750000),Q(3,3500000),Q(3,200000)], caps=[8704,1696,6400];
for(let j=0;j<3;j++)if(!eq(lower[j],expected[j])||!gt(lower[j],Q(caps[j],10n**10n)))throw Error('source lower comparison');
console.log('Exact native box guards pass for |a| <= 10^-10 at all observation ratios.');
