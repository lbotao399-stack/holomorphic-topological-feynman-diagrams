// Exact outward fixed-point replay for K. No floating arithmetic in tested inequalities.
const n=128n,D=10n**22n;
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);const g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), B=(a,b)=>A(a,Q(-b[0],b[1])), M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), V=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
function pow(a,n){return Q(a[0]**BigInt(n),a[1]**BigInt(n))}
function zP(z){return [[12,5,2],[-6,5,4],[-4,5,6],[3,5,8]].reduce((s,[a,b,k])=>A(s,M(Q(a,b),pow(z,k))),Q(0))}
function yP(y){return [[1,3,3],[-4,5,5],[6,7,7],[-4,9,9],[1,11,11]].reduce((s,[a,b,k])=>A(s,M(Q(a,b),pow(y,k))),Q(0))}
function de(r){const q=[[315,64],[465,32],[1275,64],[15,1],[6,1],[1,1]].reduceRight((s,[a,b])=>A(Q(a,b),M(r,s)),Q(0));return V(M(r,q),pow(A(Q(1),r),6))}
function low(a){return a[0]*D/a[1]}function up(a){return (a[0]*D+a[1]-1n)/a[1]}
let L=0n,U=0n;
for(let i=0n;i<n;i++){const y0=Q(i,n),y1=Q(i+1n,n),wy=B(yP(y1),yP(y0));
for(let j=0n;j<n;j++){const z0=Q(j,n),z1=Q(j+1n,n),wz=B(zP(z1),zP(z0)),w=M(wy,wz);
if(!gt(w,Q(0)))throw Error('nonpositive exact bin');
L+=low(M(w,de(M(y0,z0))));U+=up(M(w,de(M(y1,z1))));
}}
if(!(gt(Q(L,D),Q(1,1600))&&gt(Q(128,3465),Q(U,D))))throw Error('scalar bounds');
console.log({lowerNumerator:String(L),upperNumerator:String(U),denominator:String(D)});
