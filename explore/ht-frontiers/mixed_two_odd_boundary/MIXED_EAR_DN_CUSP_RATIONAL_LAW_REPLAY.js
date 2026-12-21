// Exact integer checks of the finite resolvent recurrence and probability normalizations.
function g(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a||1n}
function F(a,b=1n){a=BigInt(a);b=BigInt(b);let h=g(a,b);return[a/h,b/h]}
const A=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
let p=[F(1)];for(let n=1;n<5;n++){let q=Array(p.length+1).fill(F(0));for(let i=0;i<p.length;i++){q[i]=A(q[i],M(p[i],F(2*n+i,2*n)));q[i+1]=A(q[i+1],M(p[i],F(n+i,2*n)));}p=q;}
if(!p.every((v,i)=>eq(M(v,F(128)),F([128,325,345,175,35][i]))))throw Error("resolvent");
const fixed=F(64+151+124+35,63*16),f0=A(F(1),M(F(-2),fixed));
if(!eq(fixed,F(187,504))||!eq(f0,F(65,252)))throw Error("normalization");
const t1=F(64,63),t2=F(151-4*64,63),t3=F(124-4*151+10*64,63);
if(!eq(M(t2,F(1,2)),F(-5,6))||!eq(A(M(t1,F(1,4)),M(t3,F(1,4))),F(8,9)))throw Error("tail series");
if(!eq(M(t1,F(1,40)),F(8,315)))throw Error("B expansion");
console.log(JSON.stringify({resolvent128:p.map(v=>String(M(v,F(128))[0])),plateau:f0.map(String),tail:["64/63","-5/6","8/9"],curvatureJump:"-m s^2/(120 x^2)"}));
function C(n,k){if(n<k)return 0n;let v=1n;for(let j=1n;j<=k;j++)v=v*(n-j+1n)/j;return v;}
for(let n=2n;n<=64n;n++){const p=1536n-492n*C(n+1n,1n)+84n*C(n+2n,2n)-6n*C(n+3n,3n);if(p!==-(n-11n)*(n*n-25n*n+102n))throw Error("CDF coefficient");if((p===0n)!==(n===11n))throw Error("missing power");}
console.log("Exact all-order subunit CDF polynomial, universal missing beta^11 term.");
