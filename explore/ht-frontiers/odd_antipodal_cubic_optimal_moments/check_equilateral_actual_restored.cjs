const text=console.log;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}, add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
const rise=(x,n)=>Array.from({length:n},(_,i)=>add(x,R(i))).reduce(mul,R(1));
const bin=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j)); const om=(n,i)=>R((-1n)**BigInt(i<0?0:i)*bin(n,i));

const P=(...a)=>a.map(x=>R(x));
const w=(t)=>mul(R((-3n)**BigInt(t)),div(rise(R(1,2),t),R(fact(t))));
const Vec=(i,x)=>Array.from({length:4},(_,j)=>i===j?x:R(0));
const Va=(a,b)=>a.map((q,i)=>add(q,b[i])),Vm=(a,b)=>a.map(q=>mul(q,b));
function wf(n){let p0=Va(Vec(1,R(4*n+1,3*(n-1))),Vec(0,R(-n,3*(n-1)))),p1=Va(Vec(2,R(4*n+5,3*n)),Vec(1,R(-(n+1),3*n))),p2=Va(Vec(3,R(4*n+9,3*(n+1))),Vec(2,R(-(n+2),3*(n+1))));let pp=Vm(Va(Va(Vec(1,R(1)),Vec(2,R(-4))),Va(Vm(p0,R(-8)),Vm(p1,R(36)))),R(1,81));return Va(Va(Vm(p1,R(n*(n+4))),Vm(p2,R(-(8*n*n+26*n+21),2))),Va(Vm(pp,R(3*n*(n-1))),Vec(2,R(1,2))));}

function Mo(n){let z=R(0);for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++){let l=n-i-j;z=add(z,div(mul(R(fact(n),fact(i)*fact(j)*fact(l)),[i+j,i+l,j+l].map(t=>rise(R(1,2),t)).reduce(mul,R(1))),rise(R(3,2),2*n)));}return z;}

const O=[P(0,9,18),P(-2,46,66),P(0,84,72),P(32,56,24)]; // eight times the divided theta operator
const EV=(j,v)=>O.reduce((a,c,k)=>add(a,mul(c[j],R(BigInt(v)**BigInt(k)))),R(0));
const U=n=>[mul(EV(0,n),R(9*(2*n-1)*(2*n-3))),mul(EV(1,n-1),R(-6*n*(2*n-3))),mul(EV(2,n-2),R(4*n*(n-1)))];
for(let n=2;n<=20;n++){
let X=U(n+2),Y=U(n+1),W=wf(n).reverse();
for(let z=1;z<=2;z++){
let f=add(mul(mul(W[0],X[z]),Y[2]),mul(mul(W[3],Y[z-1]),X[0]));
let g=mul(mul(W[z],X[0]),Y[2]);if(!eq(f,g))throw [n,z,f,g];
}}
for(let n=0;n<=3;n++){let v=Array.from({length:Math.min(3,n+1)},(_,j)=>mul(EV(j,n-j),mul(w(n-j),Mo(n-j)))).reduce(add,R(0));if(!eq(v,R(0)))throw [n,v];}
text("PASS");

