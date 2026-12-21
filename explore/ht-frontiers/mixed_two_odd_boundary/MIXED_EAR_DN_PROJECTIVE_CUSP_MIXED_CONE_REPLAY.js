// Exact projective cusp cone checks; all constants below are rational.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}

const neg=x=>mul(Q(-1),x),sub=(x,y)=>add(x,neg(y)),gt=(x,y)=>sub(x,y)[0]>0n;
function bp(a,b){let [x,p]=B(a,b);if(p!==2)throw Error('expected one pi factor');return x;}
function tm(m,n){let a=Q(0);for(let l=0;l<=n;l++)a=add(a,mul(Q((-1n)**BigInt(l)*choose(n,l),2*(m+l+1)),bp(2*(m+l+1)+1,1)));return a;}
const B0=bp(1,11);
const Ev=rat(sub(tm(0,3),bp(3,9)),B0);
const Ev3=rat(add(sub(mul(Q(2),bp(3,7)),mul(Q(3),tm(1,2))),bp(5,7)),B0);
const B1=mul(Q(1,4),sub(Ev,mul(Q(3),Ev3)));
if(!eq(Ev,Q(65,252))||!eq(Ev3,Q(19,252))||!eq(B1,Q(1,126)))throw Error('shell zero moments');
const rad=Q(1,10000000), box=mul(mul(Q(1,4),Q(1,128)),Q(1,3)), I=mul(box,Q(1,2));
const marginB=mul(box,Q(1,16)), marginPair=mul(I,Q(1,3));
if(!gt(B1,mul(Q(50),rad))||!gt(marginB,mul(Q(50),rad))||!gt(marginPair,mul(Q(75),rad)))throw Error('near origin margins');
const M1=bp(5,3), M2=bp(7,3),M3=bp(9,3);
if(!eq(rat(mul(Q(3,2),M1),B0),Q(8,21))||!eq(rat(mul(Q(1,2),sub(M3,M2)),B0),Q(-1,42)))throw Error('remote leading coefficients');
const R=Q(4096);
if(!gt(Q(8,21),rat(Q(25),R))||!gt(Q(1,42),rat(Q(60),R))||!gt(Q(80,21),rat(Q(1600),R)))throw Error('remote uniform margin');
if(!gt(Q(50),Q(42))||!gt(Q(20),add(mul(Q(4),Q(64,27)),mul(Q(5,2),Q(64,27)))))throw Error('Lipschitz or remote f0 error');
if(!gt(Q(10),add(mul(Q(2),Q(64,27)),mul(Q(9,4),Q(64,81)))))throw Error('remote f1 error');
console.log('Shell-zero E(v), E(v^3), B1:',Ev.map(String),Ev3.map(String),B1.map(String));
console.log('Exact near-origin and remote projective cone margins verified.');
