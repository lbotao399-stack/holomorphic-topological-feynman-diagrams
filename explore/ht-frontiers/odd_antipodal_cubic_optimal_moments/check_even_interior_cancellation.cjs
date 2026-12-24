const text=console.log;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}, add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
const rise=(x,n)=>Array.from({length:n},(_,i)=>add(x,R(i))).reduce(mul,R(1));
const bin=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j)); const om=(n,i)=>R((-1n)**BigInt(i<0?0:i)*bin(n,i));
const L=Array.from({length:8},()=>Array.from({length:15},()=>R(0)));
for(let k=1;k<=7;k++){L[k][0]=k===1?R(1):mul(L[k-1][0],R(2*k-3,2*k-2));for(let n=1;n<15;n++)L[k][n]=sub(L[k][n-1],L[k-1][n-1]);}

for(let k=2;k<=7;k++)for(let p=0;p<k;p++){
let m=2*p+1,j=k-1-p,nt=p+k,c=R(fact(2*k-1),4n**BigInt(j)*fact(j)*fact(m)),b=R(fact(2*k-2),4n**BigInt(j)*fact(j)*fact(m-1));
let top=mul(L[k][nt],mul(c,R((-1n)**BigInt(k-p-1))));
for(let a=0;a<=k+1;a++){
let raw=R(0);
for(let [l,cf] of [[m,sub(c,b)],[m-1,neg(b)]])for(let s=0;s<=Math.min(a,nt-l);s++){
let ePower=l-p-1,t=a-s;
let ec=ePower===-1?R(1):om(ePower,t);
raw=add(raw,mul(mul(mul(cf,om(nt-l,nt-l-s)),L[k][nt-s]),ec));}
let w=div(b,c), Pr=add(mul(sub(R(1),w),rise(R(-4*p-1,2),a)),mul(w,rise(R(1-4*p,2),a))),pred=mul(top,div(mul(Pr,rise(R(1-k),a)),mul(rise(R(1-2*k-2*p,2),a),R(fact(a)))));
if(!eq(raw,pred))throw [k,p,a,raw,pred];
}}
text("PASS all k=2…7, p=0…k−1, all coefficient degrees through k+1");

