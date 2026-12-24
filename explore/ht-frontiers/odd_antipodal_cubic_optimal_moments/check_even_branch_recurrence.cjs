const text=console.log;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}, add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
const rise=(x,n)=>Array.from({length:n},(_,i)=>add(x,R(i))).reduce(mul,R(1));
const bin=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j)); const om=(n,i)=>R((-1n)**BigInt(i<0?0:i)*bin(n,i));
const L=Array.from({length:8},()=>Array.from({length:15},()=>R(0)));
for(let k=1;k<=7;k++){L[k][0]=k===1?R(1):mul(L[k-1][0],R(2*k-3,2*k-2));for(let n=1;n<15;n++)L[k][n]=sub(L[k][n-1],L[k-1][n-1]);}
let out=[];
for(let k=2;k<=7;k++){
let check=[];
for(let d=0;d<=2;d++){
let beta=R(2*k+3-2*d,4), r0=R(2*k+1,2), b0=sub(r0,beta), raw=R(0);
for(let p=0;p<k;p++){
let m=2*p+1,j=k-1-p, nt=p+k, c=R(fact(2*k-1),4n**BigInt(j)*fact(j)*fact(m)), b=R(fact(2*k-2),4n**BigInt(j)*fact(j)*fact(m-1));
// Expand the two original signed numerator polynomials at e=1, no top-row formula.
let expanded=Array.from({length:nt+1},(_,i)=>mul(R(2),sub(mul(sub(c,b),om(nt-m,i-m)),mul(b,om(nt-m+1,i-m+1)))));
let top=mul(R(1,2),mul(expanded[nt],L[k][nt]));
let gamma=rise(R(3,2),p), radial=div(rise(b0,p),rise(r0,p));
raw=add(raw,mul(top,mul(gamma,radial)));
}
let cp=R(fact(2*k-1),4n**BigInt(k-1)*fact(k-1)), bin0=div(rise(R(3,2),k-1),R(fact(k-1))), pred=mul(mul(cp,bin0),div(rise(add(beta,R(1-k)),k-1),rise(R(3,2),k-1)));
if(!eq(raw,pred))throw [k,d,raw,pred];check.push(raw.join("/"));
}
out.push([k,check]);
}
text(out);

