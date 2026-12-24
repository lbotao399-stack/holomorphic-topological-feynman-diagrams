// Node.js, no imports. Beta values tracked as rational × pi^power.
const abs=a=>a<0n?-a:a,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function F(a,b=1n,p=0){a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(!b)throw Error("zero");if(b<0n)g=-g;return [a/g,b/g,p]}
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1],x[2]+y[2]);
const inv=x=>F(x[1],x[0],-x[2]);
function add(x,y){if(!x[0])return y;if(!y[0])return x;if(x[2]!==y[2])throw Error("powers");return F(x[0]*y[1]+x[1]*y[0],x[1]*y[1],x[2])}
function G(t){if(t===-1)return F(-2,1,1);if(t===1)return F(1,1,1);if(t===2)return F(1);if(t<=0)throw Error("pole");return mul(F(t-2,2),G(t-2))}
const B=(a,b)=>mul(mul(G(a),G(b)),inv(G(a+b))); // twice each argument; p tracks sqrt(pi)
const fac=n=>n<=1?1:fac(n-1)*n,bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
function moment(k,s){let acc=F(0);
for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
let x=F(bin(k+1,i)*bin(i,l)*bin(i-l,h),k+2+l-i+h);
for(let b of [B(3+2*i,4+2*k-2*s-2*i),B(1+2*s+2*l,2+2*i-2*s-2*l),B(5+2*k-2*s-2*i+2*h,1-2*s+2*i-2*l-2*h)]) x=mul(x,b);
acc=add(acc,x)}
return mul(mul(F(4**(-s)),B(3,7+2*k-2*s)),acc); // common sqrt(8)/(2pi) omitted
}
const eq=(x,y)=>x.every((v,i)=>v===y[i]);
let mass=moment(0,0),D=(k,s)=>mul(moment(k,s),inv(mass));
let p=D(1,0),p2=D(2,0),J=D(0,-1),C=add(add(F(1),mul(F(-4),p)),mul(F(4),p2));
let bracket=add(add(F(81),mul(F(-270),C)),mul(F(195,2),J));
for(const [a,b] of [[mass,F(5,384,4)],[p,F(11,25)],[p2,F(93,400)],[C,F(17,100)],[J,F(-7,25)],[bracket,F(39,5)],[mul(F(-8,189*143),bracket),F(-8,3465)]]) if(!eq(a,b))throw Error("wrong: "+a+" expected "+b);
console.log("PASS: exact mass, ordinary voltage moments, finite part, and tuned quadratic");
