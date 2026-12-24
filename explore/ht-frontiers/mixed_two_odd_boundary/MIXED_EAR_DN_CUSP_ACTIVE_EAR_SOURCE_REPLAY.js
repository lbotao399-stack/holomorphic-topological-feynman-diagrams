const f=(a,b=1)=>[BigInt(a),BigInt(b)],M=(a,b)=>[a[0]*b[0],a[1]*b[1]],A=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],D=(a,b)=>[a[0]*b[1],a[1]*b[0]],E=(a,b)=>a[0]*b[1]===b[0]*a[1];
const pp=(x,n)=>Array(n).fill(x).reduce(M,f(1));
const poly=x=>A(A(f(1),x),A(D(pp(x,3),f(4)),M(f(-1,80),pp(x,4))));
function plus(x){
 const integral=A(f(1),A(D(pp(x,2),f(2)),D(pp(x,4),f(80))));
 return A(M(f(3,2),integral),M(f(-1,2),pp(A(f(1),M(f(-1,2),x)),4)));
}
for(let i=-4;i<=4;i++){const x=f(i,4);if(!E(poly(x),plus(x)))throw Error("source-split polynomial");}
if(!E(D(poly(f(1)),f(40)),f(179,3200))||!E(D(poly(f(-1)),f(40)),f(-21,3200)))throw Error("reversal");
if(poly(f(-17,20))[0]>=0n||poly(f(-21,25))[0]<=0n)throw Error("root bracket");
if(5n*3200n>=21n*2048n||8n*40n>=2048n)throw Error("finite marker margins");
console.log("gamma=+1: 179/3200; gamma=-1: -21/3200; unique B>=2^22A tuning margin.");
