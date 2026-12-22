const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const one=F(1), I=(a,b)=>[a[0],b[1]];
function boundary(s,N){let j0=2*s-1,p=Array.from({length:65},()=>F(0));p[j0]=s===1?F(1,2):s===2?F(1,16):F(7,256);
 for(let j=j0;j<64;j++)p[j+1]=mul(p[j],F((2*j-1)*(2*j+1-4*s),4*(j+1)*(j+2-2*s)));
 let tail=mul(F(32),[0n,p[64].map(abs).reduce((a,b)=>a>b?a:b)])[1],a=F(0);
 for(let i=0;i<N;i++){let u=I(F(i,N),F(i+1,N)),v=sub(mul(F(2),pw(u,2)),one),pol=F(0);for(let j=64;j>=0;j--)pol=add(p[j],mul(v,pol));let z=add(one,mul(v,v));if(z[0]<Q)z[0]=Q;a=add(a,div(add(pol,[-tail,tail]),mul(pw(z,s),sq(z))));}
 return mul(F(2**(s-1),N),a); // remove common 2sqrt2 pi
}

let A=boundary(1,8192),B=boundary(2,8192),C=boundary(3,8192);
let s=add(add(mul(F(-75),C),mul(F(66),B)),mul(F(-3),A));text([show(A),show(B),show(C),show(s),s.map(String)]);
if(s[1]>=0n) throw "open-edge A1 sign";
