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

// Portable exact directed fixed-point certificate for pointwise B/x=1.
const P=1,ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const ir=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));
function im(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return im(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>im(x,x),pow=(x,n)=>n===0?ONE:im(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const less=(x,y)=>x[1]>0n&&y[1]>0n&&x[2]===y[2]&&x[0]*y[1]<y[0]*x[1];
let pm=[],CP=[F(1)],CA=[F(1)],g=moment(0,0);for(let k=0;k<=16;k++)pm.push(mul(moment(k,0),inv(g)));
for(let n=1;n<=8;n++){let A=F(0),B1=F(0);for(let k=0;k<=2*n;k++){let c=F(BigInt(bin(2*n,k))*(-2n)**BigInt(k));A=add(A,mul(pm[k],c));B1=add(B1,mul(mul(B(3+2*k,7),inv(B(3,7))),c));}
if(!less(A,B1)||A[2]!==0||B1[2]!==0)throw Error("covariance moment");CP.push(A);CA.push(B1);}
if(!less(CP[8],F(1,200)))throw Error("eighth covariance cap");
function floating(x){if(x[2]!==0)throw Error("unexpected scale");let q=Number(x[0])/Number(x[1]);return [dn(q),up(q)];}
function J(n){let s=ZERO,N=512,al=5+2*n,k=2+2*n;for(let i=0;i<N;i++){let a=ir(i,N),b=ir(i+1,N),m=clip(sub(pow(sub(ONE,a),al),pow(sub(ONE,b),al))),w=div(ONE,pow(ia(ONE,im(ir(9,5),a)),k));s=ia(s,im(m,w));}return s;}
let S=im(ir(63,256),J(0));
for(let n=1;n<=8;n++){let c=add(CA[n],mul(F(1,2),CP[n])),wt=mul(F(2*n+1),mul(F(315,256*(5+2*n)),F(4n**BigInt(n),9n**BigInt(n))));S=ia(S,im(floating(mul(c,wt)),J(n)));}
let tail=mul(mul(F(77,200),F(315,256)),mul(F(4n**9n,9n**9n),F(9,5))); S=ia(S,floating(tail));
if(S[1]>=ir(23,100)[0])throw Error("negative sector sum");
let d=F(1,4),t=mul(F(1,200),mul(F(1,4n**9n),add(mul(F(136),F(4,3)),mul(F(13),mul(d,F(16,9))))));
if(!less(t,F(1,100000)))throw Error("all-scale shape tail");
let tot=add(F(253,7200),F(1,100000)); // (11/72)*(23/100) + 1/10^5
if(!less(tot,F(36,1000)))throw Error("all-scale total adverse");
console.log(JSON.stringify({negativeSectorSumUpper:S[1],shapeTailUpper:Number(t[0])/Number(t[1]),totalErrorUpper:Number(tot[0])/Number(tot[1])}));
