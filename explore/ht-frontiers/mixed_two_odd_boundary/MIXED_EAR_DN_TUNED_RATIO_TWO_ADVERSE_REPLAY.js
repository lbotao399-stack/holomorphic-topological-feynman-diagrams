// Node.js, no imports. Beta values tracked as rational × pi^power.
const abs=a=>a<0n?-a:a,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function F(a,b=1n,p=0){a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(!b)throw Error("zero");if(b<0n)g=-g;return [a/g,b/g,p]}
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1],x[2]+y[2]);
const inv=x=>F(x[1],x[0],-x[2]);
function add(x,y){if(!x[0])return y;if(!y[0])return x;if(x[2]!==y[2])throw Error("powers");return F(x[0]*y[1]+x[1]*y[0],x[1]*y[1],x[2])}
function G0(t){if(t===-1)return F(-2,1,1);if(t===1)return F(1,1,1);if(t===2)return F(1);if(t<=0)throw Error("pole");return mul(F(t-2,2),G(t-2))}
const GG=new Map(), BB=new Map();function G(t){if(!GG.has(t))GG.set(t,G0(t));return GG.get(t)} const B=(a,b)=>{let k=a+','+b;if(!BB.has(k))BB.set(k,mul(mul(G(a),G(b)),inv(G(a+b))));return BB.get(k)}; // twice each argument; p tracks sqrt(pi)
const fac=n=>n<=1?1n:fac(n-1)*BigInt(n),bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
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
let pm=[],CP=[F(1)],CA=[F(1)],g=moment(0,0);for(let k=0;k<=40;k++)pm.push(mul(moment(k,0),inv(g)));
for(let n=1;n<=20;n++){let A=F(0),B1=F(0);for(let k=0;k<=2*n;k++){let c=F(BigInt(bin(2*n,k))*(-2n)**BigInt(k));A=add(A,mul(pm[k],c));B1=add(B1,mul(mul(B(3+2*k,7),inv(B(3,7))),c));}
if(!less(A,B1)||A[2]!==0||B1[2]!==0)throw Error("covariance moment");CP.push(A);CA.push(B1);}
if(!less(CP[20],F(1,200)))throw Error("eighth covariance cap");
function floating(x){if(x[2]!==0)throw Error("unexpected scale");let q=Number(x[0])/Number(x[1]);return [dn(q),up(q)];}

const eps=ir(1,2), a=ir(17,25);
function pos(i){return [Math.max(0,i[0]),Math.max(0,i[1])]}
function J(n){let s=ZERO,N=512,al=5+2*n,k=2+2*n;for(let i=0;i<N;i++){let a=ir(i,N),b=ir(i+1,N),m=clip(sub(pow(sub(ONE,a),al),pow(sub(ONE,b),al))),w=div(ONE,pow(ia(ir(481,400),im(ir(12,5),a)),k));s=ia(s,im(m,w));}return s;}

function correction(){
 const N=48,pi=ir(22,7);
 function CDF(x){let x2=sq(x),x3=im(x,x2),x4=sq(x2);return im(ir(12,5),ia(sub(sub(x,im(ir(1,2),x2)),im(ir(1,3),x3)),im(ir(1,4),x4)))}
 let sy=Array.from({length:N-1},(_,i)=>{let y=ir(i,N),z=ir(i+1,N),jl=(N-i)*(N-i)+i*i,jr=(N-i-1)*(N-i-1)+(i+1)**2,J=ir(Math.max(jl,jr),N*N);return [sq(div(z,sub(ONE,z))),div(im(ir(4,N),sq(y)),im(pi,sq(J)))];});
 let sx=Array.from({length:N},(_,i)=>{let l=ir(i,N),x=ir(i+1,N);return [x,clip(sub(CDF(x),CDF(l)))];}); let S=ZERO;
 for(let k=0;k<N;k++){let l=ir(k,N),r=ir(k+1,N),wr=clip(sub(pow(sub(ONE,l),5),pow(sub(ONE,r),5))),cr=ia(ir(5,4),im(ir(12,5),r)),cw=sub(ONE,l);
 for(let [y,wy] of sy)for(let [x,wx] of sx){let den=ia(cr,im(cw,im(y,x)));S=ia(S,div(im(wr,im(wy,wx)),sq(den)));}
 }
 return S;
}
const cor=correction();
let S=im(ir(63,256),sub(J(0),cor));
for(let n=1;n<=20;n++){let c=add(CA[n],mul(F(1,2),CP[n])),wt=mul(F(2*n+1),mul(F(315,256*(5+2*n)),F(1)));S=ia(S,im(floating(mul(c,wt)),J(n)));}
const q=F(160000,231361);
let tail=mul(mul(F(77,200),F(315,256)),mul(F(160000,231361),mul(F(160000n**21n,231361n**21n),inv(F(71361,231361)))));
S=ia(S,floating(tail));
let I=ZERO,N=512;
for(let j=0;j<N;j++){
 let th0=sq(ir(29*j,50*N)),th1=sq(ir(29*(j+1),50*N)),u=sub(ir(1,2),th0);
 let f=ia(ONE,im(a,u)),g=sub(ONE,im(a,u)), mu=sub(ONE,im(ir(3),th0)), kappa=mu[1]>0?ia(ONE,div(ir(18,100),[mu[1],mu[1]])):ONE, D0=mu[1]<=0?ZERO:pos(sub(im(im(ir(2),eps),pow(f,3)),im(im(ir(2),pow(g,3)),kappa)));
 let H=pos(sub(eps,im(ia(ONE,eps),th0)));
 I=ia(I,im(ir(58,50*N),div(im(D0,H),sqrt(sub(ONE,th1)))));
}
let d=F(16,25),res=inv(add(F(1),mul(F(-1),d)));
let t=mul(F(1,200),mul(F(16n**21n,25n**21n),add(mul(F(514),res),mul(F(23),mul(d,mul(res,res))))));
let tot=ia(im(ir(68,157),im(I,S)),floating(t));
console.log(JSON.stringify({I:I[1],S:S[1],tail:floating(t)[1],total:tot[1]}));

if(cor[0]<=ir(146,1000)[1]||tot[1]>=ir(37,1000)[0])throw Error('ratio two adverse margin');
