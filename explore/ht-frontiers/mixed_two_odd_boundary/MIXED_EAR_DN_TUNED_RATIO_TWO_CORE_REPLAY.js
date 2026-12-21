// Portable exact directed fixed-point certificate for pointwise B/x=1.
const P=1,ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],add=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return mul(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>mul(x,x),pow=(x,n)=>n===0?ONE:mul(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}
const pi=[rat(157,50)[0],rat(22,7)[1]],STEP=256,EMAX=16384,ET=[ONE];
let e=ONE,ep=ONE,Q=rat(1,STEP),z0=ONE;
for(let i=1;i<=9;i++){ep=mul(ep,mul(Q,rat(1,i)));z0=i%2?sub(z0,ep):add(z0,ep);}
z0=[z0[0],up(z0[1]+mul(ep,mul(Q,rat(1,10)))[1])];
for(let i=1;i<=EMAX;i++){e=clip(mul(e,z0));ET.push(e)}
function expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}
const BB=rat(256,315),Dmax=rat(101,100),M=3,eps=rat(1,2);
const NN=128,BS=64,BN=4*BS;
function CDF(x){let x2=sq(x),x3=mul(x,x2),x4=sq(x2);return mul(rat(12,5),add(sub(sub(x,mul(rat(1,2),x2)),mul(rat(1,3),x3)),mul(rat(1,4),x4)))}
let xx=Array.from({length:NN},(_,i)=>{let x=rat(i,NN),v=rat(i+1,NN);return [x,clip(sub(CDF(v),CDF(x)))]});
let yy=Array.from({length:NN},(_,i)=>{let y=rat(i,NN),z=rat(i+1,NN),jl=(NN-i)*(NN-i)+i*i,jr=(NN-i-1)*(NN-i-1)+(i+1)**2,J=rat(Math.max(jl,jr),NN*NN);return [sq(div(y,sub(ONE,y))),div(mul(rat(4,NN),sq(y)),mul(pi,sq(J)))];});
let weights=Array.from({length:NN},(_,i)=>Array.from({length:NN},(_,j)=>[mul(xx[i][0],yy[j][0]),mul(xx[i][1],yy[j][1])]));
let SB=[0];for(let k=1;k<=BN;k++){let b=rat(k,BS),sum=ZERO;for(let i=0;i<NN;i++)for(let j=0;j<NN;j++){let [u,v]=weights[i][j],x=sub(ONE,expneg(mul(b,u)));sum=add(sum,mul(v,clip(x)));}SB.push(sum[0])}
function mass(k){let E=ET[k*STEP],y=div(sub(ONE,E),add(ONE,E));return mul(rat(2),y);}
const HH=[1,2,3,4].map(k=>sub(mass(k),mass(k-1)));
function run(N){let acc=ZERO,at=rat(1,2),a=[rat(1,2)[0],rat(17,25)[1]],oneMinus=sub(ONE,eps);
for(let i=0;i<N;i++){let ell=[rat(N+15*i,8*N)[0],rat(N+15*(i+1),8*N)[1]],lam=sq(ell);let gm=mul(rat(15,8*N),mul(rat(28,25),mul(expneg(lam),expneg(mul(lam,sq(eps))))));
for(let j=0;j<N;j++){let y=[rat(N+11*j,16*N)[0],rat(N+11*(j+1),16*N)[1]],R=sq(y),r0=sub(ONE,R),rm=mul(rat(11,16*N),div(mul(rat(2),pow(r0,4)),BB));
let b=mul(lam,r0)[0],ib=Math.max(0,Math.min(BN,Math.floor(dn(b*BS)))),Lg=add([SB[ib],SB[ib]],mul(rat(1053,20000),sq([b,b])));
let norm=mul(rat(3,4*N),mul(gm,mul(rm,Lg)));
for(let k=0;k<N;k++){
 let th=[rat(N+6*k,8*N)[0],rat(N+6*(k+1),8*N)[1]],m=sub(ONE,th),ds=mul(th,m),s=fsqrt(div(mul(lam,R),ds)[0],div(mul(lam,R),ds)[1]),F=add(ONE,mul(a,sub(at,th))),s2=sq(s),sum=ZERO;
 for(let j=1;j<=4;j++){let u=add(th,mul(eps,add(m,mul(Dmax,rat(j,2)))));sum=add(sum,mul(HH[j-1],expneg(mul(sq(u),s2))));}
 let deriv=mul(rat(14,25),mul(pow(F,4),mul(s,sum)));
 let qer=expneg(mul(sq(th),s2)), Uer=add(m,mul(Dmax,rat(7,10))); let H1=mul(rat(28,25),mul(th,mul(s,qer))),H2=mul(rat(6,5),mul(s,mul(eps,Uer)));let primitive=sub(H1,H2);
 let prim=mul(lam,mul(pow(F,3),mul(oneMinus,[Math.max(0,primitive[0]),Math.max(0,primitive[1])])));acc=add(acc,mul(norm,add(deriv,th[0]>rat(1,3)[1]&&th[1]<rat(2,3)[0]?prim:ZERO)));
 }
}}
return acc[0];}
const lower=run(64);console.log(JSON.stringify({normalizedPositiveCoreLower:lower}));

if(lower<=rat(40,1000)[1])throw Error('ratio two positive core margin');
