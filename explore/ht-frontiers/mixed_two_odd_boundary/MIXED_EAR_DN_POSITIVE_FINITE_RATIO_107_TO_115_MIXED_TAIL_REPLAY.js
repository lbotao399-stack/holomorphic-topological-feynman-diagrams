// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
function P(k,s) {let q=Q(0);
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  const K=k+1-i,N=i-l-h,m=k+1-l;
  const H1=ints(K,j=>Q(1-s+j)),H2=ints(i-l,j=>Q(1-s+j)),I1=ints(K+h,j=>Q(3-2*s+2*j,2)),I2=ints(N,j=>Q(1-2*s+2*j,2));
  const dh=Math.ceil(m/2),di=Math.floor(m/2);
  (K>=i-l?H1:H2).splice(0,dh);
  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);
  const z=[...H1,...H2,...I1,...I2,...ints(l,j=>Q(1+2*s+2*j,2))].reduce(mul,Q(1));
  q=add(q,mul(z,Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),BigInt(k+2+l-i+h)*2n**BigInt(m))));
 }
 return q;
}
function coeff(k,j){let d=1n;for(let l=1;l<=k+4;l++)if(l!==j)d*=BigInt(l-j);return mul(Q(96,5n*d),P(k,j))}
const GC=new Map(),BC=new Map();function G(t){if(!GC.has(t))GC.set(t,G0(t));return GC.get(t)}function G0(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){const k=a+','+b;if(!BC.has(k))BC.set(k,B0(a,b));return BC.get(k)}function B0(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}
function native(k){let S=Q(0),deg=null;
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;
  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}
  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);
 }
 if(deg!==4)throw Error('wrong pi power');return S;
}

const MAX=64,n0=native(0),mc=[Q(1)];
for(let k=1;k<=MAX;k++)mc.push(rat(native(k),n0));
const qc=ints(MAX+1,k=>ints(k+1,j=>mul(Q(choose(k,j)*(-1n)**BigInt(j)),mc[j])).reduce(add,Q(0)));

const ONE=[1,1],ZERO=[0,0],E=2**-48;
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

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}
const pi=[ir(157,50)[0],ir(22,7)[1]],STEP=256,EMAX=16384,ET=[ONE];
let e=ONE,ep=ONE,qStep=ir(1,STEP),z0=ONE;
for(let i=1;i<=9;i++){ep=im(ep,im(qStep,ir(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}
z0=[z0[0],up(z0[1]+im(ep,im(qStep,ir(1,10)))[1])];
for(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}
function expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}


function RI(x){
 if(x[0]<0n)throw Error('negative moment');if(x[0]===0n)return ZERO;const z=Number(x[0])/Number(x[1]);
 if(!(z>2**-900&&z<2**900))throw Error('non-normal moment');
 return [z*(1-E),z*(1+E)];
}

function bound(C){
function rm(a,b){return [a[0]*b[0]*(1-E),a[1]*b[1]*(1+E)]}
function ra(a,b){return [(a[0]+b[0])*(1-E),(a[1]+b[1])*(1+E)]}
let g=ET[16*STEP];for(let k=16;k<C;k*=2)g=rm(g,g);let m=g,u=ZERO,d=ir(16,5);
for(let n=0;n<MAX;n++){
 if(n){m=rm(m,RI(Q(C,n)));g=clip(ra(g,m));}
 d=sub(d,im(clip(sub(ONE,g)),RI(qc[n])));u=ia(u,im(g,RI(mc[n])));
}
const pm=rm(m,rm(RI(Q(C,MAX)),RI(Q(C,MAX+1))));
const r=ir(C,MAX+2), dErr=r[1]<1?div(pm,sq(sub(ONE,r))):ir(16,5);
d=ia(d,[-dErr[1],0]);
const uErr=im(ir(2*MAX+8),RI(mc[MAX]));u=ia(u,[0,uErr[1]]);
const total=im(ir(1,8),ia(d,u));return total;
}
const u4=bound(16),u8=bound(32),u16=bound(64),u32=bound(128);console.log(JSON.stringify({u4,u8,u16,u32}));
if(u8[1]>=ir(19,1000)[0]||u16[1]>=ir(83,10000)[0]||u32[1]>=ir(77,10000)[0])throw Error('mixed shell guard');
