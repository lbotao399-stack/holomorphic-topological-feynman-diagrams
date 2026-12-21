// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rdiv=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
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
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rdiv(mul(x,y),z),i+j-k]}
function native(k){let S=Q(0),deg=null;
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;
  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}
  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);
 }
 if(deg!==4)throw Error('wrong pi power');return S;
}

function cp(k){
let C=ints(k+4,j=>Q(0));
for(let i=0;i<=k;i++)for(let j=0;j<i+4;j++)C[j]=add(C[j],mul(Q(choose(k,i)*(-2n)**BigInt(i)),coeff(i,j+1)));
return C;
}
function bern(c){let n=c.length-1;return ints(n+1,k=>ints(k+1,i=>mul(c[i],Q(choose(k,i),choose(n,i)))).reduce(add,Q(0)))}

const ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));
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
const pi=[rat(157,50)[0],rat(22,7)[1]],STEP=256,EMAX=16384,ET=[ONE];
let e=ONE,ep=ONE,qStep=rat(1,STEP),z0=ONE;
for(let i=1;i<=9;i++){ep=im(ep,im(qStep,rat(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}
z0=[z0[0],up(z0[1]+im(ep,im(qStep,rat(1,10)))[1])];
for(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}
function expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}

const positiveMass=(x)=>{if(x[0]<0n)throw Error('not nonnegative');if(x[0]===0n)return ZERO;let a=Number(x[0])/Number(x[1]);return [a*(1-E),a*(1+E)]};
const chooseI=(n,j)=>positiveMass(Q(choose(n,j))), gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
const fact= x=>x<2?1n:BigInt(x)*fact(x-1);


const rneg=x=>Q(-x[0],x[1]);
function atanBounds(q){
 const X=Q(1,q),X2=mul(X,X);let p=X,S=Q(0);
 for(let j=0;j<40;j++){const v=mul(p,Q(1,2*j+1));S=add(S,j%2?rneg(v):v);p=mul(p,X2);}
 return [S,add(S,mul(p,Q(1,81)))];
}
const MA=atanBounds(5),MB=atanBounds(239),pilo=add(mul(Q(16),MA[0]),rneg(mul(Q(4),MB[1]))),pihi=add(mul(Q(16),MA[1]),rneg(mul(Q(4),MB[0])));
const piFine=[positiveMass(pilo)[0],positiveMass(pihi)[1]],invPi=div(ONE,sqrt(piFine)),K=9,TAY=104,w=rat(1,2);
const polys=ints(K,j=>cp(2*j));
for(const ps of polys)bern(ps).forEach(positiveMass);
const MM=ints(K,j=>ints(TAY+2,n=>positiveMass(polys[j].map((c,k)=>mul(c,Q(2,n+2*k+2))).reduce(add,Q(0)))));
const act=ints(K,j=>{
 let m=Q(0),[den,p]=B(3,7);
 for(let k=0;k<=2*j;k++){const [bv,pv]=B(3+2*k,7);if(p!==pv)throw Error('active scale');m=add(m,mul(rdiv(bv,den),Q(choose(2*j,k)*(-2n)**BigInt(k))));}
 if(j===8&&!gt(Q(13,400),m))throw Error('active tail moment');
 return positiveMass(m);
});
if(MM[8][0][1]>=rat(1,200)[0])throw Error('mixed tail cap');
const ec=[];
for(let n=0;n<TAY+2;n++){if(n===0)ec.push(Q(1));else if(n===1)ec.push(Q(2));else ec.push(mul(ec[n-2],Q(2,n)));}
const steps=[...ints(39,j=>Q(j+1,2000)),...ints(796,j=>Q(j+4,200)),...ints(320,j=>Q(j+320,80)),...ints(161,j=>Q(j+320,40))];
function evalPin(a){
 const b=positiveMass(a),s=sqrt(im(w,b)),xs=[ONE];for(let n=1;n<TAY+2;n++)xs.push(im(xs[n-1],s));
 const ts=ints(TAY+2,n=>{const v=im(positiveMass(mul(ec[n],Q(n+1))),xs[n]);return n%2?im(v,invPi):v;});
 const E=div(ia(ts[TAY],ts[TAY+1]),rat(3,4));
 return ints(K,j=>{let y=ZERO;for(let n=0;n<TAY;n++){const v=im(ts[n],MM[j][n]);y=ia(y,n%2?neg(v):v);}return clip(ia(y,[-E[1],E[1]]));});
}

const a=evalPin(Q(1,2)),b=evalPin(Q(1)),c=evalPin(Q(4));
for(let j=0;j<K;j++){
 if(!(a[j][0]>b[j][1]&&b[j][0]>c[j][1]))throw Error('strict endpoint monotonic comparison');
 for(const row of [a,b,c])if(row[j][1]-row[j][0]>=1e-10)throw Error('wide endpoint replay');
}
if(a[0][0]<=rat(6079625,10000000)[1]||a[0][1]>=rat(6079626,10000000)[0])throw Error('known normalization guard');
console.log(JSON.stringify({Bargs:[.25,.5,2],a,b,c}));
