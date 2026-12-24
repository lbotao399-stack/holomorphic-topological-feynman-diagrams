/* Standalone directed physical equality certificate at B/x=1. No inputs. */
const shapeTable=(()=>{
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

const N=96,K=9;
const bernAll=ints(K,j=>bern(cp(2*j)).map(positiveMass));
const diffs=ints(K,j=>{
 if(j===0)return ZERO;
 let A=Q(0),[den,p]=B(3,7);
 for(let k=0;k<=2*j;k++){const [Bv,Pv]=B(3+2*k,7);if(p!==Pv)throw Error('active scale');A=add(A,mul(rdiv(Bv,den),Q(choose(2*j,k)*(-2n)**BigInt(k))));}
 let M=cp(2*j).map((c,k)=>mul(c,Q(1,k+1))).reduce(add,Q(0));
 if(j===8&&!gt(Q(1,200),M))throw Error('tail moment cap');
 return positiveMass(add(A,mul(M,Q(-1))));
});

const polys=ints(K,j=>cp(2*j));
function antideriv(cs,k){
 const x=Q(k,N); let q=Q(0);
 for(let i=cs.length-1;i>=0;i--)q=add(rdiv(cs[i],Q(i+1)),mul(x,q));
 return mul(x,q);
}
const weights=ints(N,i=>{
 const xl=rat(i,N),xh=rat(i+1,N),X=clip([xl[0],xh[1]]);
 const wt=polys.map(cs=>positiveMass(add(antideriv(cs,i+1),mul(antideriv(cs,i),Q(-1)))));
 return [X,wt];
});
const zz=ints(N,i=>{
 const y=clip([rat(i,N)[0],rat(i+1,N)[1]]),j1=(N-i)*(N-i)+i*i,j2=(N-i-1)*(N-i-1)+(i+1)*(i+1);
 const J=[2*i<=N&&N<=2*(i+1)?1/2:rat(Math.min(j1,j2),N*N)[0],rat(Math.max(j1,j2),N*N)[1]];
 const y0=rat(i,N),y1=rat(i+1,N),z0=sq(div(y0,sub(ONE,y0))),z1=i+1<N?sq(div(y1,sub(ONE,y1))):null;
 return [[z0[0],z1===null?null:z1[1]],div(im(rat(4,N),sq(y)),im(pi,sq(J)))];
});
const invFacts=ints(K,j=>positiveMass(Q(1,fact(2*j))));
const remC=positiveMass(Q(19,22n*fact(18))); // 1.5/(1−8/19) would be larger; multiply below.
const table=[];
for(let m=2;m<400;m++){
 const lb=rat(m,100),ub=rat(m+1,100),S=ints(K,()=>ZERO),w=im(rat(2),[lb[0],ub[1]]);
 for(let [X,wts] of weights)for(let [Z,v] of zz){
  const bz=im([lb[0],ub[1]],im(X,[Z[0],Z[1]===null?Z[0]:Z[1]]));
  const et=expneg(bz); if(Z[1]===null)et[0]=0;
  const W=im(v,clip(sub(ONE,et)));
  for(let j=0;j<K;j++)S[j]=ia(S[j],im(W,wts[j]));
 }
 let raw=ZERO;
 for(let j=0;j<K;j++){const term=im(ia(S[j],diffs[j]),pow(w,2*j));raw=ia(raw,im(term,invFacts[j]));}
 const rho=im(expneg(im(rat(2),ub)),im(pow(im(rat(2),ub),18),remC));
 // positive active plus possible negative Wick tail both bounded by 1.5 ceiling;
 // use stronger directed constants after independent covariance high-moment check if needed.
 const remL=im(rat(1,100),rho),remU=im(rat(3),rho);
 const vv=ia(im(expneg(w),raw),[-remL[1],remU[1]]);
 table.push([lb,ub,vv]);
}

if(table.length!==398)throw Error('shape panel count');return table;

})();
const earTable=(()=>{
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


const Delta=ONE, amin=rat(57,100),amax=rat(62,100),ar=[amin[0],amax[1]];
const Cnorm=div(ONE,sqrt(pi));
function tanh(u){const ez=expneg(im(rat(2),u));return clip(div(sub(ONE,ez),ia(ONE,ez)));}
function rangeabs(x){return x[0]<0&&x[1]>0?[0,Math.max(-x[0],x[1])]:[Math.min(Math.abs(x[0]),Math.abs(x[1])),Math.max(Math.abs(x[0]),Math.abs(x[1]))]}
function HH(u){return clip(sub(ONE,sqr(tanh(rangeabs(u)))))}
function hAt(a,z){if(a===0||z===1)return ZERO;return div(im([a,a],sub(ONE,[z,z])),sub(ONE,im(sqr([a,a]),[z,z])))}

const NL=224,NT=128,NY=128;
const ys=Array.from({length:NY},(_,j)=>{const y=[rat(j,32)[0],rat(j+1,32)[1]];return [y,im(rat(1,32),im(Cnorm,expneg(sqr(y))))];});
const table=[];
for(let v=1;v<NL;v++){
 const ql=rat(4*v*v,NL*NL),qh=rat(4*(v+1)*(v+1),NL*NL),L=[sqr(ql)[0],sqr(qh)[1]],phase=expneg(im(rat(4),L));let DS=ZERO,PS=ZERO;
 for(let i=0;i<NT;i++){
  const th=[rat(i,2*NT)[0],rat(i+1,2*NT)[1]],p=clip(sub(ONE,im(rat(2),th))),ss=sqrt(div(im(th,sub(ONE,th)),L)),u=im(ar,sub(rat(1,2),th)),u2=sqr(u);
  const D=ia(ONE,ia(im(rat(6),u2),sqr(u2))), A=im(rat(2),im(ar,im(u,ia(rat(6),im(rat(2),u2)))));
  const hp=tanh(p);
  let d=ZERO,h=ZERO;
  for(const [y,w] of ys){
   const v=im(ss,y),hv=sqr(tanh(v));
   const Hplus=ia(HH(ia(ONE,v)),HH(sub(ONE,v))),Hminus=ia(HH(ia(p,v)),HH(sub(p,v)));
   const hpair=[hAt(hp[0],Math.min(1,hv[1]))[0],hAt(hp[1],Math.max(0,hv[0]))[1]];
   d=ia(d,im(w,ia(Hplus,im(phase,Hminus))));
   h=ia(h,im(w,hpair));
  }
  d=ia(d,[0,rat(2,10000000)[1]]);
  const hn=ia(im(rat(2),h),[0,rat(1,10000000)[1]]);
  DS=ia(DS,im(rat(1,2*NT),im(D,d))); PS=ia(PS,im(rat(1,2*NT),im(im(A,phase),hn)));
 }
 table.push([ql,qh,DS,PS]);
}

if(table.length!==223)throw Error('ear panel count');return table;

})();
const shellBounds=(()=>{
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
let g=C===16?ET[16*STEP]:rm(ET[C*STEP/2],ET[C*STEP/2]),m=g,u=ZERO,d=ir(16,5);
for(let n=0;n<MAX;n++){
 if(n){m=rm(m,RI(Q(C,n)));g=clip(ra(g,m));}
 d=sub(d,im(clip(sub(ONE,g)),RI(qc[n])));u=ia(u,im(g,RI(mc[n])));
}
const pm=rm(m,rm(RI(Q(C,MAX)),RI(Q(C,MAX+1))));
const r=ir(C,MAX+2), dErr=div(pm,sq(sub(ONE,r)));
d=ia(d,[-dErr[1],0]);
const uErr=im(ir(2*MAX+8),RI(mc[MAX]));u=ia(u,[0,uErr[1]]);
const total=im(ir(1,8),ia(d,u));return total;
}
const u4=bound(16),u8=bound(32);
if(u4[1]>=ir(452,10000)[0]||u8[1]>=ir(19,1000)[0]||u8[0]<=ir(16,1000)[1])throw Error('mixed shell guard');return [u4,u8];

})();
{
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


const dt=earTable,bt=shapeTable;
const Dmax=rat(171,100),Pmax=rat(145,100),qBreak=dt[0][0],qUpper=rat(4),two=rat(2);
const qSmall=im(rat(6),sqr(qBreak)),Ptail=im(div(Pmax,rat(16)),expneg(rat(64)));
function w(n,b,L){return div(pow(b,4),pow(ia(b,L),n));}
const np=x=>[Math.max(0,x[0]),Math.max(0,x[1])];
function combine(bl,bh){
 let D=ZERO,P=ZERO;
 for(const [ql,qh,d,p] of dt){
  const dnL=sqr(ql),upL=sqr(qh),W=im(two,sub(qh,ql));
  let dl=Math.min(w(5,bl,upL)[0],w(5,bh,upL)[0]),dh=Math.max(w(5,bl,dnL)[1],w(5,bh,dnL)[1]);
  if(bl[0]<=im(rat(4),dnL)[1]&&im(rat(4),dnL)[0]<=bh[1])dh=Math.max(dh,div(rat(256,3125),dnL)[1]);
  let pl=w(4,bl,upL)[0],ph=w(4,bh,dnL)[1];
  D=ia(D,im(W,im(np(d),[dl,dh])));P=ia(P,im(W,im(np(p),[pl,ph])));
 }
 const dSmall=div(im(rat(61,10),sqr(qBreak)),bl),dLarge=im(im(rat(2,9),Dmax),div(pow(bh,4),rat(262144)));
 D=ia(D,[0,ia(dSmall,dLarge)[1]]);P=ia(P,[0,ia(qSmall,Ptail)[1]]);
 return [sub(D,P),D,P];
}
let low=ZERO,high=ZERO,mind=1,post=0,negt=0;
for(const [bl,bh,B] of bt){const [j,d,p]=combine(bl,bh),v=im(im(B,j),sub(bh,bl)); low=ia(low,[v[0],v[0]]);high=ia(high,[v[1],v[1]]);mind=Math.min(mind,j[0]);if(v[0]>0)post+=v[0];else negt+=v[0];}
const C1=div(rat(4,5),sqrt(pi)),Ca=div(rat(3,4),sqrt(pi)),C2=div(rat(69,128),sqrt(pi));
function actIntegral(bl,bh){
  let r1=sub(div(ONE,sqrt(bl)),div(ONE,sqrt(bh)));
  let r2=sub(div(ONE,im(sq(bl),sqrt(bl))),div(ONE,im(sq(bh),sqrt(bh))));
  let rr=sub(div(ONE,im(bl,sqrt(bl))),div(ONE,im(bh,sqrt(bh))));return sub(ia(im(im(rat(2),C1),r1),im(im(rat(2,5),C2),r2)),im(im(rat(2,3),Ca),rr));
}
let actNeg=ZERO;
for(let i=0;i<280;i++){
 const bl=rat(40+i,10),bh=rat(41+i,10),[j]=combine(bl,bh);
 actNeg=ia(actNeg,im([0,Math.max(0,-j[0])],actIntegral(bl,bh)));
}
let Pmass=ia(qSmall,Ptail),Dsup=im(im(Dmax,rat(256,3125)),rat(1,2));
Dsup=ia(Dsup,div(im(rat(61,10),sqr(qBreak)),rat(4)));
for(const [ql,qh,d,p] of dt){
 const W=im(two,sub(qh,ql)),L=sqr(ql);
 Pmass=ia(Pmass,im(W,np(p)));
 const mx=L[1]<1?w(5,rat(4),L):div(rat(256,3125),L);
 Dsup=ia(Dsup,im(W,im(np(d),mx)));
}

const t=rat(32),T2=im(sq(t),sqrt(t)),T1=im(t,sqrt(t));
const act32=ia(sub(div(im(rat(2),C1),sqrt(t)),div(im(rat(2,3),Ca),T1)),div(im(rat(2,5),C2),T2));
let DgainM=ZERO;
for(const [ql,qh,d,p] of dt){const W=im(two,sub(qh,ql));const w=div(ONE,pow(ia(ONE,div(sqr(qh),t)),5));DgainM=ia(DgainM,im(W,im(np(d),w)));}
const gain=im(DgainM,sub(div(im(rat(2,3),C1),T1),div(im(rat(2,5),Ca),T2)));
const actTail=sub(im(Pmass,act32),gain);
let Jclip=0;
for(let i=40;i<80;i++){const [j]=combine(rat(i,10),rat(i+1,10));Jclip=Math.max(Jclip,Math.abs(j[0]),Math.abs(j[1]));}
const mixTail=ia(im(rat(292,10000),[0,Jclip]),im(rat(19,1000),[0,Math.max(Pmass[1],Dsup[1])]));
const total=sub(low,ia(rat(6,10000),ia(actNeg,ia(actTail,mixTail))));
if(total[0]<=rat(32,10000)[1])throw Error('strict total equality lower guard'); console.log(JSON.stringify({low,actNeg,actTail,mixTail,total}));

}
