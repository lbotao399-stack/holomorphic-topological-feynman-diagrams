
const dv=new DataView(new ArrayBuffer(8));
function up(x){if(x===Infinity)return x;if(x===0)return Number.MIN_VALUE;dv.setFloat64(0,x);dv.setBigUint64(0,dv.getBigUint64(0)+(x>0?1n:-1n));return dv.getFloat64(0);}
const dn=x=>-up(-x), I=x=>[x,x];
function add(a,b){return[dn(a[0]+b[0]),up(a[1]+b[1])]}
function neg(a){return[-a[1],-a[0]]}
const sub=(a,b)=>add(a,neg(b));
function mul(a,b){let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[dn(Math.min(...z)),up(Math.max(...z))]}
function div(a,b){if(b[0]<=0)throw 0;return mul(a,[dn(1/b[1]),up(1/b[0])]);}
const im=(a,x)=>mul(a,I(x)), one=a=>sub(I(1),a);
function sq(a){return[a[0]*a[1]<=0?0:dn(Math.min(a[0]*a[0],a[1]*a[1])),up(Math.max(a[0]*a[0],a[1]*a[1]))]}
function sqrt1(x){if(x<=0)return I(0);if(x<2**(-900))return im(sqrt1(x*2**1000),2**(-500));let v=Math.sqrt(x),a=dn(v),b=up(v);while(up(a*a)>x)a=dn(a);while(dn(b*b)<x)b=up(b);return[a,b]}
function rt(a){return[sqrt1(a[0])[0],sqrt1(a[1])[1]]}
const clip=(a,l,h)=>[Math.max(a[0],l),Math.min(a[1],h)];
const pi=sub(im(atan0(div(I(1),I(5))),16),im(atan0(div(I(1),I(239))),4)); // 25/8 < pi < 101/32, e.g. Machin plus alternating sums
const ps=div(I(5),im(pi,64));
function atan0(x){let p=x, xx=sq(x), a=I(0);for(let j=0;j<15;j++){let term=div(p,I(2*j+1));a=j%2?sub(a,term):add(a,term);p=mul(p,xx);}let pe=div(p,I(31)),e=Math.max(-pe[0],pe[1]);return[dn(a[0]-e),up(a[1]+e)];}
const halfAtan=atan0(I(.5));
function at(x){if(x[1]<=.5)return atan0(x);return add(halfAtan,atan0(div(sub(x,I(.5)),add(I(1),im(x,.5)))));}
function phiPt(x){if(x<=0)return I(0);if(x>=1)return im(pi,.5);let X=I(x), y=one(X);let th=x<=.5?at(rt(div(X,y))):sub(im(pi,.5),at(rt(div(y,X))));return clip(sub(th,rt(mul(X,y))),0,pi[1]/2);}
function phi(x){x=clip(x,0,1);return[phiPt(x[0])[0],phiPt(x[1])[1]]}

function beta(R,S2){ // 4*Beta(R,S2/2), R a positive integer
 let out=I(4);
 for(let j=0;j<R;j++)out=mul(out,div(I(j===0?2:2*j),I(S2+2*j)));
 return out;
}
function coeff(N){
 let table=[];
 for(let j=0;j<=N;j++)for(let i=0;i<=j;i++){
  let bin=I(1);
  for(let l=1;l<=i;l++)bin=mul(bin,div(I(j+1-l),I(l)));
  let vals=[];
  for(let m=0;m<3;m++){
   let x=I(1);for(let l=0;l<j;l++)x=mul(x,div(I(1+2*m+2*l),I(2*(l+1))));
   vals.push(mul(mul(x,bin),beta(4+m+i,3+2*(j-i)))[0]);
  }
  table.push([i,j-i,vals]);
 }
 return table;
}
function pov(x,n){let arr=[1];for(let i=1;i<=n;i++)arr.push(Math.max(0,dn(arr[i-1]*x)));return arr;}
function markerLo(w,d){
 if(w===Infinity)return 0;
 let M=0,m=96;
 for(let j=1;j<=m;j++){
  let u=div(I(j),I(2*m)),p=mul(one(im(u,2)),one(u)),x=div(im(u,w),I(d)),a=sq(x);
  if(a[1]>=256)continue;
  let e=clip(one(div(a,I(256))),0,1);
  for(let k=0;k<8;k++)e=sq(e);
  M=dn(M+mul(clip(p,0,1),e)[0]);
 }
 return Math.max(0,mul(div(I(12),I(5*m)),I(M))[0]);
}
function runA(n,N,ds){
 let table=coeff(N),parts=ds.map(()=>0), markers=ds.map(d=>Array.from({length:n},(_,j)=>{let z=[j/n,(j+1)/n],wd=div(one(I(z[0])),add(I(1),I(z[0])))[1],wr=j===n-1?Infinity:div(add(I(1),I(z[1])),one(I(z[1])))[1];return [markerLo(wd,d),markerLo(wr,d)];}));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  let u=[i/n,(i+1)/n],z=[j/n,(j+1)/n],h=sq(u),Z=sq(z),A=div(I(1),add(I(1),h)),K1=add(h,Z),K2=add(I(1),mul(h,Z));
  const q=clip(one(Z),0,1), st=clip(one(h),0,1),dk=mul(q,st),x1=mul(q,A),x2=mul(h,x1);
  const x1L=pov(Math.max(0,x1[0]),N),x2L=pov(Math.max(0,x2[0]),N),qL=pov(q[0],N);
  const Q1L=x1L,Q2L=x2L;
  const S=Array.from({length:N+1},(_,n)=>{let y=0;for(let k=0;k<=n;k++)y=dn(y+dn(Q1L[k]*Q2L[n-k]));return Math.max(0,dn(y/(n+1)));});
  const b=mul(div(I(5),im(pi,6)),mul(h,div(one(sq(h)),sq(sq(add(I(1),h))))));
  let d1=0,d0=0,dq=0,dq0=0;
  for(let [i,r,c] of table){
   d1=dn(d1+dn(dn(c[2]*S[i])*dn(qL[r]/(r+1))));
   if(r===0){d0=dn(d0+dn(c[0]*Q1L[i]));dq0=dn(dq0+dn(c[1]*S[i]));}
   d0=dn(d0+dn(dn(dn(c[0]*Q1L[i])*qL[r])*z[0]));
   dq0=dn(dq0+dn(dn(dn(c[1]*S[i])*qL[r])*z[0]));
  }
  const base=clip(mul(b,dk),0,Infinity);
  const direct=mul(mul(base,q),mul(im(sq(A),.75),I(Math.max(0,d1))));
  const recip=mul(base,add(div(I(Math.max(0,d0)),I(mul(K1,K2)[1])),div(mul(im(A,.5),I(Math.max(0,dq0))),I(K2[1]))));
  parts.forEach((v,k)=>{let [p,m]=markers[k][j];parts[k]=dn(dn(v+dn(direct[0]*p))+dn(recip[0]*m));});
 }
 return parts.map(x=>dn(x/(n*n)));
}

const ds=Array.from({length:60},(_,k)=>(6+k)/128),res=runA(128,36,ds);
const A=[3863,4490,5098,5688,6259,6813,7351,7872,8377,8867,9343,9805,10253,10687,11109,11518,11915,12301,12675,13038,13390,13732,14064,14387,14700,15003,15298,15585,15862,16132,16394,16649,16896,17136,17369,17595,17815,18028,18236,18437,18633,18824,19009,19189,19364,19534,19700,19861,20017,20170,20318,20462,20603,20740,20873,21003,21129,21253,21373,21490];
for(let j=0;j<A.length;j++)if(!(res[j]>up(A[j]/1000000)))throw Error("directed active dyadic lower "+j);
console.log(res);
