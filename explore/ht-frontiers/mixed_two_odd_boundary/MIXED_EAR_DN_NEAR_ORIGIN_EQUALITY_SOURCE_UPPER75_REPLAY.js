// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
const prepP=[];function PfastPlan(k){
 let F=1n;for(let n=2;n<=k+2;n++)F*=BigInt(n);
 let C=Array.from({length:k+2},(_,i)=>Array.from({length:i+1},(_,j)=>choose(i,j))),T=[];
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  const K=k+1-i,N=i-l-h,m=k+1-l;
  const H1=ints(K,j=>2+2*j),H2=ints(i-l,j=>2+2*j),I1=ints(K+h,j=>3+2*j),I2=ints(N,j=>1+2*j);
  const dh=Math.ceil(m/2),di=Math.floor(m/2);
  (K>=i-l?H1:H2).splice(0,dh);
  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);
  T.push([C[k+1][i]*C[i][l]*C[i-l][h]*(F/BigInt(k+2+l-i+h))*2n**BigInt(l),
     [...H1,...H2,...I1,...I2].map(BigInt),ints(l,j=>BigInt(1+2*j))]);
 }
 return [T,F*2n**BigInt(2*k+2)]
}
function P(k,s){
 if(!prepP[k])prepP[k]=PfastPlan(k);
 let [T,F]=prepP[k],sum=0n,S=2n*BigInt(s);
 for(let [w,H,I] of T){for(let n of H){w*=n-S;if(!w)break;}if(w)for(let n of I)w*=n+S;sum+=w;}
 return Q(sum,F);
}
function coeff(k,j){let d=1n;for(let l=1;l<=k+4;l++)if(l!==j)d*=BigInt(l-j);return mul(Q(96,5n*d),P(k,j))}
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}
function native(k){let S=Q(0),deg=null;
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;
  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}
  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);
 }
 if(deg!==4)throw Error('wrong pi power');return S;
}

const sub=(a,b)=>add(a,mul(Q(-1),b));const V=(q)=>q.map(String).join('/');
const mom=(k,j2)=>ints(k+4,j=>mul(coeff(k,j+1),Q(2,2*(j+1)+j2))).reduce(add,Q(0));
const ex=mom(0,1), ex3=mom(0,3), xc=add(sub(ex,mul(Q(4),mom(1,1))),mul(Q(4),mom(2,1)));
let k=mul(Q(4),ex),j=mul(Q(16,3),ex3),l=mul(Q(8),xc);
console.log('k,j,2kc times sqrt pi',V(k),V(j),V(l));

const z=Q(0),one=Q(1),S0=Q(1,4),J0=18,K0=120;
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k]){cCache[k]=ints(k+4,i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}

const X=Number(process.argv[2]||384), K=1600;
const start=Number(process.argv[4]||K/2),end=Number(process.argv[5]||Math.ceil(7*K/4));
const cv=Array.from({length:J0+1},(_,i)=>cov(i)), mass=[],moms=[];
const mp=(p,t)=>{let x=z;for(let j=p.length-1;j>=0;j--)x=add(p[j],mul(t,x));return x;};
const SCALE=10n**18n;
const ratN=r=>Number(r[0]*SCALE/r[1])/1e18;
const eps=2e-13, G0=1e-11, err=x=>eps*Math.max(1,Math.abs(x));
function guard(l,h){return [l-err(l),h+err(h)]}
const aI=(a,b)=>guard(a[0]+b[0],a[1]+b[1]), sI=(a,b)=>guard(a[0]-b[1],a[1]-b[0]);
const mI=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return guard(Math.min(...v),Math.max(...v))};
const iC=x=>[x,x], unit=x=>[Math.max(0,x[0]),Math.min(1,x[1])];
function divI(a,b){if(b[0]<=0)throw Error('nonpositive denominator');return mI(a,guard(1/b[1],1/b[0]));}
function inv1I(x){return divI([1,1], aI([1,1],x));}
function log1p(x){let u=x/(2+x),c=u,o=u,uu=u*u;for(let k=1;k<=24;k++){c*=uu;o+=c/(2*k+1)}return 2*o}
function piI(q,j){let a=[1,1],b=q;while(j){if(j&1)a=mI(a,b);j>>=1;if(j)b=mI(b,b)}return a;}
for(let n=0;n<=J0;n++){
 let d=cv[n],k=d.length-1, b=ints(k+1,i=>ints(i+1,j=>mul(d[j],Q(choose(i,j),choose(k,j)))).reduce(add,z));
 if(b.some(x=>x[0]<0n))throw Error('negative signed covariance density '+n);
 const q=[z,...d.map((x,i)=>rat(x,Q(i+1)))];let C=1n;for(let x of q)C=C/gcd(C,x[1])*x[1];const Dn=q.map(x=>x[0]*(C/x[1])),Dpow=ints(Dn.length,j=>BigInt(X*X)**BigInt(j)),last=Dn.length-1,den=C*Dpow[last];
 const e=ints(X+1,i=>{let v=0n,jj=BigInt(i*i);for(let j=last;j>=0;j--)v=v*jj+Dn[j]*Dpow[last-j];return v;});
 const mm=ints(X,i=>e[i+1]-e[i]);if(mm.some(x=>x<0n))throw Error('negative bin mass');
 mass.push(mm.map(x=>{let s=Number(x*SCALE/den)/1e18,d0=Math.abs(s)*1e-13+2e-18;return [Math.max(0,s-d0),s+d0]}));moms.push(Number(e[X]*SCALE/den)/1e18);
}
console.log('positive covariance densities through',J0);

const prior=native(0);
let vCum=one, yCum=one, vLast=z, tr=Q(8);
for(let n=1;n<=12;n++){vLast=rat(native(n),prior);vCum=add(vCum,vLast);yCum=mul(yCum,Q(5+2*n,8+2*n));}
for(let i=0;i<=12;i++)tr=mul(tr,Q(7+2*i,8+2*i));
const rayBound=mul(Q(1,4),add(Q(16,5),add(vCum,mul(rat(vLast,yCum),tr))));
if(!eq(rayBound,Q(55241274313n,39360921600n)))throw Error('wrong inverse-ray upper');
let binomLower=Q(2), term=one;
for(let j=1;j<=4;j++){term=mul(term,Q(J0+2-j,(J0+1)*j));if(j>=2)binomLower=add(binomLower,term);}
if(!gt(binomLower,Q(50,19)))throw Error('wrong improved tail multiplier');
const sumM=moms.reduce((a,b)=>a+b,0), RAY=ratN(rayBound), tailM=RAY-sumM+1e-11;

// Cartesian power coefficients of L_m=P_m/(1+r)^(m+1), positivity by recurrence.
const poly=[null,[1]];
for(let m=1;m<=2*J0+5;m++){let d=poly[m],e=[];for(let i=0;i<=d.length;i++)e.push((d[i]||0)*(1+i/(2*m))+(d[i-1]||0)*(m+i-2)/(2*m));poly.push(e);}
function fL(r,m){
 let b=poly[m],n=0;for(let i=b.length-1;i>=0;i--)n=n*r+b[i];let d=1;for(let i=0;i<=m;i++)d*=1+r;return n/d;
}

const angN=Number(process.argv[3]||512);
const src=.75, a=guard(src,src), pi=guard(3.141592653589793,3.141592653589793);
function sqr(x){if(x[0]>=0)return guard(x[0]*x[0],x[1]*x[1]);if(x[1]<=0)return sqr([-x[1],-x[0]]);return [0,guard(0,Math.max(x[0]*x[0],x[1]*x[1]))[1]];}
function sqrtI(x){let lo=Math.max(0,x[0]),hi=Math.max(0,x[1]),u=Math.sqrt(lo),v=Math.sqrt(hi);let l=Math.max(0,u-2e-13*Math.max(1,u)),h=v+2e-13*Math.max(1,v);if((l>0&&l*l>lo*(1-1e-15))||(hi>0&&h*h<hi*(1+1e-15)))throw Error('sqrt guard');return [l,h]}
function atans(y){let t=y,z=y*y,a=y;for(let j=1;j<=22;j++){t*=-z;a+=t/(2*j+1)}return a}
const pi4=4*atans(1/5)-atans(1/239);function atan(x){if(x===Infinity)return 2*pi4;if(x<0)return -atan(-x);if(x>1)return 2*pi4-atan(1/x);if(x>.4)return pi4+atans((x-1)/(x+1));return atans(x)}
function atI(x){return guard(atan(x[0])-1e-12,atan(x[1])+1e-12)}

const WF=1, alpha=(1-WF)**2/WF, delta2=(1-WF)**2;
const boxes=[];
for(let i=0;i<angN;i++){let u=guard(i/angN,(i+1)/angN);if(i===0)u[0]=0;if(i===angN-1)u[1]=1;
 let h=aI([1,1],sqr(u)),dd=divI(sqr(u),sqr(h)), jac=divI(mI([2,2],u),sqr(h)), W=divI([2,2],h);
 for(let m of [divI(sqr(u),h),divI([1,1],h)]){
  let th=sI([1,1],m),F=aI([1,1],mI(a,sI(m,[.5,.5]))), ma=aI(m,mI([WF,WF],th)),mb=sI(m,mI([WF,WF],th));
  boxes.push([dd,mI(W,piI(F,4)),mI(jac,piI(F,3)),ma,mb]);
 }
}
function eeAr(mu,d,B){
 let r=sqrtI(mI(d,B)),lim=2*pi4,lo,hi;
 if(r[0]<=0){lo=mu[0]<0?-lim:(mu[0]>0?atan(mu[0]/r[1]):0);hi=mu[1]>0?lim:(mu[1]<0?atan(mu[1]/r[1]):0);}
 else{let x=divI(mu,r);lo=atan(x[0]);hi=atan(x[1]);}
 return guard(lo-1e-12,hi+1e-12);
}
function ear(t){
 let D=[0,0],P=[0,0],tt=guard(t,t),B=aI(mI([WF,WF],tt),[delta2,delta2]),Bp=aI(B,[4*WF,4*WF]),sr=sqrtI(B),sp=sqrtI(Bp);
 for(let [d,V,G,ma,mb] of boxes){
  D=aI(D,mI(V,divI(mI(tt,d),aI(mI(B,d),sqr(ma)))));
  let AN=divI(mI([1-WF,1-WF],eeAr(ma,d,B)),sr),BP=divI(mI([1+WF,1+WF],eeAr(mb,d,Bp)),sp);
  P=aI(P,mI(G,aI(AN,BP)));
 }
 return sI(mI([2/angN,2/angN],D),mI(mI(a,[8/(WF*angN),8/(WF*angN)]),P));
}
function ipw(x,n){let y=1;for(let j=0;j<n;j++)y*=x;return y;}
function invActive(x){const l=x*x+alpha+2,h=sqrtI(mI(guard(l-2,l-2),guard(l+2,l+2))),q=divI([2,2],aI([l,l],h)); const f=v=>{let q2=v*v;return ipw(v,5)*(q2*q2+6*q2+1)/ipw(1-q2,7)};return [f(q[0])*(1-1e-11),f(q[1])*(1+1e-11)];}
function mixedBox(t0,t1){
 const L=t0+alpha+2,H=t1+alpha+2, y=4/(L*L)*(1+3e-14), yl=4/(H*H)*(1-3e-14);
 const loR=sqrtI(divI([WF,WF],[H,H]))[0],hiR=sqrtI(divI([WF,WF],[L,L]))[1];
 let w=1/ipw(L,5)*(1+3e-14),z=1/ipw(H,5)*(1-3e-14), upper=0,lower=0;
 for(let n=0;n<=J0;n++){
  let m=2*n+5,G=0,g=0,ms=mass[n];
  for(let i=0;i<X;i++){G+=ms[i][1]*(fL(loR*i/X,m)+2e-11);g+=ms[i][0]*Math.max(0,fL(hiR*(i+1)/X,m)-2e-11);}
  let q=(2*n+4)*(2*n+3)*(2*n+2)*(2*n+1)/24;
  upper+=w*q*G;lower+=z*q*g;w*=y;z*=yl;
 }
 const n=J0+1;let p=[1];for(let j=1;j<=4;j++){let b=Array.from({length:p.length+1},()=>0);for(let i=0;i<p.length;i++){b[i]+=(2*n+j)*p[i];b[i+1]+=2*p[i];}p=b;}
 const z0=1-y-1e-13;
 const mu=[1/z0,y/z0**2,y*(1+y)/z0**3,y*(1+4*y+y*y)/z0**4,y*(1+11*y+11*y*y+y**3)/z0**5];
 const ut=p.reduce((a,b,i)=>a+b*mu[i],0)/24;
 const tail=3*w*ut*(moms[J0]+1e-11)*(1+1e-11);
 return [lower*(1-1e-11)-tail*(1+1e-11)-2e-9/ipw(L,5),(upper+tail)*(1+1e-11)+2e-9/ipw(L,5)];
}
const grid=[];for(let i=160;i<1024;i++)grid.push(i/512);
for(let j=1;j<=6;j++)for(let i=0;i<256;i++)grid.push(2**j*(1+i/256));grid.push(128);
let integral=[0,0], ER=ear(16);if(!(ER[0]>0))throw Error('tail ear sign');
let E=ear(25/256);if(!(E[1]<0&&alpha+25/256<.1))throw Error('negative head prerequisites');
for(let j=0;j<grid.length-1;j++){
 let x=grid[j],y=grid[j+1],t0=x*x,t1=y*y,F=ear(t1),ee=[E[0],F[1]], [m0,m1]=mixedBox(t0,t1),a0=invActive(y)[0],a1=invActive(x)[1],
 h=[a0-m1,a1-m0], g0=2*ipw(x,7)*(1-1e-11),g1=2*ipw(y,7)*(1+1e-11),
 gh=[Math.min(g0*h[0],g1*h[0]),Math.max(g0*h[1],g1*h[1])];
 integral=aI(integral,mI([y-x,y-x],mI(gh,ee)));E=F;
}
let head=0;for(let i=0;i<160;i++){let x=i/512,y=(i+1)/512;if(x===0)continue;let ee=ear(y*y);if(!(ee[1]<0))throw Error('negative head sign');let t=x*x+alpha, M=(7/150)/ipw(t,3)+(66/1024)/(ipw(t,2)*Math.sqrt(t));let A=invActive(y)[0],d=-1;const g=Math.max(0,A-M*(1+1e-11));head+=(y-x)*2*ipw(x,7)*ee[1]*g;}const tail=46/16384;const upper=integral[1]+tail+head+1e-7;console.log({integral,tail,upper});if(!(upper<-.06))throw Error('no strict upper margin');
