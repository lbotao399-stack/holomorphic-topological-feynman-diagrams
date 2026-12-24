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

const z=Q(0),one=Q(1),S0=Q(1,4),J0=16,K0=120;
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

const cq=a=>[1040,-2016,24,-504,-15].map((c,j)=>mul(Q(c),pw(a,j))).reduce(add,z);
if(!gt(cq(Q(489,1000)),z)||!gt(z,cq(Q(4891,10000))))throw Error('exact source collar');
const vn=native(0);let vm=z,yw=one,tail=Q(8),total=one;
for(let n=1;n<=12;n++){vm=rat(native(n),vn);total=add(total,vm);yw=mul(yw,Q(5+2*n,8+2*n));}
for(let n=0;n<=12;n++)tail=mul(tail,Q(7+2*n,8+2*n));
const rayStrict=mul(Q(1,8),add(Q(16,5),add(total,mul(rat(vm,yw),tail))));
if(!eq(rayStrict,Q(55241274313n,78721843200n)))throw Error('fair inverse rate bound');
const angN=Number(process.argv[3]||512);
const a=guard(.489,.4891), pi=guard(3.141592653589793,3.141592653589793);
function sqr(x){if(x[0]>=0)return guard(x[0]*x[0],x[1]*x[1]);if(x[1]<=0)return sqr([-x[1],-x[0]]);return [0,guard(0,Math.max(x[0]*x[0],x[1]*x[1]))[1]];}
function sqrtI(x){let lo=Math.max(0,x[0]),hi=Math.max(0,x[1]);let l=lo?Math.max(0,Math.sqrt(lo)-2e-13):0,h=Math.sqrt(hi)+2e-13;if(l*l>lo||h*h<hi)throw Error('sqrt guard');return [l,h]}
function atans(y){let t=y,z=y*y,a=y;for(let j=1;j<=22;j++){t*=-z;a+=t/(2*j+1)}return a}
const pi4=4*atans(1/5)-atans(1/239);function atan(x){if(x===Infinity)return 2*pi4;if(x<0)return -atan(-x);if(x>1)return 2*pi4-atan(1/x);if(x>.4)return pi4+atans((x-1)/(x+1));return atans(x)}
function atI(x){return guard(atan(x[0])-1e-12,atan(x[1])+1e-12)}
const boxes=[];
for(let i=0;i<angN;i++){let u=guard(i/angN,(i+1)/angN);if(i===0)u[0]=0;if(i===angN-1)u[1]=1;
 let u2=sqr(u),h=aI([1,1],u2),d=divI(u2,sqr(h)),m=divI([1,1],h),delta=sI(m,[.5,.5]);delta[0]=Math.max(0,delta[0]);let ad=mI(a,delta);
 let fplus=aI([1,1],ad),fmin=sI([1,1],ad),FD=mI(divI([2,2],h),aI(piI(fplus,4),piI(fmin,4)));
 let gap=aI(mI([6,6],ad),mI([2,2],piI(ad,3))), jac=divI(mI([2,2],u),sqr(h)),P=mI(gap,jac);
 boxes.push([d,FD,delta,P]);
}
function ear(t){
 let D=[0,0],P=[0,0],tt=guard(t,t),pl=aI(tt,[4,4]),sr=sqrtI(pl);
 for(let [d,W,delta,p] of boxes){let y=mI(tt,d);D=aI(D,mI(W, divI(y,aI([1,1],y))));
 let x=mI([2,2],delta),dd=sqrtI(mI(d,pl)),lo= x[0]<=0?0:x[0]/dd[1]-2e-13,hi=dd[0]<=0?Infinity:x[1]/dd[0]+2e-13;
 P=aI(P,mI(p,atI([Math.max(0,lo),hi])));}
 return sI(mI([2/angN,2/angN],D),divI(mI(a,mI([16/angN,16/angN],P)),sr));
}
function valA(x){let t=iC(x*x),u=aI(t,[4,4]);return divI(mI([2,2],aI(sqr(aI(t,[2,2])),[4,4])),mI(piI(u,3),sqrtI(u)));}
function ipw(x,n){let y=1;for(let j=0;j<n;j++)y*=x;return y;}
function valM(t){
 const r=1/Math.sqrt(2+t),y=4/(2+t)**2;let w=1/(2+t)**5, ret=0;
 for(let n=0;n<=J0;n++){
  let m=2*n+5,h=0,ms=mass[n];
  for(let i=0;i<X;i++)h+=ms[i][1]*(fL(r*i/X,m)+2e-11);
  let chooseN=(2*n+4)*(2*n+3)*(2*n+2)*(2*n+1)/24;
  ret+=w*chooseN*h;w*=y;
 }
 return ret;
}
function mixedUpper(t0,t1){
 // Upper bound each retained term at the larger-L endpoint and the stronger prefactor endpoint.
 const r=(1/sqrtI([2+t1,2+t1])[1])*(1-2e-14),L=2+t0,y=4/(L*L)*(1+2e-14);let w=(1/ipw(L,5))*(1+2e-14),ret=0;
 for(let n=0;n<=J0;n++){
  let m=2*n+5,h=0,ms=mass[n];
  for(let i=0;i<X;i++)h+=ms[i][1]*(fL(r*i/X,m)+2e-11);
  let cn=(2*n+4)*(2*n+3)*(2*n+2)*(2*n+1)/24;ret+=w*cn*h;w*=y;
 }
 const n=J0+1, cn=(2*n+4)*(2*n+3)*(2*n+2)*(2*n+1)/24,
 ratio=y*(2*n+6)*(2*n+5)/((2*n+2)*(2*n+1));
 if(!(ratio<.9))throw Error('mixed tail outside positive-sector threshold');
 return (ret+3*w*cn*(moms[J0]+1e-11)/(1-ratio-1e-13))*(1+1e-11)+2e-9/ipw(L,5);
}
const grid=[];for(let i=0;i<1024;i++)grid.push(i/512);
for(let j=1;j<=5;j++)for(let i=0;i<256;i++)grid.push(2**j*(1+i/256));grid.push(64);
let active=0,mix=0, emin=ear(0),EL=ear(1),ER=ear(1.5);
if(!(EL[1]<0&&ER[0]>0))throw Error('ear bracket');
for(let i=0;i<grid.length-1;i++){
 let x=grid[i],y=grid[i+1],e=ear(x*x);
 active+=(y-x)*(e[0]>0?valA(y)[0]:valA(x)[1])*e[0];
 if(y>1){let t0=x*x,t1=y*y,ee=ear(t1);if(ee[1]>0)mix+=(y-x)*2*ipw(y,7)*ee[1]*(1+1e-12)*mixedUpper(Math.max(1,t0),t1);}
}
const prem=729/2048*(-emin[0])/4*(ratN(rayStrict)-.5*(1-(3/7)**4))+1e-10;
const high=20/4096,lower=active-mix-prem-high-1e-6;console.log({emin,EL,ER,active,mix,prem,high,lower});if(!(lower>.02))throw Error('no equality sign certificate');
