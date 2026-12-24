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

const z=Q(0),one=Q(1),S0=Q(1,4),J0=22,K0=120;
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k]){cCache[k]=ints(k+4,i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}

const X=Number(process.argv[2]||384), K=Number(process.argv[3]||1600);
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
for(let m=1;m<=2*J0+1;m++){let d=poly[m],e=[];for(let i=0;i<=d.length;i++)e.push((d[i]||0)*(1+i/(2*m))+(d[i-1]||0)*(m+i-2)/(2*m));poly.push(e);}
function fL(r,m){
 let b=poly[m],n=0;for(let i=b.length-1;i>=0;i--)n=n*r+b[i];let d=1;for(let i=0;i<=m;i++)d*=1+r;return n/d;
}
function node(w){
 const q=ratN(w),q2=1+q*q, root=Math.sqrt(q2), lo=root-2e-15, hi=root+2e-15;if(!((lo*lo)<q2-2e-15 && (hi*hi)>q2+2e-15))throw Error('sqrt validation'); const r=q/root;
 const rs=ints(X+1,j=>r*j/X), C=ints(X+1,j=>{let x=rs[j];return 2*log1p(x)-2/(1+x)});
 const V=ints(2*J0+2,m=>m===0?null:rs.map(x=>fL(x,m)));
 function avg(v,n,flip){let a=0,b=0;for(let i=0;i<X;i++){let l=v[i+(flip?0:1)]-G0,h=v[i+(flip?1:0)]+G0,ww=mass[n][i];a+=l>=0?l*ww[0]:l*ww[1];b+=h>=0?h*ww[1]:h*ww[0];}return [a-2e-11,b+2e-11];}
 const E=ints(J0+1,n=>n===0?[avg(V[1],0,false),avg(C,0,true)]:[avg(V[2*n],n,false),avg(V[2*n+1],n,false)]);
 return E;
}
function powerUp(y,j){let v=1;for(let i=0;i<j;i++)v*=y;return v+2e-13*Math.max(1,v)}
function lower(i,E,F){
 let w=guard(i/K,(i+1)/K), sw0=i/K, sw1=(i+1)/K,
 q0=Math.min(sw0,1/sw0,sw1,1/sw1),q1=sw0<=1&&sw1>=1?1:Math.max(Math.min(sw0,1/sw0),Math.min(sw1,1/sw1)),q=guard(q0,q1),q2=mI(q,q);
 let lam=aI(w,divI([1,1],w)), k=sI(divI([2,2],w),mI([2/3,2/3],w)), eta=divI(k,lam);
 let ry=guard(4*q0*q0/(1+q0*q0)**2,4*q1*q1/(1+q1*q1)**2);ry[0]=Math.max(0,ry[0]);
 let B=sI(sI(sI(aI([2,2],guard(log1p(q2[0]),log1p(q2[1]))),mI([.4,.4],q2)),mI([.05,.05],mI(q2,q2))),mI(k,mI(q,aI([1,1],mI([.2,.2],q2)))));
 B=aI(B,[E[0][1][0],F[0][1][1]]);B=aI(B,mI(eta,[F[0][0][0],E[0][0][1]]));
 let Y=[1,1];for(let n=1;n<=J0;n++){Y=mI(Y,ry);let U=[F[n][0][0],E[n][0][1]],V=[F[n][1][0],E[n][1][1]]; B=aI(B,mI(Y,sI(mI(eta,V),mI([1/(2*n),1/(2*n)],U))));}
 const y=Math.min(1,ry[1]), n=J0, kp=Math.max(0,k[1]),kn=Math.max(0,-k[0]);
 let t=(Math.min(.38*kp,kp*powerUp(y,Math.floor((n+1)/2)))+(kn/lam[0]+1/(2*n+2))*powerUp(y,n+1))*tailM;
 if(y<(n+1)/(n+2)-1e-12){
   let T=(moms[n]+1e-11)*powerUp(y,n+1)*((1/(2*n+2)+kn/lam[0])/(1-y)+.5*kp*(2*n+3+2*y/(1-y)));
   t=Math.min(t,T);
 }
 return B[0]-t-1e-9;
}
let E=node(Q(start,K)), mn=Infinity, iMn=-1,fail=[],out=[];
for(let i=start;i<end;i++){let F=node(Q(i+1,K)),z=lower(i,E,F);E=F;if(z<mn){mn=z;iMn=i};if(z<=0)fail.push(i/K);if(i%20===0)out.push([i/K,z]);}
console.log('minimum',mn,'at',iMn/K,'failed',fail.length,'panels',end-start);if(!(mn>.006)||fail.length)throw Error('strict continuous middle margin not certified');
