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


const z=Q(0),one=Q(1),S0=Q(1,4),J0=22,K0=120;
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k]){cCache[k]=ints(k+4,i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}


const mode=process.argv[2]||'eqlo';
if(!['eqlo','eqhi'].includes(mode))throw Error('mode: eqlo, eqhi, finite');
const fine=mode==='finite', N=22,X=fine?256:144,BINS=fine?1152:480,ANG=fine?512:192;
const BMAX=14,DS=fine?1152:576,NS=fine?8192:4096,LMAX=64,guard=2e-11;
// exp(-x) with alternating Taylor after range reduction; allowance covers arithmetic and tail.
function em(x){if(x>=48)return 0;if(x<=0)return 1;let y=x/64,s=1,a=1;for(let i=1;i<=20;i++){a*=(-y)/i;s+=a}for(let i=0;i<6;i++)s*=s;return s;}
const elo=x=>Math.max(0,em(x)-2e-12), ehi=x=>Math.min(1,em(x)+2e-12);
const Iv=(x,y)=>[x-guard,y+guard],A2=(a,b)=>Iv(a[0]+b[0],a[1]+b[1]),V2=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return Iv(Math.min(...v),Math.max(...v))};
const S2=(a,b)=>Iv(a[0]-b[1],a[1]-b[0]),nc=x=>[x,x],sq=a=>a[0]>=0?Iv(a[0]**2,a[1]**2):a[1]<=0?Iv(a[1]**2,a[0]**2):[0,Math.max(a[0]**2,a[1]**2)+guard];
const P2=(a,n)=>{let r=nc(1);for(let i=0;i<n;i++)r=V2(r,a);return r;};
const sqt=(x)=>{let y=Math.sqrt(Math.max(0,x)),l=Math.max(0,y-2e-12),h=y+2e-12;if(l*l>x+1e-24||h*h<x)throw Error('sqrt rounding');return [l,h];};
const rv=(a,b)=>V2(a,Iv(1/b[1],1/b[0]));
const BIN_SCALE=10n**20n,cv=Array.from({length:N+1},(_,n)=>cov(n));
const shapeMass=[],dl=[],dh=[],aa=[],bb=[];
for(let n=0;n<=N;n++){
 let d=cv[n],k=d.length-1;
 let b=ints(k+1,i=>ints(i+1,j=>mul(d[j],Q(choose(i,j),choose(k,j)))).reduce(add,z));
 if(b.some(x=>x[0]<0n))throw Error('cov density negativity');
 let r=[z,...d.map((x,i)=>rat(x,Q(i+1)))],C=1n;for(const x of r)C=C/gcd(C,x[1])*x[1];
 const co=r.map(x=>x[0]*(C/x[1])),M=co.length-1,XB=BigInt(X*X),PW=ints(M+1,k=>XB**BigInt(k)),den=C*PW[M];
 const s=ints(X+1,i=>{let v=0n,j=BigInt(i*i);for(let k=M;k>=0;k--)v=v*j+co[k]*PW[M-k];return v});
 let mm=ints(X,j=>s[j+1]-s[j]);if(mm.some(a=>a<0n))throw Error('pin bin');
 shapeMass.push(mm.map(a=>{let h=Number(a*BIN_SCALE/den)/1e20;return [Math.max(0,h-1e-13),h+1e-13]}));
 let cM=Q(s[X],den),cA=ints(2*n+1,j=>{let [v]=B(3+2*j,7),[q]=B(3,7);return mul(Q(choose(2*n,j)*(-2n)**BigInt(j)),rat(v,q));}).reduce(add,z);
 const dd=sub(cA,cM);if(dd[0]<0n)throw Error('shape ordering');
 const f=Number(dd[0]*BIN_SCALE/dd[1])/1e20;
 dl.push(Math.max(0,f-1e-13));dh.push(f+1e-13);
}
// Positive T=tan^2(phi) Laplace bins, both rational halves. pi bounds 3.14159265358979..4.
let PL=[],PH=[],coefL=4/3.14159265358980/DS,coefH=4/3.14159265358979/DS;
for(let j=0;j<=NS;j++){let p=21*j/NS,l=0,h=0;
 for(let k=0;k<DS;k++){
  let x=k/DS,y=(k+1)/DS,x2=x*x,y2=y*y;
  l+=coefL*(x2/(1+x2)**2*(1-ehi(p*x2))+(1/(1+y2)**2)*(1-ehi(p/y2)));
  h+=coefH*(y2/(1+y2)**2*(1-elo(p*y2))+(1/(1+x2)**2)*(1-(x===0?(p===0?1:0):elo(p/x2))));
 }PL.push(Math.max(0,l-1e-10));PH.push(Math.min(1,h+1e-10));
}
function bBounds(w,b0,b1){const v0=2*b0,v1=2*b1;let l=0,h=0;
 for(let j=0;j<=N;j++){
  let n=2*j,f=Number(fac[n]);
  let p0=em(v0)*v0**n/f,p1=em(v1)*v1**n/f;
  let a=Math.max(0,Math.min(p0,p1)-1e-10),b=Math.min(1,Math.max(p0,p1,n>v0&&n<v1?em(n)*n**n/f:0)+1e-10);
  let c0=dl[j],c1=dh[j],m=shapeMass[j];
  for(let i=0;i<X;i++){
   let X0=(i/X)**2,X1=((i+1)/X)**2;
   let q0=Math.max(0,Math.floor(w*b0*X0*NS/21-1e-11)),q1=Math.min(NS,Math.ceil(w*b1*X1*NS/21+1e-11));
   c0+=m[i][0]*PL[q0];c1+=m[i][1]*PH[q1];
  }
  l+=a*c0;h+=b*c1;
 }
 const n=2*N+2;
 // Poisson term e^-v v^n/n! increases up to v=n, v1<=28; geometric tail ratios <=v1/(n+1).
 h+=2*(em(v1)*v1**n/Number(fac[n])+1e-10)/(1-v1/(n+1));
 return [Math.max(0,l-1e-10),h+1e-10];
}
function psi(c){let t=1,s=1;for(let j=1;j<=40;j++){t*=(-c)/j;s+=t/(2*j+1);}return s;}
function angular(w,a,L0,L1,prim){
 let sum=nc(0),L=[L0,L1];
 for(let j=0;j<ANG;j++){const t0=j/ANG,t1=(j+1)/ANG;const r0=t0/(1+t0*t0),r1=t1/(1+t1*t1);
  const z0=r0===0?0:r0/sqt(r0*r0+L1)[1],z1=(L0===0)?1:Math.min(1,r1/sqt(r1*r1+L0)[0]);
  const z=[z0,z1], weight=V2(Iv(2/(1+t1*t1),2/(1+t0*t0)),z),q=[Math.max(0,1-z1*z1-guard),Math.min(1,1-z0*z0+guard)];
  for(let k=0;k<2;k++){
   let lo=t0*t0/(1+t0*t0),hi=t1*t1/(1+t1*t1),th=k?Iv(1-hi,1-lo):Iv(lo,hi);
   let F=A2(nc(1),V2(a,S2(nc(.5),th))),mu=A2(nc(1),V2(nc(w-1),th)),mv=S2(nc(1),V2(nc(w+1),th));
   const qp=V2(q,sq(mu)),qm=V2(q,sq(mv));
   const df=[elo(4*w*L1),ehi(4*w*L0)];
   let pair=nc(0);
   if(!prim){
    const ep=[elo(qp[1]),ehi(qp[0])], en=V2(df,[elo(qm[1]),ehi(qm[0])]);
    pair=V2(P2(F,4),V2(nc(.5),A2(ep,en)));
   }else{
    const ep=V2(mu,Iv(psi(Math.max(0,qp[1])),psi(Math.max(0,qp[0])))),en=V2(mv,Iv(psi(Math.max(0,qm[1])),psi(Math.max(0,qm[0]))));
    pair=V2(V2(a,P2(F,3)),A2(V2(nc(1-w),ep),V2(nc(1+w),V2(df,en))));
   }
   sum=A2(sum,V2(weight,pair));
  }
 }
 return V2(nc(1/ANG),sum);
}
const Lg=[0], nf=fine?36:12,ml=fine?12:3;for(let j=0;j<=16*nf;j++)Lg.push(2**(-12+j/nf));
if(Lg[Lg.length-1]!==16)throw Error('grid');for(let j=1;j<=48*ml;j++)Lg.push(16+j/ml);
function earRunner(w,a){
 let al=(1-w)**2, d=[],p=[];
 for(let k=0;k<Lg.length-1;k++){let u=Lg[k],v=Lg[k+1];let g=[elo(al*v),ehi(al*u)];
   d.push(V2(g,angular(w,a,u,v,false)));p.push(V2(g,angular(w,a,u,v,true)));p[k][0]=Math.max(0,p[k][0]);
 }
 const Ptail=(w===1?0:16*ehi(al*LMAX)/(al*Math.sqrt(LMAX)))+32*ehi((4*w+al)*LMAX)/((4*w+al)*Math.sqrt(LMAX));
 function ear(v){
  if(v===0){let z=angular(w,a,0,0,false);return V2(nc(1/4),z);}
  let d0=0,d1=0,p0=0,p1=0;
  for(let k=0;k<d.length;k++){
   let x=1+Lg[k]/v,y=1+Lg[k+1]/v;
   let D=(1/x**4-1/y**4)/4,P=v*(1/x**3-1/y**3)/3;
   d0+=D*d[k][0];d1+=D*d[k][1];p0+=P*p[k][0];p1+=P*p[k][1];
  }
  d1+=6*ehi(al*LMAX)/(4*Math.sqrt(LMAX)*(1+LMAX/v)**4);
  p1+=Ptail/(1+LMAX/v)**4;
  return Iv(d0-p1-1e-8,d1-p0+1e-8);
 }
 let Pinf=Ptail;for(let i=0;i<p.length;i++)Pinf+=(Lg[i+1]-Lg[i])*p[i][1];
 return [ear,Pinf];
}

const S=Array.from({length:BINS},(_,i)=>bBounds(1,i*BMAX/BINS,(i+1)*BMAX/BINS));
const mp=(x,y,e)=>(x**(1-e)-y**(1-e))/(e-1),edge=[14,20,30,45,70,110,180,300,500,900,1600];
const weights=edge.slice(0,-1).map((x,i)=>{let y=edge[i+1];
 return [Math.max(0,.451*mp(x,y,1.5)-.425*mp(x,y,2.5)-.56*mp(x,y,2)-1.17*mp(x,y,2.5)-1e-10),
  .452*mp(x,y,1.5)+.107*mp(x,y,3.5)+.28*mp(x,y,2)+.585*mp(x,y,2.5)+1e-10];});
function verify(b){
 const [E,Pinf]=earRunner(1,Iv(-b,-b)), ends=Array.from({length:BINS+1},(_,i)=>E(i*BMAX/BINS));
 let T=nc(0),tail=nc(0);
 for(let i=0;i<BINS;i++)T=A2(T,V2([ends[i+1][0],ends[i][1]],S[i]));
 T=V2(T,nc(BMAX/BINS));
 const ee=edge.map(E);
 for(let i=0;i<weights.length;i++)tail=A2(tail,V2(weights[i],[ee[i+1][0],ee[i][1]]));
 const e=1600,R=.904/Math.sqrt(e)+.043/e**2.5+.28/e+.39/e**1.5+1e-10;
 return {b,lo:T[0]+tail[0]-Pinf*R-1e-8,hi:T[1]+tail[1]+Math.max(0,ee.at(-1)[1])*R+1e-8};
}
let lo=verify(.645),hi=verify(.925);
console.log({lo,hi});
if(!(lo.lo>0&&hi.hi<0))throw Error('no strict equality source bracket');
