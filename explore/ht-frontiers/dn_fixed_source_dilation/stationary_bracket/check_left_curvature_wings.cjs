// Exact correlated shape masses and outward-padded directed fixed-b/L derivative quadrature.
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


const mode=process.argv[2]||'eqnear';

const fine=false, N=18,X=96,BINS=512,ANG=224;
const BMAX=12,DS=384,NS=2048,guard=2e-11;
// exp(-x) with alternating Taylor after range reduction; allowance covers arithmetic and tail.
function em(x){if(x>=48)return 0;if(x<=0)return 1;let y=x/64,s=1,a=1;for(let i=1;i<=20;i++){a*=(-y)/i;s+=a}for(let i=0;i<6;i++)s*=s;return s;}
const elo=x=>Math.max(0,em(x)-1e-11), ehi=x=>Math.min(1,em(x)+1e-11);
const Iv=(x,y)=>{let pad=guard*(1+Math.max(Math.abs(x),Math.abs(y)));return [x-pad,y+pad]},A2=(a,b)=>Iv(a[0]+b[0],a[1]+b[1]),V2=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return Iv(Math.min(...v),Math.max(...v))};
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
// Actual physical Q_j derivative-pin thin p-cell table. Each scalar score is x exp(-x).
const GL=[],GH=[],HL=[],HH=[];
function glpt(x){return Number.isFinite(x)&&x<48?Math.max(0,x*elo(x)-2e-11):0;}
function ghpt(x){return Number.isFinite(x)&&x<48?Math.min(.368,x*ehi(x)+2e-11):1e-18;}
function scoreBound(x,y){
 x=Math.max(0,x-2e-11*(1+x)); y=Number.isFinite(y)?y+2e-11*(1+y):y;
 return [Math.min(glpt(x),glpt(y)),x<=1&&y>=1?.368:Math.max(ghpt(x),ghpt(y))];
}
function hLow(x){return Number.isFinite(x)&&x<48?Math.max(0,x*x*elo(x)-2e-11):0;}
function hHigh(x){return Number.isFinite(x)&&x<48?Math.min(.542,x*x*ehi(x)+2e-11):1e-17;}
function secondScore(x,y){x=Math.max(0,x-2e-11*(1+x));y=Number.isFinite(y)?y+2e-11*(1+y):y;return [Math.min(hLow(x),hLow(y)),x<=2&&y>=2?.542:Math.max(hHigh(x),hHigh(y))];}
for(let j=0;j<NS;j++){
 const p=21*j/NS,P=21*(j+1)/NS;let l=0,h=0,sl=0,sh=0;
 for(let k=0;k<DS;k++){
  const x=k/DS,y=(k+1)/DS,x2=x*x,y2=y*y;
  const L=scoreBound(p*x2,P*y2),R=scoreBound(p/y2,x===0?Infinity:P/x2),V=secondScore(p*x2,P*y2),U=secondScore(p/y2,x===0?Infinity:P/x2);
  l+=coefL*(x2/(1+x2)**2*L[0]+R[0]/(1+y2)**2);
  h+=coefH*(y2/(1+y2)**2*L[1]+R[1]/(1+x2)**2);
  sl+=coefL*(x2/(1+x2)**2*V[0]+U[0]/(1+y2)**2);
  sh+=coefH*(y2/(1+y2)**2*V[1]+U[1]/(1+x2)**2);
 }
 GL.push(Math.max(0,l-1e-10));GH.push(Math.min(.368,h+1e-10));HL.push(Math.max(0,sl-1e-10));HH.push(Math.min(.542,sh+1e-10));
}
function scoreRange(q0,q1){
 let lo=.368,hi=0,sl=.542,sh=0;for(let k=q0;k<=Math.max(q0,q1-1);k++){lo=Math.min(lo,GL[k]);hi=Math.max(hi,GH[k]);sl=Math.min(sl,HL[k]);sh=Math.max(sh,HH[k]);}
 return [lo,hi,sl,sh];
}
function bBounds(w,wHi,b0,b1){const v0=2*b0,v1=2*b1;let l=0,h=0,gl=0,gh=0,hl=0,hh=0;
 for(let j=0;j<=N;j++){
  let n=2*j,f=Number(fac[n]);
  let p0=em(v0)*v0**n/f,p1=em(v1)*v1**n/f;
  let a=Math.max(0,Math.min(p0,p1)-1e-10),b=Math.min(1,Math.max(p0,p1,n>v0&&n<v1?em(n)*n**n/f:0)+1e-10);
  let c0=dl[j],c1=dh[j],qL=0,qH=0,sL=0,sH=0,m=shapeMass[j];
  for(let i=0;i<X;i++){
   let X0=(i/X)**2,X1=((i+1)/X)**2;
   let q0=Math.max(0,Math.floor(w*b0*X0*NS/21-1e-11)),q1=Math.min(NS,Math.ceil(wHi*b1*X1*NS/21+1e-11));
   c0+=m[i][0]*PL[q0];c1+=m[i][1]*PH[q1];
   const [gl0,gh0,sl0,sh0]=scoreRange(q0,q1);qL+=m[i][0]*gl0;qH+=m[i][1]*gh0;sL+=m[i][0]*sl0;sH+=m[i][1]*sh0;
  }
  l+=a*c0;h+=b*c1;gl+=a*qL;gh+=b*qH;hl+=a*sL;hh+=b*sH;
 }
 const n=2*N+2;
 // Poisson term e^-v v^n/n! increases up to v=n, v1<=28; geometric tail ratios <=v1/(n+1).
 const t=(em(v1)*v1**n/Number(fac[n])+1e-10)/(1-v1/(n+1));h+=2*t;gh+=.368*t;hh+=.542*t;
 return [Math.max(0,l-1e-10),h+1e-10,Math.max(0,gl-1e-10),gh+1e-10,Math.max(0,hl-1e-10),hh+1e-10];
}
function psi(c){let t=1,s=1;for(let j=1;j<=40;j++){t*=(-c)/j;s+=t/(2*j+1);}return s;}

function runBand(W0,W1,required){
const LMAX=4096,BZ=LMAX;
if(W0<.6925||W1>.8125||LMAX*(1-W1-2e-12)**2<140)throw Error('band/tail cutoff domain');
const W=Iv(W0,W1),s0=1-W1,s1=1-W0,SS=Iv(s0,s1),wInv=Iv(1/W1,1/W0),alpha=Iv(s0*s0/W1,s1*s1/W0),mAP=Iv(W1**-2-1,W0**-2-1);
const expI=x=>[elo(Math.max(0,x[1])),ehi(Math.max(0,x[0]))];
const E4=(a,b)=>V2(Iv(-4*b,-4*a),nc(1)); 
function ang(L0,L1){
 let D=nc(0),P=nc(0),Dd=nc(0),Pd=nc(0),Ddd=nc(0),Pdd=nc(0),L=Iv(L0,L1),epL=expI(V2(V2(nc(4),W),L));
 for(let j=0;j<ANG;j++){
  const t0=j/ANG,t1=(j+1)/ANG, r0=t0/(1+t0*t0),r1=t1/(1+t1*t1);
  const z0=r0===0?0:r0/sqt(r0*r0+L1)[1],z1=L0===0?1:Math.min(1,r1/sqt(r1*r1+L0)[0]);
  const z0i=Iv(z0,z1), weight=V2(Iv(2/(1+t1*t1),2/(1+t0*t0)),z0i),q=[Math.max(0,1-z1*z1-guard),Math.min(1,1-z0*z0+guard)];
  for(let c=0;c<2;c++){
   let x=t0*t0/(1+t0*t0),y=t1*t1/(1+t1*t1),th=c?Iv(1-y,1-x):Iv(x,y),F=A2(nc(.5),th),F3=P2(F,3),F4=P2(F,4);
   let mu=S2(nc(1),V2(SS,th)),mv=S2(nc(1),V2(A2(nc(1),W),th)),qp=V2(q,sq(mu)),qm=V2(q,sq(mv));
   const Gp=expI(qp),Gm=expI(qm),Gme=V2(Gm,epL);
   const hp=V2(mu,Iv(psi(Math.max(0,qp[1])),psi(Math.max(0,qp[0])))),hm=V2(mv,Iv(psi(Math.max(0,qm[1])),psi(Math.max(0,qm[0]))));
   const dp=V2(nc(-2),V2(q,V2(mu,th))),dm=A2(V2(nc(2),V2(q,V2(mv,th))),E4(L0,L1));
   D=A2(D,V2(weight,V2(V2(nc(.5),F4),A2(Gp,Gme))));
   Dd=A2(Dd,V2(weight,V2(V2(nc(.5),F4),A2(V2(Gp,dp),V2(Gme,dm)))));
   P=A2(P,V2(weight,V2(V2(nc(-1),F3),A2(V2(SS,hp),V2(A2(nc(1),W),V2(epL,hm))))));
   const pd=S2(V2(SS,V2(th,Gp)),hp),md=A2(hm,V2(A2(nc(1),W),S2(V2(E4(L0,L1),hm),V2(th,Gm))));
   Pd=A2(Pd,V2(weight,V2(V2(nc(-1),F3),A2(pd,V2(epL,md)))));
   const th2=sq(th), l4=E4(L0,L1), muD=V2(dp,Gp), mvD=V2(V2(nc(2),V2(q,V2(mv,th))),Gm);
   const g2=(m,GG)=>V2(GG,V2(th2,S2(V2(nc(4),V2(sq(q),sq(m))),V2(nc(2),q))));
   const GP2=g2(mu,Gp),GM2=g2(mv,Gm);
   Ddd=A2(Ddd,V2(weight,V2(V2(nc(.5),F4),A2(GP2,V2(epL,A2(GM2,A2(V2(V2(nc(2),l4),mvD),V2(sq(l4),Gm))))))));
   const hpD=V2(th,Gp),hmD=V2(nc(-1),V2(th,Gm));
   const hp2=V2(nc(-2),V2(q,V2(mu,V2(th2,Gp)))),hm2=V2(nc(-2),V2(q,V2(mv,V2(th2,Gm))));
   const plus2=S2(V2(SS,hp2),V2(nc(2),hpD)),W1i=A2(nc(1),W);
   const m0=V2(W1i,hm),m1=A2(hm,V2(W1i,hmD)),m2=A2(V2(nc(2),hmD),V2(W1i,hm2));
   const minus2=V2(epL,A2(m2,A2(V2(V2(nc(2),l4),m1),V2(sq(l4),m0))));
   Pdd=A2(Pdd,V2(weight,V2(V2(nc(-1),F3),A2(plus2,minus2))));
  }
 }
 const damp=expI(V2(sq(SS),L));
 return [D,P,Dd,Pd,Ddd,Pdd].map(v=>V2(damp,V2(nc(1/ANG),v)));
}
const Lg=[0],Nf=44;for(let j=0;j<=(16+Math.round(Math.log2(LMAX)))*Nf;j++)Lg.push(2**(-16+j/Nf));
if(Lg[Lg.length-1]!==LMAX)throw Error("radial cutoff");
const ear=[];
for(let i=0;i+1<Lg.length;i++)ear.push(ang(Lg[i],Lg[i+1]));
function scaledSlopeEar(x,y,eps,eps2){
 let v0=x/W1,v1=y/W0,Q=nc(0),curv=nc(0);
 const tau=V2(S2(wInv,W),Iv(x,y)),C=A2(A2(nc(1),eps),tau);
 const H0=A2(S2(sq(tau),V2(nc(2),V2(W,Iv(x,y)))),A2(V2(A2(nc(2),V2(nc(2),tau)),eps),eps2));
 const H1=A2(nc(2),V2(nc(2),A2(tau,eps))),W2=sq(W);
 for(let i=0;i<ear.length;i++){
  const l=Lg[i],h=Lg[i+1], [D,P,Dd,Pd,Ddd,Pdd]=ear[i];
  function F(v,k){
    let a=Iv(v/(v+l),v/(v+l)),b=Iv(v/(v+h),v/(v+h));
    let x=S2(P2(a,k),P2(b,k));x[0]=Math.max(0,x[0]);return x;
  }
  const D0=V2(Iv(v0/(4*v1),v0/(4*v1)),F(v0,4)),D1=V2(Iv(v1/(4*v0),v1/(4*v0)),F(v1,4));
  const P0=V2(Iv(v0/3,v0/3),F(v0,3)),P1=V2(Iv(v1/3,v1/3),F(v1,3));
  const kd=[Math.max(0,D0[0]),D1[1]],kp=[Math.max(0,P0[0]),P1[1]];
  const g=Iv(v0/(v0+h),v1/(v1+l));
  const rl=V2(nc(2),V2(W,V2(SS,Iv(l,h))));
  function active(m,X,X1,X2){
   const k=A2(rl,A2(nc(-4),V2(nc(m),g)));
   const k1=A2(V2(nc(-m),V2(g,S2(nc(1),g))),V2(nc(2),V2(W,V2(S2(nc(1),V2(nc(2),W)),Iv(l,h)))));
   const q=A2(V2(W,X1),V2(X,A2(C,k)));
   const c0=A2(H0,A2(V2(S2(H1,nc(1)),k),A2(sq(k),k1)));
   const c1=V2(W,A2(H1,V2(nc(2),k)));
   return [q,A2(V2(c0,X),A2(V2(c1,X1),V2(W2,X2)))];
  }
  const [qd,hd]=active(5,D,Dd,Ddd),[qp,hp]=active(4,P,Pd,Pdd);
  Q=A2(Q,S2(V2(kd,qd),V2(kp,qp)));
  curv=A2(curv,S2(V2(kd,hd),V2(kp,hp)));
 }
 return [Q,curv];
}
function weightbox(x,y){
 if(y<=BMAX){
  const [l,h,gl,gh,hl,hh]=bBounds(W0,W1,x,y);
  const e=Iv(gl/h,l>0?gh/l:.5),f=Iv(l>0?-hh/l:-1,-hl/h);return {mass:Iv(l*(y-x),h*(y-x)),eps:[Math.max(0,e[0]),Math.min(.5,e[1])],eps2:[Math.max(-1,f[0]),Math.min(0,f[1])]};
 }

 function invp(t,k){
   const x=Iv(t,t), r=sqt(t);
   if(k===1.5)return rv(nc(1),r);
   if(k===2)return rv(nc(1),x);
   if(k===2.25)return rv(nc(1),V2(x,[sqt(r[0])[0],sqt(r[1])[1]]));
   if(k===2.5)return rv(nc(1),V2(x,r));
   if(k===3.5)return rv(nc(1),V2(V2(x,x),r));
   throw Error("tail exponent");
 }
 const mp=k=>V2(Iv(1/(k-1),1/(k-1)),S2(invp(x,k),invp(y,k)));
 const pr=(k,c)=>V2(Iv(c,c),mp(k));
 const low=Math.max(0,S2(S2(pr(1.5,.451),pr(2,.56)),pr(2.5,1.595))[0]);
 const high=A2(A2(pr(1.5,.452),pr(3.5,.107)),A2(pr(2,.28),pr(2.5,.585)))[1];
 const r=rv(nc(1),sqt(x)), p=rv(nc(1),Iv(x,x));
 const lowp=S2(S2(nc(.451),V2(nc(.56),r)),V2(nc(1.595),p));
 const num=V2(nc(.368),A2(V2(nc(.56),r),V2(nc(1.17),p)));
 const eps=lowp[0]>0?rv(num,lowp):Iv(0,.5);
 const hnum=V2(nc(.542),A2(V2(nc(.56),r),V2(nc(1.17),p))),hcap=lowp[0]>0?rv(hnum,lowp)[1]:1;
 return {mass:Iv(low,high),eps:[0,Math.min(.5,eps[1])],eps2:[-Math.min(1,hcap),0]};
}
const bf=[1/1024];for(let j=1;j<=36*14;j++){let b=2**(-10+j/36);if(b<BMAX)bf.push(b)}
bf.push(BMAX);
for(let v=BMAX*2**(1/36);v<BZ;v*=2**(1/36))bf.push(v);bf.push(BZ);
let score=nc(0),H=nc(0);
for(let j=0;j+1<bf.length;j++){
 const x=bf[j],y=bf[j+1],{mass,eps,eps2}=weightbox(x,y),[q,h]=scaledSlopeEar(x,y,eps,eps2),scaled=V2(wInv,expI(V2(alpha,Iv(x,y)))),M=V2(scaled,mass);
 if(!(eps[0]<=eps[1]&&eps2[0]<=eps2[1]))throw Error('physical pin scores crossed');
 M[0]=Math.max(0,M[0]);score=A2(score,V2(q,M));H=A2(H,V2(h,M));
}
const Q=A2(score,Iv(-.0011,.0011)),F2=A2(H,Iv(-.0064,.0064));
console.log({W0,W1,Q,F2,bins:bf.length});
if(required==='curv'&&!(F2[1]<0)||required==='left'&&!(Q[0]>0)||required==='right'&&!(Q[1]<0)){console.log('UNRESOLVED_GATE',required);throw Error('first strict gate unresolved');}
}
const left=[293,289,285,281,277];
if(left[0]!==293||left[4]!==277||left.some((v,i)=>i&&v!==left[i-1]-4))throw Error('fixed descending width edges');
runBand(321/400,325/400,'curv');
console.log('STRICT_RIGHT_WING_CURVATURE',321,325,400);
for(let i=0;i+1<left.length;i++){
 runBand(left[i+1]/400,left[i]/400,'curv');
 console.log('STRICT_CONNECTED_LEFT_WING_CURVATURE',left[i+1],left[0],400);
}
console.log('BOTH_WINGS_COMPLETE');

