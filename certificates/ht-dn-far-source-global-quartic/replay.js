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

const fine=false, N=18,X=96,BINS=512,ANG=128;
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

// t=1/w and z=b/t. Quotient A/t^2.
function shape(t0,t1,z0,z1){const v0=2*t0*z0,v1=2*t1*z1;if(v1>24)return [0,2];let lo=0,hi=0;
 for(let j=0;j<=N;j++){
  const n=2*j,f=Number(fac[n]),p0=em(v0)*v0**n/f,p1=em(v1)*v1**n/f;
  let a=Math.max(0,Math.min(p0,p1)-1e-10),b=Math.min(1,Math.max(p0,p1,n>v0&&n<v1?em(n)*n**n/f:0)+1e-10);
  let c0=dl[j],c1=dh[j],m=shapeMass[j];
  for(let i=0;i<X;i++){
   let X0=(i/X)**2,X1=((i+1)/X)**2;
   let q0=Math.min(NS,Math.max(0,Math.floor(z0*X0*NS/21-1e-11))),q1=Math.ceil(z1*X1*NS/21+1e-11);
   c0+=m[i][0]*PL[q0];c1+=m[i][1]*(q1>NS?1:PH[q1]);
  }
  lo+=a*c0;hi+=b*c1;
 }
 const n=2*N+2;hi+=2*(em(v1)*v1**n/Number(fac[n])+1e-10)/(1-v1/(n+1));
 return [Math.max(0,lo-1e-10),hi+1e-10];
}
function psi(c){
 // ∫_0^1 exp(-cx²)dx, with rigorous positive endpoint Riemann sums after truncating at sqrt(c)x=4.
 if(c<4){let t=1,s=1;for(let j=1;j<=40;j++){t*=(-c)/j;s+=t/(2*j+1);}return Iv(s,s);}
 const r=sqt(c),d0=Math.min(1,4/r[1]),d1=Math.min(1,4/r[0]),k=96;
 let l=0,h=0;for(let j=0;j<k;j++){l+=elo(c*(d0*(j+1)/k)**2);h+=ehi(c*(d1*j/k)**2);}
 return Iv(d0*l/k,d1*h/k+(1-d0)*ehi(16));
}
const expI=x=>[elo(Math.max(0,x[1])),ehi(Math.max(0,x[0]))];
function runBand(t0,t1,nt=192){
 const T=Iv(t0,t1),tm=S2(nc(1),T);
 const yM=256,zM=256;
 function ang(y0,y1){
  let D=ints(5,()=>nc(0)),P=ints(5,()=>nc(0)),Y=Iv(y0,y1),ep=expI(V2(V2(nc(4),T),Y));
  for(let j=0;j<nt;j++){
   let u0=j/nt,u1=(j+1)/nt,R0=u0/(1+u0*u0),R1=u1/(1+u1*u1);
   const zl=R0===0?0:R0/sqt(R0*R0+t1*t1*y1)[1];
   const zh=t0===0||y0===0?1:Math.min(1,R1/sqt(R1*R1+t0*t0*y0)[0]);
   const wt=V2(Iv(2/(1+u1*u1),2/(1+u0*u0)),Iv(zl,zh));
   const den0=R0*R0+t0*t0*y0,den1=R1*R1+t1*t1*y1;
   const q0=y0===0?0:y0/(R1*R1+t1*t1*y0),q1=den0===0?Infinity:y1/(R0*R0+t0*t0*y1);
   for(let c=0;c<2;c++){
    let x=u0*u0/(1+u0*u0),y=u1*u1/(1+u1*u1),th=c?Iv(1-y,1-x):Iv(x,y),F=A2(nc(.5),th),F3=P2(F,3),F4=P2(F,4);
    let m0=V2(T,S2(nc(1),th)),mp=A2(m0,th),mm=S2(m0,th);
    const cn=(M)=>{const q=sq(M);return [Math.max(0,q[0]*q0*(1-1e-12)-guard),Number.isFinite(q1)?q[1]*q1*(1+1e-12)+guard:Infinity];}
    const qp=cn(mp),qm=cn(mm),Gp=expI(qp),Gm=expI(qm);
    const hp=V2(mp,Iv(Number.isFinite(qp[1])?psi(qp[1])[0]:0,psi(qp[0])[1])),hm=V2(mm,Iv(Number.isFinite(qm[1])?psi(qm[1])[0]:0,psi(qm[0])[1]));


    const delta=S2(th,nc(.5));
    for(let k=0;k<5;k++){
     D[k]=A2(D[k],V2(wt,V2(V2(nc(Number(choose(4,k))),P2(delta,k)),Gp)));
     if(k)P[k]=A2(P[k],V2(wt,V2(nc(-2*Number(choose(3,k-1))),V2(P2(delta,k-1),hp))));
    }
   }
  }
  const damp=expI(V2(sq(tm),Y));return [D,P].map(row=>row.map(x=>V2(damp,V2(nc(1/nt),x))));
 }
 const yg=[0];for(let j=0;j<=24*24;j++)yg.push(2**(-16+j/24));if(yg.at(-1)!==yM)throw Error('yg');
 const ear=[];for(let j=0;j+1<yg.length;j++)ear.push(ang(yg[j],yg[j+1]));
 let ax=ints(5,()=>nc(0));
 const zg=yg;
 for(let j=0;j+1<zg.length;j++){
  let z0=zg[j],z1=zg[j+1];if(z0===0)continue;
  let U=ints(5,()=>nc(0));
  for(let i=0;i<ear.length;i++){
   let y0=yg[i],y1=yg[i+1];
   const D=ear[i][0],P=ear[i][1];
   function F(v,k){let a=Iv(v/(v+y0),v/(v+y0)),b=Iv(v/(v+y1),v/(v+y1));let x=S2(P2(a,k),P2(b,k));x[0]=Math.max(0,x[0]);return x;}
   const d0=V2(Iv(z0/(4*z1),z0/(4*z1)),F(z0,4))[0],d1=V2(Iv(z1/(4*z0),z1/(4*z0)),F(z1,4))[1];
   const p0=V2(Iv(z0/3,z0/3),F(z0,3))[0],p1=V2(Iv(z1/3,z1/3),F(z1,3))[1];
   for(let k=0;k<5;k++)U[k]=A2(U[k],A2(V2([Math.max(0,d0),d1],D[k]),V2([Math.max(0,p0),p1],P[k])));
  }
  const wt=V2(expI(V2(sq(tm),Iv(z0,z1))),V2(shape(t0,t1,z0,z1),Iv(z1-z0,z1-z0)));wt[0]=Math.max(0,wt[0]);
  for(let k=0;k<5;k++)ax[k]=A2(ax[k],V2(U[k],wt));
 }


 const ans=ax.map(x=>A2(x,Iv(-.001,.001)));console.log({ans});
 function ev(x,d){let b=Iv(x,x),s=nc(0);for(let k=4;k>=d;k--)s=A2(V2(s,b),V2(nc(d?k:1),ans[k]));return s;}

 const coarse=[[.194,.245],[-.410,-.338],[.002,.045],[-.104,-.083],[-.0041,-.0003]];
 for(let k=0;k<5;k++)if(!(ans[k][0]>coarse[k][0]&&ans[k][1]<coarse[k][1]))throw Error('quartic coefficient enclosure');
 const L=ev(.44,0),R=ev(.71,0);console.log({L,R});if(!(L[0]>.004&&R[1]<-.002))throw Error('far source root bracket');

}
runBand(0,0);
