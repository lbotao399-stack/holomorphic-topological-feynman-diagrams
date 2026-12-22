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

const fine=false, N=23,X=96,BINS=512,ANG=320;
const BMAX=40,DS=512,NS=4096,guard=2e-11;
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
for(let j=0;j<=NS;j++){let p=40*j/NS,l=0,h=0;
 for(let k=0;k<DS;k++){
  let x=k/DS,y=(k+1)/DS,x2=x*x,y2=y*y;
  l+=coefL*(x2/(1+x2)**2*(1-ehi(p*x2))+(1/(1+y2)**2)*(1-ehi(p/y2)));
  h+=coefH*(y2/(1+y2)**2*(1-elo(p*y2))+(1/(1+x2)**2)*(1-(x===0?(p===0?1:0):elo(p/x2))));
 }PL.push(Math.max(0,l-1e-10));PH.push(Math.min(1,h+1e-10));
}


const t0=1/6,t1=7/20,t2=11/20,ZMAX=40,RMAX=16;
const expI=x=>[elo(Math.max(0,x[1])),ehi(Math.max(0,x[0]))];
const sqPi=[sqt(3.14159265358979)[0],sqt(3.14159265358980)[1]], PI=Iv(3.14159265358979,3.14159265358980),AB=V2(nc(227/512),PI);
const EXREL=new Map();
function erel(x){
 if(x<0||x>60)throw Error('relative exponential domain');
 if(EXREL.has(x))return EXREL.get(x);
 const y=x/128;let p=1,v=1;
 for(let j=1;j<=30;j++){p*=(-y)/j;v+=p;}
 for(let j=0;j<7;j++)v*=v;
 if(!(v>0))throw Error('positive exponential');
 const q=[v*(1-2e-11),v*(1+2e-11)];EXREL.set(x,q);return q;
}
function mu(t,n,z){
 let v=1;for(let j=1;j<=n;j++)v*=2*t*z/j;
 const [a,b]=erel((1+t*t)*z);
 return [Math.max(0,(v*a)*(1-2e-11)),(v*b)*(1+2e-11)];
}
function wideMu(t,n,a,b){
 const c=mu(t,n,a),d=mu(t,n,b),u=n/(1+t*t),mid=u>a&&u<b?mu(t,n,u)[1]:0;
 return [Math.max(0,Math.min(c[0],d[0])),Math.max(c[1],d[1],mid)];
}
function shape(a,b){
 let M0=nc(0),M1=nc(0),M2=nc(0),D10=nc(0),D12=nc(0);
 function shifted(lo,hi,n,big){
  const ex=V2(nc(hi*hi-lo*lo),Iv(a,b)),delta=[erel(Math.max(0,ex[1]))[0],erel(Math.max(0,ex[0]))[1]],ratio=rv(Iv((lo/hi)**n,(lo/hi)**n),delta);
  return V2(big,S2(nc(1),ratio));
 }
 for(let j=0;j<=N;j++){
  const mm=shapeMass[j];let l=dl[j],h=dh[j];
  for(let k=0;k<X;k++){
   const x0=(k/X)**2,x1=((k+1)/X)**2, p0=Math.max(0,Math.floor(a*x0*NS/40-1e-11)),p1=Math.min(NS,Math.ceil(b*x1*NS/40+1e-11));
   l+=mm[k][0]*PL[p0];h+=mm[k][1]*PH[p1];
  }
  const B=Iv(l-1e-10,h+1e-10);B[0]=Math.max(0,B[0]);
  const n=2*j,lo=wideMu(t0,n,a,b),mid=wideMu(t1,n,a,b),hi=wideMu(t2,n,a,b);
  const d10=shifted(t0,t2,n,hi),d12=nc(0);
  M0=A2(M0,V2(lo,B));M1=A2(M1,V2(mid,B));M2=A2(M2,V2(hi,B));D10=A2(D10,V2(d10,B));D12=A2(D12,V2(d12,B));
 }
 const rest=t=>{const n=2*N+2,v=2*t*b;return ehi((1-t)**2*a)*(em(v)*v**n/Number(fac[n])+1e-10)/(1-v/(n+1));};
 const L=rest(t0),M=rest(t1),U=rest(t2);
 return [A2(M0,Iv(0,L)),A2(M1,Iv(0,M)),A2(M2,Iv(0,U)),A2(D10,Iv(-L,U)),A2(D12,Iv(-U,M))];
}
let phi=1,fact1=1;for(let n=1;n<=24;n++){fact1*=(-1)/n;phi+=fact1/(2*n+1);}
const PHI1=Iv(phi,phi);
function active(t,r0,r1){
 const T=Iv(t,t),T2=sq(T),oneI=nc(1),Y=Iv(r0*r0,r1*r1),eps=V2(T2,Y),TY=V2(T,Y),K=A2(nc(.25),eps),ki=rv(oneI,K),base=V2(A2(oneI,T2),Y);
 const a=1-t,b=1+t,hm=V2(nc(a),expI(V2(nc(a*a),Y))),hp=V2(nc(b),expI(V2(nc(b*b),Y)));
 const PHI=Iv(sqPi[0]/2-t*ehi(1/(t*t))/2,sqPi[1]/2);
 let val=V2(nc(-1/32),S2(V2(nc(81),V2(PHI,A2(hm,hp))),V2(PHI1,S2(hm,hp))));
 function xp(s,r){if(s===0)return [0,0];if(r===0)return [.5,.5];return rv(V2(nc(s),sqt(.25+t*t*r*r)),sqt(s*s+4*t*t*r*r));}
 for(let j=0;j<ANG;j++){
   const s0=j/ANG,s1=(j+1)/ANG,sq0=s0*s0,sq1=s1*s1;
   const min=xp(s0,r1),max=xp(s1,r0),x=[Math.max(0,min[0]),Math.min(.5,max[1])];
   const ep0=t*t*r0*r0,ep1=t*t*r1*r1, rho=Iv((ep0+sq0/4)/(.25+ep0),(ep1+sq1/4)/(.25+ep1));
   const V=V2(nc(2),V2(TY,rho)),E2=expI(V2(nc(2),V)),C=V2(nc(.5),A2(oneI,E2)),S=V2(nc(.5),S2(oneI,E2)),G=A2(oneI,V2(T,V));
   for(const sign of [-1,1]){
     const th=A2(nc(.5),V2(nc(sign),x)),aa=sq(S2(oneI,th)),R=V2(rho,A2(V2(nc(1/(t*t)),sq(th)),aa));
     const X=S2(A2(base,R),nc(.5)),W=S2(V2(T,V2(X,C)),V2(G,S)),E=expI(S2(A2(base,R),V));
     const fac=V2(nc(1/(4*ANG)),V2(P2(A2(nc(.5),th),4),V2(ki,E)));
     val=A2(val,V2(fac,W));
   }
 }
 return val;
}
const rs=[0],nr=72;for(let j=0;j<=(12+4)*nr;j++)rs.push(2**(-12+j/nr));
if(rs.at(-1)!==RMAX)throw Error('radial grid');
const cells=rs.slice(1).map((b,i)=>{const a=rs[i],U=active(t0,a,b),W=active(t2,a,b);return [U,W,S2(W,U)];});
const zz=[1/65536],nz=64;for(let j=1;j<=25*nz;j++){const z=2**(-16+j/nz);if(z<ZMAX)zz.push(z);}zz.push(ZMAX);
let JZERO=nc(0),JTWO=nc(0),JD10=nc(0);
function comp(DM,Ma,Mb,Ua,Ub,UD){
 const d1=A2(V2(DM,Ub),V2(Ma,UD)),d2=A2(V2(DM,Ua),V2(Mb,UD));
 const d=[Math.max(d1[0],d2[0]),Math.min(d1[1],d2[1])];if(d[0]>d[1])throw Error('value contrast intersection');return d;
}
for(let j=1;j<zz.length;j++){
 const a=zz[j-1],b=zz[j],dz=Iv(b-a,b-a), [M0,M1,M2,D10,D12]=shape(a,b);
 let U0=AB,U2=AB,UD10=nc(0);
 for(let i=0;i<cells.length;i++){
  const r=rs[i],s=rs[i+1], [V0,V2i,VD10]=cells[i],K=V2(Iv((a/(a+s*s))**4,(b/(b+r*r))**4),Iv(s-r,s-r));
  U0=A2(U0,V2(K,V0));U2=A2(U2,V2(K,V2i));UD10=A2(UD10,V2(K,VD10));
 }
 JZERO=A2(JZERO,V2(dz,V2(M0,U0)));JTWO=A2(JTWO,V2(dz,V2(M2,U2)));
 JD10=A2(JD10,V2(dz,comp(D10,M2,M0,U2,U0,UD10)));

}
const padV=Iv(-.0002,.0002),F0=A2(JZERO,padV),F2=A2(JTWO,padV),FD20=A2(JD10,padV);
console.log({F0,F2,FD20,zb:zz.length,rb:rs.length});
if(FD20[1]<0&&F2[1]<-.219165)console.log("INTERIOR_RIGHT_MINIMUM",1.00034,6,"interior witness",20/11);
else console.log("DIRECT_CONTRAST_UNRESOLVED_OR_LEFT_GATE");
