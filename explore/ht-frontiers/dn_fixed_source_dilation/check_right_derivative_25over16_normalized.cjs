'use strict';
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("bank");
const MODE=process.argv[4]||"pilot";if(!["pilot","full"].includes(MODE))throw Error("mode");
const start=Date.now(),SCALAR=require(process.argv[3])();
const SOURCE=((BANK,SCALAR)=>{
const S=1n<<128n,EXP=1n<<384n,Shift=EXP/S,NB=96,DEN=BigInt(NB),NOW=Date.now();
const floor=(p,q)=>p>=0n?p/q:-((-p+q-1n)/q),ceil=(p,q)=>-floor(-p,q);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[1],a[1]-b[0]];
const scale=(a,m)=>m>=0n?[m*a[0],m*a[1]]:[m*a[1],m*a[0]];
const ir=(p,q,Z=S)=>[floor(p*Z,q),ceil(p*Z,q)];
const divide=(a,p)=>[floor(a[0],p),ceil(a[1],p)];
const check=(x,y)=>{if(x[0]>y||x[1]<y)throw Error("independent exact moment miss");};
const C=[];for(let n=0;n<=212;n++)C.push(Array.from({length:n+1},(_,k)=>k===0||k===n?1n:C[n-1][k-1]+C[n-1][k]));
const lc=[[2n,-11n,18n,-9n],[0n,18n,-45n,27n],[0n,-9n,36n,-27n],[0n,2n,-9n,9n]];
const pp=(a,n)=>a**BigInt(n);
function hpoly(A,D,N){
 const d=A.length-1,dd=2*d,row=[];
 for(let r=0;r<=dd;r++){
  let z=0n;
  for(let b=0;b<=d;b++){
   const sing=r-2*b;if(sing<0||sing>d-b||A[b]===0n)continue;
   z+=A[b]*C[d][b]*C[d-b][sing]*(1n<<BigInt(sing));
  }
  row.push([N*z,D*C[dd][r]]);
 }
 return row;
}
function cumulative(row,k){
 const d=row.length-1,m=k+1,D=BigInt(d+m+1);
 let Den=1n;for(let l=1;l<=m;l++)Den*=BigInt(d+l);
 let L=0n,U=0n;
 return [[0n,0n],...Array.from({length:d+m+1},(_,i)=>{
   if(i>=m){
    const j=i-m,[a,b]=row[j];let N=2n;for(let l=1;l<=m;l++)N*=BigInt(j+l);
    const v=ir(a*N,b*Den*D);L+=v[0];U+=v[1];
   }
   return [L,U];
 })];
}
function bcdf(c,p,q){
 const n=BigInt(c.length-1);if(p===0n)return [0n,0n];if(p===q)return c[Number(n)];
 let v=(n+1n)*p/q;if(v>n)v=n;
 let wl=0n,wh=0n,xl=0n,xh=0n;
 function reg(k,L,H){wl+=L;wh+=H;xl+=L*c[Number(k)][0];xh+=H*c[Number(k)][1];}
 reg(v,S,S);
 for(let k=v,L=S,H=S;k>0n;){
  const a=k*(q-p),b=(n-k+1n)*p;if(a>b)throw Error('beta anchor left');
  L=floor(L*a,b);H=ceil(H*a,b);k--;reg(k,L,H);
 }
 for(let k=v,L=S,H=S;k<n;){
  const a=(n-k)*p,b=(k+1n)*(q-p);if(a>b)throw Error('beta anchor right');
  L=floor(L*a,b);H=ceil(H*a,b);k++;reg(k,L,H);
 }
 return [floor(xl,wh),ceil(xh,wl)];
}
function directMoment(A,D,N,bin,k){ // independent original X-Bernstein power expansion, X=h²
 const d=A.length-1,L=BigInt(bin),U=L+1n;
 let num=0n, den=1n;
 for(let i=0;i<=d;i++){if(A[i]===0n)continue;
  for(let j=0;j<=d-i;j++){
   const l=2*(i+j)+k+2, a=2n*N*A[i]*C[d][i]*C[d-i][j]*(j%2?-1n:1n)*(U**BigInt(l)-L**BigInt(l));
   const b=D*BigInt(l)*DEN**BigInt(l);
   // Avoid multiplying a separate denominator through every coefficient.
   const g=(x,y)=>y?g(y,x%y):x;
   const v=g(den,b),F=b/v;num=num*F+a*(den/v);den*=F;
  }
 }
 return [num,den];
}
const prepared=[];let anchor=0, momentBoxMax=0n, signedWeightBoxMax=0n, checksum=0n;
for(let j=0;j<BANK.length;j++){
 if(Date.now()-NOW>55000)throw Error("source preprocess cap");
 const [raw,d0,n0,del]=BANK[j],A=raw.map(BigInt),D=BigInt(d0),N=BigInt(n0),b=hpoly(A,D,N);
 const cms=[0,1,2,3].map(k=>cumulative(b,k));
 const vals=cms.map(c=>Array.from({length:NB+1},(_,i)=>bcdf(c,BigInt(i),DEN)));
 const co=Array.from({length:3*NB+1},()=>[0n,0n]);
 for(let i=0;i<NB;i++){
  const moment=vals.map(v=>{const h=sub(v[i+1],v[i]);return [h[0]<0n?0n:h[0],h[1]];});
  for(let k=0;k<4;k++){
   const d=moment[k][1]-moment[k][0];if(d>momentBoxMax)momentBoxMax=d;
   if([0,1,10,25,50].includes(j)&&[0,17,95].includes(i)){
    const [p,q]=directMoment(A,D,N,i,k);
    if(moment[k][0]*q>S*p||moment[k][1]*q<S*p)throw Error(JSON.stringify({j,i,k}));
    anchor++;
   }
  }
  const loc=Array.from({length:4},(_,k)=>{
    let out=[0n,0n];for(let l=0;l<=k;l++)out=add(out,scale(moment[l],C[k][l]*pp(DEN,l)*pp(-BigInt(i),k-l)));
    const b=[out[0]<0n?0n:out[0],out[1]>moment[0][1]?moment[0][1]:out[1]];if(b[1]<b[0])throw Error('invalid local moment guard');return b;
  });
  for(let a=0;a<4;a++){
   let g=[0n,0n];for(let k=0;k<4;k++)g=add(g,scale(loc[k],lc[a][k]));
   co[3*i+a]=add(co[3*i+a],divide(g,2n));
  }
 }
 const mass=ir(N*A.reduce((a,b)=>a+b,0n),D*BigInt(A.length)), total=co.reduce(add,[0n,0n]);
 if(total[0]>mass[0]||total[1]<mass[1])throw Error("cubic weights fail mass conservation");
 for(const [a,b] of co){const d=b-a;if(d>signedWeightBoxMax)signedWeightBoxMax=d;
  checksum=(1009n*checksum+a+17n*b)%1000000007n;}
 prepared.push({co,mass,delta:ir(BigInt(del[0]),BigInt(del[1]))});
}
const prepMS=Date.now()-NOW;
function Eexp(p,q){
 // exp(−p/q); use 80 alternating terms at x=(p/q)/256, then eight squares.
 if(p<0n||p>=144n*q)throw Error("outgoing Poisson exponent domain");
 let l=EXP,u=EXP,F=EXP,G=EXP;
 for(let k=1;k<=80;k++){
  const d=256n*q*BigInt(k);l=floor(l*p,d);u=ceil(u*p,d);
  if(k%2){F-=u;G-=l;}else{F+=l;G+=u;}
 }
 // exact uniform Taylor tail at 81 for x<=9/16 is <2^-384
 let a=[F-1n,G];for(let j=0;j<8;j++)a=[floor(a[0]*a[0],EXP),ceil(a[1]*a[1],EXP)];
 return a;
}
let fac81=1n;for(let n=1;n<=81;n++)fac81*=BigInt(n);
if(9n**81n*EXP>=16n**81n*fac81)throw Error("outgoing exp tail bound");
function MU(z,d,t,b){
 const a=Eexp(z*(b*b+t*t),d*b*b),p=2n*t*z,q=b*d,U=[];
 let [l,h]=a;
 for(let n=0;n<=100;n++){
   if(n>0){l=floor(l*p,q*BigInt(n));h=ceil(h*p,q*BigInt(n));}
   if(n%2===0)U.push([floor(l,Shift),ceil(h,Shift)]);
 }
 return U;
}
function momentsAt(z,d){
 const vals=Array.from({length:3*NB+1},(_,i)=>SCALAR.evalP(ir(z*BigInt(i*i),d*9n*DEN*DEN)));
 const A=[];
 for(const {co,mass,delta} of prepared){
  let lo=0n,hi=0n;
  for(let i=0;i<co.length;i++){
   const [a,b]=co[i],[c,e]=vals[i]; // 0<=c<=e
   lo+=a*(a>=0n?c:e);hi+=b*(b>=0n?e:c);
  }
  const err=ceil(75n*z*z*mass[1],1944n*d*d*DEN**4n);
  const l=delta[0]+floor(lo,S)-err,h=delta[1]+ceil(hi,S)+err;
  A.push([l<0n?0n:l,h]);
 }
 return A;
}
function source(z,d){
 const rs=momentsAt(z,d),mu0=MU(z,d,11n,20n),mu1=MU(z,d,11n,16n);
 let lo0=0n,hi0=0n,lo1=0n,hi1=0n,loD=0n,hiD=0n;
 for(let j=0;j<rs.length;j++){
  const [l,h]=rs[j],[a,b]=mu0[j],[c,e]=mu1[j];
  lo0+=l*a;hi0+=h*b;lo1+=l*c;hi1+=h*e;
  const x=c-b,y=e-a;loD+=x*(x>=0n?l:h);hiD+=y*(y>=0n?h:l);
 }
 return [[floor(lo0,S),ceil(hi0,S)],[floor(lo1,S),ceil(hi1,S)],[floor(loD,S),ceil(hiD,S)]];
}

function gradientSource(z,d){
 const rs=momentsAt(z,d),mu=MU(z,d,16n,25n);let l=0n,h=0n,L=0n,H=0n;
 for(let j=0;j<rs.length;j++){
  const [a,b]=rs[j],[u,v]=mu[j];l+=a*u;h+=b*v;
  const p=BigInt(625*j)*d-256n*z,q=200n*d;
  const x=p>=0n?p*u:p*v,y=p>=0n?p*v:p*u;
  L+=x*(x>=0n?a:b);H+=y*(y>=0n?b:a);
 }
 return [[floor(l,S),ceil(h,S)],[floor(L,200n*d*S),ceil(H,200n*d*S)]];
}
return {gradientSource,S,prepMS,anchor};

})(BANK,SCALAR);
const out=((SOURCE,MODE)=>{const fine=false, N=50,X=96,BINS=512;let ANG=320;
const TIME=Date.now(), limit=(stage)=>{if(Date.now()-TIME>85000)throw Error('time cap at '+stage);};
const BMAX=96,DS=512,NS=8192,guard=2e-11;
// exp(-x) with alternating Taylor after range reduction; allowance covers arithmetic and tail.
function em(x){if(x>=48)return 0;if(x<=0)return 1;let y=x/64,s=1,a=1;for(let i=1;i<=20;i++){a*=(-y)/i;s+=a}for(let i=0;i<6;i++)s*=s;return s;}
const elo=x=>Math.max(0,em(x)-1e-11), ehi=x=>Math.min(1,em(x)+1e-11);
const Iv=(x,y)=>{let pad=guard*(1+Math.max(Math.abs(x),Math.abs(y)));return [x-pad,y+pad]},A2=(a,b)=>Iv(a[0]+b[0],a[1]+b[1]),V2=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return Iv(Math.min(...v),Math.max(...v))};
const S2=(a,b)=>Iv(a[0]-b[1],a[1]-b[0]),nc=x=>[x,x],sq=a=>a[0]>=0?Iv(a[0]**2,a[1]**2):a[1]<=0?Iv(a[1]**2,a[0]**2):[0,Math.max(a[0]**2,a[1]**2)+guard];
const P2=(a,n)=>{let r=nc(1);for(let i=0;i<n;i++)r=V2(r,a);return r;};
const sqt=(x)=>{let y=Math.sqrt(Math.max(0,x)),l=Math.max(0,y-2e-12),h=y+2e-12;if(l*l>x+1e-24||h*h<x)throw Error('sqrt rounding');return [l,h];};
const rv=(a,b)=>V2(a,Iv(1/b[1],1/b[0]));
const t0=11/20,t2=11/16,ZMAX=96,RMAX=24;
const expI=x=>[elo(Math.max(0,x[1])),ehi(Math.max(0,x[0]))];
const sqPi=[sqt(3.14159265358979)[0],sqt(3.14159265358980)[1]], PI=Iv(3.14159265358979,3.14159265358980),AB=V2(nc(227/512),PI);
let phi=1,fact1=1;for(let n=1;n<=24;n++){fact1*=(-1)/n;phi+=fact1/(2*n+1);}
const PHI1=Iv(phi,phi);
function active(t,r0,r1){
 const T=Iv(t,t),T2=sq(T),oneI=nc(1),Y=Iv(r0*r0,r1*r1),eps=V2(T2,Y),TY=V2(T,Y),K=A2(nc(.25),eps),ki=rv(oneI,K),base=V2(A2(oneI,T2),Y);
 const a=1-t,b=1+t,hm=V2(nc(a),expI(V2(nc(a*a),Y))),hp=V2(nc(b),expI(V2(nc(b*b),Y)));
 const x=1/t;let fphi=x,term=x;for(let n=1;n<=32;n++){term*=(-x*x)/n;fphi+=term/(2*n+1);}const PHI=Iv(fphi,fphi);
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


const JA=(v,d=nc(0),c=nc(0))=>[v,d,c], jc=x=>JA(nc(x)), jv=x=>JA(x);
const jadd=(a,b)=>[A2(a[0],b[0]),A2(a[1],b[1]),A2(a[2],b[2])];
const jneg=a=>a.map(x=>[-x[1],-x[0]]), jsub=(a,b)=>jadd(a,jneg(b));
const jmul=(a,b)=>[V2(a[0],b[0]),A2(V2(a[1],b[0]),V2(a[0],b[1])),A2(A2(V2(a[2],b[0]),V2(a[0],b[2])),V2(nc(2),V2(a[1],b[1])))];
function jinv(a){
 if(a[0][0]<=0)throw Error('invalid radial inverse');
 const b=rv(nc(1),a[0]),b2=sq(b),b3=V2(b,b2);
 return [b,V2([-a[1][1],-a[1][0]],b2),S2(V2(nc(2),V2(sq(a[1]),b3)),V2(a[2],b2))];
}
function jexp(a){const E=expI(a[0]);return [E,V2([-a[1][1],-a[1][0]],E),V2(S2(sq(a[1]),a[2]),E)];}
function jpow(a,n){let v=jc(1);for(let i=0;i<n;i++)v=jmul(a,v);return v;}
const unit=a=>[Math.max(0,a[0]),Math.min(1,a[1])];

const td=(v,d=jc(0))=>[v,d],tc=x=>td(jc(x)),tv=x=>td(jv(x));
const tadd=(a,b)=>td(jadd(a[0],b[0]),jadd(a[1],b[1]));
const tneg=a=>td(jneg(a[0]),jneg(a[1])),tsub=(a,b)=>tadd(a,tneg(b));
const tmul=(a,b)=>td(jmul(a[0],b[0]),jadd(jmul(a[1],b[0]),jmul(a[0],b[1])));
function tinv(a){const v=jinv(a[0]);return td(v,jneg(jmul(jmul(v,v),a[1])));}
function texp(a){const v=jexp(a[0]);return td(v,jneg(jmul(v,a[1])));}
function jpSqrt(a){
 if(a[0][0]<=0)throw Error("sqrt of nonpositive jet");
 const q=[sqt(a[0][0])[0],sqt(a[0][1])[1]],inv=rv(nc(1),q),inv3=P2(inv,3);
 return JA(q,V2(nc(.5),V2(a[1],inv)),S2(V2(nc(.5),V2(a[2],inv)),V2(nc(.25),V2(sq(a[1]),inv3))));
}
function tsqrt(a){const v=jpSqrt(a[0]);return td(v,jmul(jc(.5),jmul(jinv(v),a[1])));}
function tpow(a,n){let v=tc(1);for(let i=0;i<n;i++)v=tmul(a,v);return v;}
const tt=16/25,T=td(jv(Iv(tt,tt)),jc(1));
function tboundary(R){
 const Y=tmul(R,R),m=tsub(tc(1),T),p=tadd(tc(1),T),a=tmul(m,texp(tmul(tmul(m,m),Y))),b=tmul(p,texp(tmul(tmul(p,p),Y)));
 const x=1/tt;let f=x,z=x;for(let k=1;k<=32;k++){z*=(-x*x)/k;f+=z/(2*k+1);}
 const dv=V2(nc(-1/(tt*tt)),expI(Iv(x*x,x*x))),Phi=td(jv(Iv(f,f)),jv(dv));
 return tmul(tc(-1/32),tsub(tmul(tc(81),tmul(Phi,tadd(a,b))),tmul(tv(PHI1),tsub(a,b))));
}
function integrandT(R,S){
 const Y=tmul(R,R),T2=tmul(T,T),e=tmul(T2,Y),K=tadd(tc(.25),e),ki=tinv(K);
 const S2=tmul(S,S),u=tmul(S,tinv(tmul(tc(2),tmul(T,R)))),X=tmul(tsqrt(K),tmul(u,tinv(tsqrt(tadd(tc(1),tmul(u,u))))));
 const rho=tmul(tadd(e,tmul(tc(.25),S2)),ki),V=tmul(tc(2),tmul(T,tmul(Y,rho))),E2=texp(tmul(tc(2),V));
 const c=tmul(tc(.5),tadd(tc(1),E2)),s=tmul(tc(.5),tsub(tc(1),E2)),G=tadd(tc(1),tmul(T,V)),base=tmul(tadd(tc(1),T2),Y);
 let out=tc(0);
 for(const sg of [-1,1]){
  const H=tadd(tc(.5),tmul(tc(sg),X)),Hm=tsub(tc(1),H),Z=tmul(rho,tadd(tmul(tinv(T2),tmul(H,H)),tmul(Hm,Hm)));
  const BR=tadd(base,Z),W=tsub(tmul(T,tmul(tsub(BR,tc(.5)),c)),tmul(G,s)),E=texp(tsub(BR,V));
  out=tadd(out,tmul(tmul(tc(.25),tmul(ki,tpow(tadd(tc(.5),H),4))),tmul(E,W)));
 }
 return out;
}

function sgrid(r){
 const cut=Math.min(.5,2*tt*r),ss=[0],A=ANG===320?32:24,B=ANG-A;
 for(let j=1;j<=A;j++)ss.push(cut*j/A);
 for(let j=1;j<=B;j++)ss.push(j===B?1:cut**(1-j/B));
 return ss;
}
function midAngle(r,ss){
 const R=tc(r),B=tboundary(R);let vals=[B[0][0],B[1][0]],err=[0,0];
 for(let i=1;i<ss.length;i++){
  const a=ss[i-1],b=ss[i],h=b-a,m=(a+b)/2,H=Iv(h,h);
  const u=integrandT(R,td(JA(Iv(m,m),H))),v=integrandT(R,td(JA(Iv(a,b),H)));
  for(let j=0;j<2;j++){
   const p=V2(Iv(h/24,h/24),nc(maxabs(v[j][2])))[1];
   vals[j]=A2(vals[j],A2(V2(H,u[j][0]),[-p,p]));err[j]+=p;
  }
 }
 return [vals,err];
}
function radT(a,b,ss){
 const X=Iv(a,b),R=td(JA(X,X,nc(0)));let g=tboundary(R);
 for(let i=1;i<ss.length;i++){
  const s=ss[i-1],t=ss[i];
  g=tadd(g,tmul(tv(Iv(t-s,t-s)),integrandT(R,tv(Iv(s,t)))));
 }
 return g;
}
function maxabs(x){return Math.max(Math.abs(x[0]),Math.abs(x[1]));}
function atani(x){
 if(x[0]<0||x[1]>.30)throw Error("atan argument outside small-cell guard");
 function tr(u){let a=u,p=u,v=u*u;for(let k=1;k<16;k++){p*=-v;a+=p/(2*k+1);}return a;}
 return Iv(tr(x[0]),tr(x[1]));
}
function radialMom(z,r,s,m){
 const Z=Iv(z,z),a=rv(Z,A2(Z,Iv(r*r,r*r))),b=rv(Z,A2(Z,Iv(s*s,s*s)));
 const mi=n=>S2(V2(nc(s),P2(b,n)),V2(nc(r),P2(a,n)));
 const sl=V2(nc(1/6),mi(3)),sr=V2(nc(5/24),mi(2)),ss=V2(nc(5/16),mi(1));
 const root=sqt(z),x=rv(V2(root,Iv(s-r,s-r)),A2(Z,Iv(r*s,r*s)));
 let k=A2(A2(sl,sr),A2(ss,V2(nc(5/16),V2(root,atani(x)))));
 if(k[1]<0)throw Error("negative kernel mass");k=[Math.max(0,k[0]),k[1]];
 const M1=V2(nc(1/6),V2(Z,S2(P2(a,3),P2(b,3))));
 return [k,S2(M1,V2(nc(m),k))];
}



function normK(z,a,b){
 const h=b-a,m=(a+b)/2,hh=Iv(h/a,h/a),d=sq(hh),pos=x=>[Math.max(0,x[0]),Math.min(1,x[1])];
 const u0=pos(Iv(a*a/(z+a*a),b*b/(z+b*b))),um=pos(Iv(m*m/(z+m*m),m*m/(z+m*m)));
 const K0=P2(pos(S2(nc(1),u0)),4),Km=P2(pos(S2(nc(1),um)),4);
 const V2r=V2(S2(V2(nc(80),sq(u0)),V2(nc(8),u0)),K0);
 const V3r=V2(S2(V2(nc(240),sq(u0)),V2(nc(960),P2(u0,3))),K0);
 const e0=V2(V2(nc(1/24),d),nc(maxabs(V2r)))[1];
 const q0=pos(A2(Km,[-e0,e0])),old=radialMom(z,a,b,m)[0];
 const F0=intersect(q0,pos(Iv(old[0]/h,old[1]/h)));
 const c=V2(nc(-8/12),V2(Iv(a/m,a/m),V2(um,Km))),e1=V2(V2(nc(1/480),d),nc(maxabs(V3r)))[1];
 const shift=Iv((a*b*2**-52)/(h*h),(a*b*2**-52)/(h*h))[1];
 return [F0,A2(c,[-e1-shift,e1+shift])];
}
function intersect(a,b){const x=[Math.max(a[0],b[0]),Math.min(a[1],b[1])];if(x[0]>x[1])throw Error("normalized kernel inconsistency");return x;}

const PilotStart=Date.now(),rr=[],Rdata=[],RHEAD=1/4096;
const medium=MODE==="pilot";
if(medium){for(let j=0;j<=12;j++)rr.push(2**(-12+j/36));}
else {for(let j=0;j<=36*17;j++){const r=2**(-12+j/36);if(r<24)rr.push(r);}rr.push(24);}
let angleMax=0,radMax=0;
for(let i=1;i<rr.length;i++){
 if(Date.now()-PilotStart>(medium?85000:280000))throw Error("transpose setup cap "+i);
 const a=rr[i-1],b=rr[i],m=(a+b)/2,h=b-a;
 if(b/a>1.02)throw Error("radial ratio guard");
 ANG=m<1/64?320:192;
 const ss=sgrid(m),[vals,e]=midAngle(m,ss),g=radT(a,b,ss);
 const slope=g.map(j=>V2(j[1],Iv(a/b,1))),curv=g.map(j=>maxabs(j[2]));
 const dr=(Math.max(m-a,b-m)+1e-14)/a,rErr=curv.map(x=>V2(nc(.5),V2(Iv(dr*dr,dr*dr),nc(x)))[1]);
 angleMax=Math.max(angleMax,...e);radMax=Math.max(radMax,...rErr);
 Rdata.push({a,b,m,h,vals,slope,curv,rErr,S:nc(0),T:nc(0),V:nc(0),Q:nc(0),B:0});
}
const rMS=Date.now()-PilotStart;
function headLimit(){
 const E0=expI(Iv(1,1)),E1=expI(Iv(1/(tt*tt),1/(tt*tt))),x=1/tt;let v=x,p=x;
 for(let k=1;k<=32;k++){p*=-x*x/k;v+=p/(2*k+1);}
 return [V2(nc(-1/32),A2(A2(V2(nc(tt),E0),V2(nc(81*tt),E1)),A2(V2(nc(162),Iv(v,v)),V2(nc(2*tt),PHI1)))),
 V2(nc(-1/32),A2(A2(E0,V2(nc(81),E1)),V2(nc(2),PHI1)))];
}
const L=headLimit(),S=SOURCE.S;
const DZ=1n<<68n,PZ=[];
if(medium){for(let j=0;j<=96;j++)PZ.push(BigInt((2**(j/96))*Number(DZ)));}
else{for(let j=0;j<=96*25;j++){const z=2**(-16+j/96);if(z<96)PZ.push(BigInt(z*Number(DZ)));}PZ.push(96n*DZ);}
for(let j=1;j<PZ.length;j++){const h=PZ[j]-PZ[j-1];if(h<=0n||135n*h>PZ[j-1])throw Error('z Simpson ratio');}
let B0=nc(0),B1=nc(0),B2=nc(0),nd=0;
const zstart=Date.now(),nonnegative=x=>{if(x[1]<0)throw Error("negative positive factor");return [Math.max(0,x[0]),x[1]];};
function node(p,d,wnum,wden){
 if(Date.now()-PilotStart>(medium?135000:390000))throw Error("transpose total cap after "+nd+" z nodes, rMS "+rMS);
 nd++;
 const z=Number(p)/Number(d),w=nonnegative(Iv(Number(wnum)/Number(wden),Number(wnum)/Number(wden)));
 const v=SOURCE.gradientSource(p,d).map(x=>Iv(Number(x[0])/Number(S),Number(x[1])/Number(S)));
 const A=V2(w,v[1]),B=nonnegative(V2(w,nonnegative(v[0])));
 if(!medium){
  const [K]=radialMom(z,0,RHEAD,RHEAD/2),v=Iv(K[0]/RHEAD,K[1]/RHEAD);
  B0=A2(B0,A);B1=A2(B1,V2(A,v));B2=A2(B2,V2(B,v));
 }
 for(const x of Rdata){
  const [k,c]=normK(z,x.a,x.b);
  x.S=A2(x.S,V2(A,k));x.T=nonnegative(A2(x.T,V2(B,k)));
  x.V=A2(x.V,V2(A,c));x.Q=A2(x.Q,V2(B,c));
  x.B=A2(nc(x.B),V2(nc(maxabs(A)),k))[1];
 }
}
for(let i=0;i<PZ.length;i++){
 const p=PZ[i],h0=i>0?p-PZ[i-1]:0n,h1=i+1<PZ.length?PZ[i+1]-p:0n;
 node(p,DZ,h0+h1,6n*DZ);
 if(h1>0n)node(2n*p+h1,2n*DZ,4n*h1,6n*DZ);
}
let J=medium?nc(0):A2(V2(AB,B0),V2(nc(RHEAD),A2(V2(L[0],B1),V2(L[1],B2))));
const diag={oldAngular:0,newAngular:0,slope:0,oldRad:0,newRad:0,coefficient:0,signedKernel:0,absKernel:0,signPanels:0,absDominates:0,worst:[]};
const wid=x=>(x[1]-x[0])/2,minabs=x=>x[0]>0?x[0]:x[1]<0?-x[1]:0;
for(const x of Rdata){
 const ss=maxabs(x.S),tt=x.T[1],uu=maxabs(x.V),vv=maxabs(x.Q),B=x.B;
 const ratio=V2(Iv(x.b/x.a,x.b/x.a),nc(1)),sig=P2(ratio,8)[1],
       kap=V2(nc(8*sig),Iv(x.h/x.a,x.h/x.a))[1],ka=V2(nc(kap),nc(B))[1]; // h² sup |P'|
 const half=V2(nc(.5),nc(ka))[1],sgn=minabs(x.S)>half?1:0;

 const hI=Iv(x.h,x.h),hA=Iv(x.h/x.a,x.h/x.a),hA2=sq(hA),q0=Iv(1/12+(x.b*2**-52/x.h)**2,1/12+(x.b*2**-52/x.h)**2);
 const old=V2(nc(sig*B),q0)[1],mean=V2(A2(nc(ss),nc(half)),q0)[1],
       mono=V2(nc(ss),Iv((.5+x.b*2**-52/x.h)**2,(.5+x.b*2**-52/x.h)**2))[1];
 const K1=Math.min(old,mean,sgn?mono:old),K2=V2(nc(sig*tt),q0)[1];
 const e0=V2(nc(.5*x.curv[0]),nc(K1))[1],e1=V2(nc(.5*x.curv[1]),nc(K2))[1],e=V2(hA2,A2(nc(e0),nc(e1)))[1];
 const u=A2(A2(V2(x.S,x.vals[0]),V2(x.T,x.vals[1])),V2(hA2,A2(V2(x.V,x.slope[0]),V2(x.Q,x.slope[1]))));
 J=A2(J,V2(hI,A2(u,[-e,e])));
 const ao=x.h*(B*wid(x.vals[0])+tt*wid(x.vals[1])),an=x.h*(ss*wid(x.vals[0])+tt*wid(x.vals[1])),ro=x.h*(B*x.rErr[0]+tt*x.rErr[1]);
 diag.oldAngular+=ao;diag.newAngular+=an;diag.slope+=x.h*(x.h/x.a)**2*(uu*wid(x.slope[0])+vv*wid(x.slope[1]));diag.oldRad+=ro;diag.newRad+=x.h*e;
 diag.coefficient+=x.h*(maxabs(x.vals[0])*wid(x.S)+maxabs(x.vals[1])*wid(x.T)+(x.h/x.a)**2*(maxabs(x.slope[0])*wid(x.V)+maxabs(x.slope[1])*wid(x.Q)));diag.signedKernel+=x.h*ss;diag.absKernel+=x.h*B;
 diag.signPanels+=sgn;if(K1===old)diag.absDominates++;
 diag.worst.push([x.a,ao,an,ro,x.h*e]);
}
diag.worst.sort((x,y)=>(y[2]+y[4])-(x[2]+x[4]));diag.worst=diag.worst.slice(0,6);
const pad=medium?null:.00076,final=medium?null:A2(J,[-pad,pad]);
return {mode:MODE,rMS,zMS:Date.now()-zstart,nd,radialPanels:Rdata.length,angleMax,radMax,diag,preOmissions:J,final,strict:medium?"NOT_APPLICABLE":final[1]<0?"I_NEG":final[0]>0?"I_POS":"UNRESOLVED"};

})(SOURCE,MODE);
out.elapsed=Date.now()-start;out.scalarMS=SCALAR.receipt.elapsed;out.sourcePrepMS=SOURCE.prepMS;console.log(JSON.stringify(out));
if(MODE==="full"&&out.strict==="UNRESOLVED")process.exitCode=2;
