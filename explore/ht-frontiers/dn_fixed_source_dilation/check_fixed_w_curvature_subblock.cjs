'use strict';
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("bank");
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

const W0=[25n,16n],W1=[500n,313n],bcoef=[75n,1450n,29000n];
function intmul(a,b,Z=S){
 const pp=a.flatMap(x=>b.map(y=>x*y)),l=pp.reduce((a,b)=>a<b?a:b),u=pp.reduce((a,b)=>a>b?a:b);
 return [floor(l,Z),ceil(u,Z)];
}
function correctedAnchors(b,d,w,v){
 const z=b*w,q=d*v;
 const V=Array.from({length:3*NB+1},(_,i)=>SCALAR.evalP(ir(z*BigInt(i*i), q*9n*DEN**2n)));
 return prepared.map(({co,mass,delta})=>{
  const out=[];
  for(let a=0;a<3;a++){
   let l=0n,h=0n;
   for(let i=0;i<co.length;i++){
    const [p,q]=co[i],[s,t]=V[i][a],x=[p*s,p*t,q*s,q*t];
    l+=x.reduce((r,s)=>r<s?r:s);h+=x.reduce((r,s)=>r>s?r:s);
   }
   const err=ceil(bcoef[a]*z*z*mass[1],1944n*q*q*DEN**4n);
   let box=[floor(l,S)-err,ceil(h,S)+err];
   if(a===0){box=add(box,delta);box[0]=box[0]<0n?0n:box[0];}
   else {
    const b1=BigInt(a),k=v**b1,m=w**b1;
    box=[floor(box[0]*k,m),ceil(box[1]*k,m)];
    if(a===1)box[0]=box[0]<0n?0n:box[0];else box[1]=box[1]>0n?0n:box[1];
   }
   if(box[0]>box[1])throw Error("R derivative sign mismatch");
   out.push(box);
  }
  return out;
 });
}
function Poisson(b,d){
 const [p,q]=Eexp(2n*b,d),w=[];let l=p,h=q;
 for(let n=0;n<=100;n++){
  if(n){l=floor(l*2n*b,d*BigInt(n));h=ceil(h*2n*b,d*BigInt(n));}
  if(n%2===0)w.push([floor(l,Shift),ceil(h,Shift)]);
 }
 return w;
}
function fixedW(b,d){
 const BB=ir(b,d),lq=correctedAnchors(b,d,...W0),uq=correctedAnchors(b,d,...W1),wt=Poisson(b,d);
 function sum(V){return [0,1,2].map(k=>V.reduce((a,v,j)=>add(a,intmul(v[k],wt[j])),[0n,0n]));}
 const L=sum(lq),U=sum(uq),Q=[[L[0][0],U[0][1]],[U[1][0],L[1][1]],[L[2][0],U[2][1]]];
 for(const x of Q)if(x[0]>x[1])throw Error("fixed w monotone hull");
 const [w,v]=W0,[a,c]=W1;
 const d0=(w-v)**2n,d1=(a-c)**2n; // delta=(w-1)^2/w at rational w
 const exponent0=Eexp(b*d0,d*w*v),exponent1=Eexp(b*d1,d*a*c),K=[floor(exponent1[0],Shift),ceil(exponent0[1],Shift)];
 const F=intmul([ir(w,v)[0],ir(a,c)[1]],K);
 const sc=Sx=>[floor(Sx[0],1n),ceil(Sx[1],1n)];
 function s(n,v){return sub(ir(v,n),intmul(BB,sub([S,S],ir(v*v,n*n))));}
 function s1(n,v){return sub([-ir(v*v,n*n)[1],-ir(v*v,n*n)[0]],intmul(BB,ir(2n*v*v*v,n*n*n)));}
 const ps=[s(a,c)[0],s(w,v)[1]],ps1=[s1(w,v)[0],s1(a,c)[1]];
 const P0=intmul(F,Q[0]),P1=intmul(F,add(intmul(ps,Q[0]),Q[1]));
 const P2=intmul(F,add(add(intmul(add(intmul(ps,ps),ps1),Q[0]),scale(intmul(ps,Q[1]),2n)),Q[2]));
 return {Q,P:[P0,P1,P2]};
}

const ONE=Poisson(1n,1n)[1];
function cellW(n0,d0,n1,d1){
 if(n0<=0n||n1*d0<=n0*d1||n0*2n<d0||4n*n1>5n*d1)throw Error("medium b cell bounds");
 const a=correctedAnchors(n0,d0,...W0),b=correctedAnchors(n1,d1,...W1),u=Poisson(n0,d0),v=Poisson(n1,d1);
 const rat=ir(n1*d0,n0*d1),inv=ir(n0*d1,n1*d0),rat2=intmul(rat,rat),inv2=intmul(inv,inv);
 const Q=[[0n,0n],[0n,0n],[0n,0n]];
 for(let j=0;j<51;j++){
  const max=(n0<=BigInt(j)*d0&&n1>=BigInt(j)*d1&&j===1)?ONE[1]:(u[j][1]>v[j][1]?u[j][1]:v[j][1]);
  const A=[u[j][0]<v[j][0]?u[j][0]:v[j][0],max];
  const F=[[a[j][0][0],b[j][0][1]],
   [intmul(inv,b[j][1])[0],intmul(rat,a[j][1])[1]],
   [intmul(rat2,a[j][2])[0],intmul(inv2,b[j][2])[1]]];
  for(let k=0;k<3;k++){if(F[k][0]>F[k][1])throw Error("band monotone");Q[k]=add(Q[k],intmul(A,F[k]));}
 }
 return Q;
}
return {cellW,fixedW,prepMS,anchor,S};

})(BANK,SCALAR);
const out=((SOURCE)=>{const fine=false, N=50,X=96,BINS=512;let ANG=320;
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


const wa=25/16,wb=500/313;
const toPv=(u,v)=>[Math.max(0,u),Math.max(0,v)], unit=x=>[Math.max(0,x[0]),Math.min(1,x[1])];
const Lsum=(...a)=>a.reduce(A2,nc(0));
const JA=(v,d=nc(0),dd=nc(0))=>[v,d,dd], JC=x=>JA(nc(x)), Jplus=(a,b)=>a.map((x,i)=>A2(x,b[i])),Jneg=a=>a.map(x=>[-x[1],-x[0]]),Jsub=(a,b)=>Jplus(a,Jneg(b));
const Jmul=(a,b)=>[V2(a[0],b[0]),A2(V2(a[1],b[0]),V2(a[0],b[1])),Lsum(V2(a[2],b[0]),V2(nc(2),V2(a[1],b[1])),V2(a[0],b[2]))];
const Jscale=(a,w)=>a.map(x=>V2(x,w));
function Phi(w){let f=w,v=w;for(let k=1;k<=32;k++){v*=-w*w/k;f+=v/(2*k+1);}return f;}
function beam(u,L){
 const s=sq(u),p=V2(L,s),e=expI(p);
 return JA(V2(u,e),V2(S2(nc(1),V2(nc(2),p)),e),V2(V2(V2(L,u),S2(V2(nc(4),p),nc(6))),e));
}
function Aw(lo,hi,w0,w1){
 const W=Iv(w0,w1),W2=sq(W),L=Iv(lo*lo,hi*hi),K=Iv(.25+lo*lo,.25+hi*hi),KI=rv(nc(1),K);
 const p=JA(Iv(Phi(w0),Phi(w1)),expI(W2),V2(V2(nc(-2),W),expI(W2)));
 const B0=beam(S2(W,nc(1)),L),B1=beam(A2(W,nc(1)),L);
 let val=Jscale(Jsub(Jscale(Jmul(p,Jplus(B0,B1)),nc(81)),Jscale(Jsub(B0,B1),PHI1)),nc(-1/32));
 const e0=lo*lo,e1=hi*hi;
 function x(s,e){if(s===0)return nc(0);return rv(V2(nc(s),sqt(.25+e)),sqt(s*s+4*e));}
 for(let k=0;k<320;k++){
  const s0=k/320,s1=(k+1)/320,x0=x(s0,e1),x1=x(s1,e0),X=[Math.max(0,x0[0]),Math.min(.5,x1[1])];
  const rho=unit(Iv((e0+s0*s0/4)/(.25+e0),(e1+s1*s1/4)/(.25+e1)));
  for(const sign of [-1,1]){
   const th=unit(A2(nc(.5),V2(nc(sign),X))),h1=V2(rho,sq(th)),h2=V2(rho,sq(S2(nc(1),th))),F=P2(A2(nc(.5),th),4),I2=V2(nc(2),A2(L,h1));
   for(const sig of [-1,1]){
    const E=sig<0?Lsum(V2(L,sq(S2(W,nc(1)))),V2(nc(2),V2(W,V2(L,S2(nc(1),rho)))),V2(W2,h1),h2):
      Lsum(V2(L,A2(A2(W2,nc(1)),V2(nc(2),V2(W,rho)))),V2(W2,h1),h2);
    const e1=V2(nc(2),A2(V2(L,A2(W,V2(nc(sig),rho))),V2(W,h1)));
    const Q=S2(A2(E,V2(nc(sig),W)),nc(.5)),Q1=A2(e1,nc(sig)),X0=expI(E);
    const Y=JA(V2(Q,X0),V2(S2(Q1,V2(Q,e1)),X0),
      V2(S2(A2(V2(S2(Q,nc(2)),sq(e1)),V2(S2(nc(1),Q),I2)),V2(nc(2*sig),e1)),X0));
    val=Jplus(val,Jscale(Y,V2(nc(1/(8*320)),V2(KI,F))));
   }
  }
 }
 return val;
}


const rr=Array.from({length:17},(_,i)=>.5+i/64),g=[];
for(let i=1;i<rr.length;i++)g.push([rr[i-1],rr[i],Aw(rr[i-1],rr[i],wa,wb)]);
if(g.some(x=>x[2].some(v=>Math.max(Math.abs(v[0]),Math.abs(v[1]))>100)))throw Error("tail shape cap");
let q=1n;for(let n=1n;n<=102n;n++)q*=n;
if(5n**102n*206n*10n**119n>=2n**102n*201n*q)throw Error("count tail exact cap");
const W=Iv(wa,wb),W2=sq(W),Wi=rv(nc(1),W),Wi2=sq(Wi),Wi3=V2(Wi2,Wi),Dm=S2(nc(1),Wi2),D2=V2(nc(2),Wi3),δ=Iv(wa+1/wa-2,wb+1/wb-2);
const logs=[];
let full=nc(0);
for(let i=24;i<40;i++){
 const a=i/32,b=(i+1)/32,B=Iv(a,b),Q=SOURCE.cellW(BigInt(i),32n,BigInt(i+1),32n).map(x=>Iv(Number(x[0])/Number(SOURCE.S),Number(x[1])/Number(SOURCE.S)));
 const g0=V2(W,expI(V2(B,δ)));let total=nc(0);
 for(const [r0,r1,A] of g){
  const l=Iv(r0*r0,r1*r1),z=V2(W,l),U=A2(B,z),v=rv(z,U),K=P2(rv(B,U),4);
  const s=S2(V2(Wi,S2(nc(1),V2(nc(4),v))),V2(B,Dm)),sd=S2(V2(Wi2,S2(V2(nc(4),sq(v)),nc(1))),V2(B,D2));
  const q0=Q[0],q1=V2(nc(2),A2(Q[1],V2(s,Q[0]))),q2=Lsum(Q[2],V2(nc(2),V2(s,Q[1])),V2(A2(sq(s),sd),Q[0]));
  const y=Lsum(V2(q0,A[2]),V2(q1,A[1]),V2(q2,A[0]));
  total=A2(total,V2(V2(Iv(r1-r0,r1-r0),V2(g0,K)),y));
 }
 const z=V2(Iv(b-a,b-a),total);full=A2(full,z);logs.push([a,b,z]);
}
return {w:[wa,wb],b:[.75,1.25],r:[.5,.75],radialPanels:g.length,logs,full:A2(full,[-1e-115,1e-115])};

})(SOURCE);
out.elapsed=Date.now()-start;out.scalarMS=SCALAR.receipt.elapsed;out.sourcePrepMS=SOURCE.prepMS;console.log(JSON.stringify(out));
if(out.full[0]<=0)process.exitCode=2;
