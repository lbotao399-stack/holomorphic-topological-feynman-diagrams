'use strict';
// Args: original j<=50 exact native bank JSON and certified scalar table Node module.
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("incorrect mode bank");
const t=Date.now(),SCALAR=require(process.argv[3])();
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
 const rs=momentsAt(z,d),mu0=MU(z,d,400n,617n),mu1=MU(z,d,8n,13n);
 let lo0=0n,hi0=0n,lo1=0n,hi1=0n,loD=0n,hiD=0n;
 for(let j=0;j<rs.length;j++){
  const [l,h]=rs[j],[a,b]=mu0[j],[c,e]=mu1[j];
  lo0+=l*a;hi0+=h*b;lo1+=l*c;hi1+=h*e;
  const x=c-b,y=e-a;loD+=x*(x>=0n?l:h);hiD+=y*(y>=0n?h:l);
 }
 return [[floor(lo0,S),ceil(hi0,S)],[floor(lo1,S),ceil(hi1,S)],[floor(loD,S),ceil(hiD,S)]];
}
return {source,S,prepMS,anchor};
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
const t0=400/617,t2=8/13,ZMAX=96,RMAX=24;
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
function activeJet(t,r0,r1){
 if(!(r0>0&&r1>=r0))throw Error("strict radial cell");
 const vv=Iv(r0*r0,r1*r1),Y=JA(vv,V2(nc(2),vv),V2(nc(2),vv)),T=jc(t),T2=jc(t*t);
 const eps=jmul(T2,Y),TY=jmul(T,Y),K=jadd(jc(.25),eps),ki=jinv(K),base=jmul(jadd(jc(1),T2),Y);
 const am=jc(1-t),ap=jc(1+t),hm=jmul(am,jexp(jmul(jmul(am,am),Y))),hp=jmul(ap,jexp(jmul(jmul(ap,ap),Y)));
 const xx=1/t;let ph=xx,term=xx;for(let n=1;n<=32;n++){term*=(-xx*xx)/n;ph+=term/(2*n+1);}
 let val=jmul(jc(-1/32),jsub(jmul(jc(81),jmul(jv(Iv(ph,ph)),jadd(hm,hp))),jmul(jv(PHI1),jsub(hm,hp))));
 const e0=t*t*r0*r0,e1=t*t*r1*r1,A=unit(Iv(e0/(.25+e0),e1/(.25+e1)));
 function xp(s,r){if(s===0)return [0,0];return rv(V2(nc(s),sqt(.25+t*t*r*r)),sqt(s*s+4*t*t*r*r));}
 for(let j=0;j<ANG;j++){
  const s0=j/ANG,s1=(j+1)/ANG,ss0=s0*s0,ss1=s1*s1, B=unit(Iv(4*e0/(ss1+4*e0),4*e1/(ss0+4*e1))),Del=unit(S2(B,A));
  const av=xp(s0,r1),bv=xp(s1,r0),x=[Math.max(0,av[0]),Math.min(.5,bv[1])],xd=V2(x,[-Del[1],-Del[0]]),xc=V2(x,V2(Del,S2(A2(A,V2(nc(3),B)),nc(1))));
  const X=JA(x,xd,xc);
  const rV=Iv((e0+ss0/4)/(.25+e0),(e1+ss1/4)/(.25+e1)),F=V2(nc(2),V2(Iv(1-ss1,1-ss0),V2(A,S2(nc(1),A))));
  const rho=JA(rV,F,V2(F,S2(nc(1),V2(nc(4),A))));
  const V=jmul(jc(2),jmul(TY,rho)),E2=jexp(jmul(jc(2),V)),C=jmul(jc(.5),jadd(jc(1),E2)),S=jmul(jc(.5),jsub(jc(1),E2)),G=jadd(jc(1),jmul(T,V));
  for(const sign of [-1,1]){
   const th=jadd(jc(.5),jmul(jc(sign),X)),aw=jsub(jc(1),th),R=jmul(rho,jadd(jmul(jc(1/(t*t)),jmul(th,th)),jmul(aw,aw)));
   const BR=jadd(base,R),W=jsub(jmul(T,jmul(jsub(BR,jc(.5)),C)),jmul(G,S)),E=jexp(jsub(BR,V));
   val=jadd(val,jmul(jmul(jc(1/(4*ANG)),jmul(jpow(jadd(jc(.5),th),4),jmul(ki,E))),W));
  }
 }
 return val;
}
function sJet(t,r,s0,s1,hh){
 const y=r*r,e=t*t*y,K=Iv(.25+e,.25+e),ki=rv(nc(1),K),root=sqt(.25+e),q=2*t*r;
 const uv=Iv(s0/q,s1/q),W=Iv(hh/q,hh/q),one=nc(1),Z=A2(one,sq(uv)),zroot=[sqt(Z[0])[0],sqt(Z[1])[1]];
 const X=JA(rv(V2(root,uv),zroot),rv(V2(root,W),V2(Z,zroot)),rv(V2(nc(-3),V2(root,V2(sq(W),uv))),V2(sq(Z),zroot)));
 const aa=Iv(e/(.25+e),e/(.25+e)),al=S2(one,aa),S2v=Iv(s0*s0,s1*s1);
 const rho=JA(A2(aa,V2(al,S2v)),V2(Iv(2*hh*s0,2*hh*s1),al),V2(Iv(2*hh*hh,2*hh*hh),al));
 const T=jc(t), T2=jc(t*t),base=jc((1+t*t)*y);
 const V=jmul(jc(2*t*y),rho),E2=jexp(jmul(jc(2),V)),C=jmul(jc(.5),jadd(jc(1),E2)),S=jmul(jc(.5),jsub(jc(1),E2)),G=jadd(jc(1),jmul(T,V));
 let val=jc(0);
 for(const sign of [-1,1]){
  const th=jadd(jc(.5),jmul(jc(sign),X)),aw=jsub(jc(1),th),R=jmul(rho,jadd(jmul(jc(1/(t*t)),jmul(th,th)),jmul(aw,aw)));
  const BR=jadd(base,R),U=jsub(jmul(T,jmul(jsub(BR,jc(.5)),C)),jmul(G,S)),E=jexp(jsub(BR,V));
  val=jadd(val,jmul(jmul(jv(V2(nc(.25),ki)),jmul(jpow(jadd(jc(.5),th),4),E)),U));
 }
 return val;
}
function bTerm(t,r){
 const Y=Iv(r*r,r*r),a=1-t,b=1+t,hm=V2(nc(a),expI(V2(nc(a*a),Y))),hp=V2(nc(b),expI(V2(nc(b*b),Y)));
 const x=1/t;let f=x,v=x;for(let n=1;n<=32;n++){v*=(-x*x)/n;f+=v/(2*n+1);}
 return V2(nc(-1/32),S2(V2(nc(81),V2(Iv(f,f),A2(hm,hp))),V2(PHI1,S2(hm,hp))));
}
function centeredS(r){
 if(!(r>0))throw Error("strict radial point");
 const cut=Math.min(.5,2*t0*r),ss=[0];
 for(let j=1;j<=32;j++)ss.push(cut*j/32);
 for(let j=1;j<=288;j++)ss.push(j===288?1:cut**(1-j/288));
 let D=S2(bTerm(t2,r),bTerm(t0,r)),err=0;
 for(let j=1;j<ss.length;j++){
  const a=ss[j-1],b=ss[j],h=b-a,mid=(a+b)/2,hI=Iv(h,h);
  const q=S2(sJet(t2,r,mid,mid,h)[0],sJet(t0,r,mid,mid,h)[0]);
  const c=S2(sJet(t2,r,a,b,h)[2],sJet(t0,r,a,b,h)[2]);
  const mass=V2(hI,q),pad=V2(hI,rv(nc(Math.max(Math.abs(c[0]),Math.abs(c[1]))),nc(24)))[1];
  D=A2(D,A2(mass,[-pad,pad]));err+=pad;
 }
 return [D,err];
}

function secondS3(r){
 const cut=Math.min(.5,2*Math.min(t0,t2)*r),ss=[0],A=ANG===448?48:32,B=ANG-A;for(let j=1;j<=A;j++)ss.push(cut*j/A);
 for(let j=1;j<=B;j++)ss.push(j===B?1:cut**(1-j/B));
 const B0=bTerm(t0,r), B1=bTerm(t2,r);
 let C=[B0,B1,S2(B1,B0)],errors=[0,0,0];
 for(let j=1;j<ss.length;j++){
  const a=ss[j-1],b=ss[j],h=b-a,m=(a+b)/2,hI=Iv(h,h);
  const q0=sJet(t0,r,m,m,h)[0],q1=sJet(t2,r,m,m,h)[0],c0=sJet(t0,r,a,b,h)[2],c1=sJet(t2,r,a,b,h)[2];
  const vals=[q0,q1,S2(q1,q0)],cc=[c0,c1,S2(c1,c0)];
  for(let v=0;v<3;v++){
   const pad=V2(hI,rv(nc(Math.max(Math.abs(cc[v][0]),Math.abs(cc[v][1]))),nc(24)))[1];
   C[v]=A2(C[v],A2(V2(hI,vals[v]),[-pad,pad]));errors[v]+=pad;
  }
 }
 return [C,errors];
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
function intersect(x,y){const a=[Math.max(x[0],y[0]),Math.min(x[1],y[1])];if(a[0]>a[1])throw Error("direct correlated intersection");return a;}
function prodD(M,U){
 const a=A2(V2(M[2],U[0]),V2(M[1],U[2])),b=A2(V2(M[2],U[1]),V2(M[0],U[2]));
 return intersect(a,b);
}
const PilotStart=Date.now(),rr=[],Rdata=[];
for(let j=0; j<=54*15;j++){const r=2**(-10+j/54);if(r<24)rr.push(r);}rr.push(24);
let Cabs=[0,0],angLargest=0,radLargest=0;
for(let i=1;i<rr.length;i++){
 if(Date.now()-PilotStart>215000)throw Error("radial setup cap "+i);
 const a=rr[i-1],b=rr[i],m=(a+b)/2;
 ANG=m<1/64?448:288;
 const [vals,err]=secondS3(m), J0=activeJet(t0,a,b),J1=activeJet(t2,a,b),angles=[J0,J1,[S2(J1[0],J0[0]),S2(J1[1],J0[1]),S2(J1[2],J0[2])]];
 const slopes=angles.map(j=>rv(j[1],Iv(a,b))),curvs=angles.map(j=>maxabs(rv(j[2],Iv(a*a,b*b))));
 for(let j=0;j<2;j++) Cabs[j]+=V2(Iv(b-a,b-a),nc(maxabs(angles[j][0])))[1]+1e-12;

 const dr=Math.max(m-a,b-m)+1e-14;
 const rErr=curvs.map(c=>V2(nc(.5),V2(Iv(dr*dr,dr*dr),nc(c)))[1]);
 angLargest=Math.max(angLargest,...err);radLargest=Math.max(radLargest,...rErr);
 Rdata.push({a,b,m,vals,slopes,rErr});
}
if(Cabs.some(x=>!(x+1.394+8/1024<6)))throw Error("global physical radial absolute mass");
const rMS=Date.now()-PilotStart;
function limitActive(t){const a=Iv(1,1),b=Iv(1/(t*t),1/(t*t));const x=1/t;let f=x,v=x;for(let n=1;n<=32;n++){v*=(-x*x)/n;f+=v/(2*n+1);}return V2(nc(-1/32),A2(A2(V2(nc(t),expI(a)),V2(nc(81*t),expI(b))),A2(V2(nc(162),Iv(f,f)),V2(nc(2*t),PHI1))));}
const LA0=limitActive(t0),LA1=limitActive(t2),LA=[LA0,LA1,S2(LA1,LA0)];
function U(z){
 const [head,headFirst]=radialMom(z,0,1/1024,0);
 const a0=V2(nc(51/32),V2(PI,sq(Iv(t0,t0)))),a1=V2(nc(51/32),V2(PI,sq(Iv(t2,t2))));
 let v=[A2(AB,A2(V2(head,LA[0]),V2(headFirst,a0))),A2(AB,A2(V2(head,LA[1]),V2(headFirst,a1))),A2(V2(head,LA[2]),V2(headFirst,S2(a1,a0)))];
 for(const {a,b,m,vals,slopes,rErr} of Rdata){
  const [K0,K1]=radialMom(z,a,b,m);
  for(let j=0;j<3;j++){
   const y=V2(nc(rErr[j]),K0)[1];
   v[j]=A2(v[j],A2(A2(V2(K0,vals[j]),V2(K1,slopes[j])),[-y,y]));
  }
 }
 v[2]=intersect(v[2],S2(v[1],v[0]));return v;
}
const DZ=1n<<68n,PZ=[];for(let j=0;j<=128*25;j++){const z=2**(-16+j/128);if(z<96)PZ.push(BigInt(z*Number(DZ)));}PZ.push(96n*DZ);
if(PZ[0]*(1n<<16n)!==DZ||PZ.at(-1)!==96n*DZ)throw Error('full z closure');
for(let j=1;j<PZ.length;j++){const h=PZ[j]-PZ[j-1];if(h<=0n||180n*h>PZ[j-1])throw Error('z Simpson log ratio');}
const Zdata=[],zstart=Date.now(),pin=SOURCE.S;
let nd=0,maxNodalWidth=0,coarse=null;
function oneZ(p,d){
 if(Date.now()-PilotStart>275000)throw Error("total integration cap after "+nd+" z nodes, radial ms "+rMS);
 nd++;const z=Number(p)/Number(d),sm=SOURCE.source(p,d).map(a=>Iv(Number(a[0])/Number(pin),Number(a[1])/Number(pin))),u=U(z),y=prodD(sm,u);
 maxNodalWidth=Math.max(maxNodalWidth,y[1]-y[0]);return y;
}
let I=nc(0),prev=oneZ(PZ[0],DZ);
for(let j=1;j<PZ.length;j++){
 const p=PZ[j-1],q=PZ[j],h=Number(q-p)/Number(DZ),mid=oneZ(p+q,2n*DZ),end=oneZ(q,DZ);
 I=A2(I,V2(Iv(h/6,h/6),A2(A2(prev,end),V2(nc(4),mid))));prev=end;
 if(j===32)coarse=I;
}
const padLow=.000011,padHigh=.000011,final=A2(I,[-padLow,padHigh]);
return {rMS,zMS:Date.now()-zstart,nd,radialPanels:Rdata.length,Cabs,angLargest,radLargest,maxNodalWidth,preOmissions:I,final,padLow,padHigh,strict:final[0]>0?'POS':final[1]<0?'NEG':'UNRESOLVED'};

})(SOURCE);
out.scalarMS=SCALAR.receipt.elapsed;out.sourcePrepMS=SOURCE.prepMS;out.anchors=SOURCE.anchor;out.elapsed=Date.now()-t;console.log(JSON.stringify(out));
if(out.strict==="UNRESOLVED")process.exitCode=2;
