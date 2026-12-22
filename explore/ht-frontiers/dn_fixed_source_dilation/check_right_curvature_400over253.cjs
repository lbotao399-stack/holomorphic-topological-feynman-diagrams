'use strict';
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("exact bank");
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
 const rs=momentsAt(z,d),mu0=MU(z,d,11n,20n),mu1=MU(z,d,11n,16n);
 let lo0=0n,hi0=0n,lo1=0n,hi1=0n,loD=0n,hiD=0n;
 for(let j=0;j<rs.length;j++){
  const [l,h]=rs[j],[a,b]=mu0[j],[c,e]=mu1[j];
  lo0+=l*a;hi0+=h*b;lo1+=l*c;hi1+=h*e;
  const x=c-b,y=e-a;loD+=x*(x>=0n?l:h);hiD+=y*(y>=0n?h:l);
 }
 return [[floor(lo0,S),ceil(hi0,S)],[floor(lo1,S),ceil(hi1,S)],[floor(loD,S),ceil(hiD,S)]];
}

function hessianSource(z,d){
 const rr=momentsAt(z,d),a=253n,b=400n,mu=MU(z,d,a,b),den=a*b*d,den2=den*den;
 const out=[[0n,0n],[0n,0n],[0n,0n]];
 for(let j=0;j<rr.length;j++){
  const n=2n*BigInt(j),[l,h]=rr[j],[u,v]=mu[j],p=n*b*b*d-2n*a*a*z,k=p*p-(n*b*b*d+2n*a*a*z)*b*b*d;
  for(const [i,sc] of [[0,1n],[1,p],[2,k]]){
   const e=sc>=0n?u*sc:v*sc,f=sc>=0n?v*sc:u*sc;
   out[i][0]+=e*(e>=0n?l:h);out[i][1]+=f*(f>=0n?h:l);
  }
 }
 return out.map(([l,h],i)=>{const d=i===0?1n:i===1?den:den2;return [floor(l,d*S),ceil(h,d*S)];});
}
return {hessianSource,S,prepMS,anchor};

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


const td=(v,d=jc(0),e=jc(0))=>[v,d,e],tc=x=>td(jc(x)),tv=x=>td(jv(x));
const tadd=(a,b)=>td(jadd(a[0],b[0]),jadd(a[1],b[1]),jadd(a[2],b[2]));
const tneg=a=>td(jneg(a[0]),jneg(a[1]),jneg(a[2])),tsub=(a,b)=>tadd(a,tneg(b));
const tmul=(a,b)=>td(jmul(a[0],b[0]),jadd(jmul(a[1],b[0]),jmul(a[0],b[1])),jadd(jadd(jmul(a[2],b[0]),jmul(a[0],b[2])),jmul(jc(2),jmul(a[1],b[1]))));
function tinv(a){
 const v=jinv(a[0]),v2=jmul(v,v);
 return td(v,jneg(jmul(v2,a[1])),jsub(jmul(jc(2),jmul(jmul(v2,v),jmul(a[1],a[1]))),jmul(v2,a[2])));
}
function texp(a){const v=jexp(a[0]);return td(v,jneg(jmul(v,a[1])),jmul(v,jsub(jmul(a[1],a[1]),a[2])));}
const tp=(a,n)=>{let v=tc(1);for(let i=0;i<n;i++)v=tmul(v,a);return v;};
const tl=253/400,tu=253/400,T=td(jv(Iv(tl,tu)),jc(1)),T2=tmul(T,T),Tinv2=tinv(T2);
const M=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
function angular(Y,H,S){
 const K=tadd(tc(.25),tmul(T2,Y)),Q=tinv(K),rho=tmul(tadd(tmul(T2,Y),tmul(tc(.25),tmul(S,S))),Q);
 const V=tmul(tc(2),tmul(T,tmul(Y,rho))),E2=texp(tmul(tc(2),V)),C=tmul(tc(.5),tadd(tc(1),E2)),D0=tmul(tc(.5),tsub(tc(1),E2)),G=tadd(tc(1),tmul(T,V));
 const A=tsub(tc(1),H),R=tmul(rho,tadd(tmul(Tinv2,tmul(H,H)),tmul(A,A))),B=tadd(tmul(tadd(tc(1),T2),Y),R),U=tsub(tmul(T,tmul(tsub(B,tc(.5)),C)),tmul(G,D0));
 return tmul(tmul(tc(.25),tmul(Q,tp(tadd(tc(.5),H),4))),tmul(texp(tsub(B,V)),U));
}
function primitive(Y){
 function Phi(t){const x=1/t;let v=x,p=x;for(let j=1;j<=32;j++){p*=-x*x/j;v+=p/(2*j+1);}return v;}
 const i=Iv(1/tu,1/tl),a2=sq(i),a3=V2(a2,i),a5=V2(a3,a2),E=expI(a2);
 const h=td(jv(Iv(Phi(tu),Phi(tl))),jv(V2([-a2[1],-a2[0]],E)),jv(V2(nc(2),V2(S2(a3,a5),E))));
 const am=tsub(tc(1),T),ap=tadd(tc(1),T),s=tmul(am,texp(tmul(tmul(am,am),Y))),p=tmul(ap,texp(tmul(tmul(ap,ap),Y)));
 return tmul(tc(-1/32),tsub(tmul(tc(81),tmul(h,tadd(s,p))),tmul(tv(PHI1),tsub(s,p))));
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

function jpSqrt(a){
 if(a[0][0]<=0)throw Error("sqrt jet not positive");
 const q=[sqt(a[0][0])[0],sqt(a[0][1])[1]],iv=rv(nc(1),q),i3=P2(iv,3);
 return JA(q,V2(nc(.5),V2(a[1],iv)),S2(V2(nc(.5),V2(a[2],iv)),V2(nc(.25),V2(sq(a[1]),i3))));
}
function tsq(a){
 const v=jpSqrt(a[0]),iv=jinv(v),i3=jpow(iv,3);
 return td(v,jmul(jc(.5),jmul(a[1],iv)),jsub(jmul(jc(.5),jmul(a[2],iv)),jmul(jc(.25),jmul(jmul(a[1],a[1]),i3))));
}
function fullAng(R,Y,S){
 const u=tmul(S,tinv(tmul(tc(2),tmul(T,R)))),K=tadd(tc(.25),tmul(T2,Y)),X=tmul(tsq(K),tmul(u,tinv(tsq(tadd(tc(1),tmul(u,u))))));
 return tadd(angular(Y,tadd(tc(.5),X),S),angular(Y,tsub(tc(.5),X),S));
}
function sgrid(r){
 const cut=Math.min(.5,2*tl*r),ss=[0],A=ANG===320?32:24,B=ANG-A;
 for(let i=1;i<=A;i++)ss.push(cut*i/A);for(let i=1;i<=B;i++)ss.push(i===B?1:cut**(1-i/B));
 return ss;
}
function Center(r,ss){
 const R=tc(r),Y=tc(r*r),v=primitive(Y).map(x=>x[0]),bound=[0,0,0];
 for(let i=1;i<ss.length;i++){
  const a=ss[i-1],b=ss[i],h=b-a,m=(a+b)/2;
  const v0=fullAng(R,Y,td(JA(Iv(m,m),Iv(h,h)))),v1=fullAng(R,Y,td(JA(Iv(a,b),Iv(h,h))));
  for(let j=0;j<3;j++){
   const e=V2(Iv(h/24,h/24),nc(M(v1[j][2])))[1];bound[j]+=e;
   v[j]=A2(v[j],A2(V2(Iv(h,h),v0[j][0]),[-e,e]));
  }
 }
 return [v,bound];
}
function Radial(a,b,ss){
 const q=Iv(a,b),R=td(JA(q,q,nc(0))),Y=tmul(R,R);
 let d=primitive(Y);
 for(let i=1;i<ss.length;i++){const a=ss[i-1],b=ss[i];d=tadd(d,tmul(tv(Iv(b-a,b-a)),fullAng(R,Y,tv(Iv(a,b)))));}
 return d;
}
const Start=Date.now(),RHEAD=1/2048,rr=[],Rdata=[];
for(let j=0;j<=36*16;j++){const r=2**(-11+j/36);if(r<24)rr.push(r);}rr.push(24);
let angMax=[0,0,0],radMax=[0,0,0];
for(let i=1;i<rr.length;i++){
 if(Date.now()-Start>390000)throw Error("curvature geometry cap "+i);
 const a=rr[i-1],b=rr[i],m=(a+b)/2,dx=b-a;
 if(b/a>1.02)throw Error("radius ratio guard");
 ANG=m<1/64?320:192;
 const ss=sgrid(m),[v,ae]=Center(m,ss),r=Radial(a,b,ss);
 const d=r.map(x=>rv(x[1],Iv(a,b))),c=r.map(x=>maxabs(rv(x[2],Iv(a*a,b*b))));
 const sigma=P2(Iv(b/a,b/a),8),q=V2(sigma,Iv(dx*dx/12+1e-28,dx*dx/12+1e-28)),e=c.map(x=>V2(nc(x/2),q)[1]);
 for(let j=0;j<3;j++){angMax[j]=Math.max(angMax[j],ae[j]);radMax[j]=Math.max(radMax[j],e[j]);}
 Rdata.push({a,b,m,v,d,e});
}
const rMS=Date.now()-Start;
function Limit(){
 const f=expI(nc(1)),g=expI(Iv(1/(tl*tl),1/(tl*tl))),x=1/tl;let p=x,s=x;
 for(let i=1;i<=32;i++){p*=-x*x/i;s+=p/(2*i+1);}
 const A=V2(nc(-1/32),A2(A2(V2(nc(tl),f),V2(nc(81*tl),g)),A2(V2(nc(162),Iv(s,s)),V2(nc(2*tl),PHI1))));
 const B=V2(nc(-1/32),A2(A2(f,V2(nc(81),g)),V2(nc(2),PHI1)));
 const C=V2(Iv(-81/(16*tl**3),-81/(16*tl**3)),g);
 return [A,B,C];
}
const L=Limit();
function U(z){
 const [h]=radialMom(z,0,RHEAD,RHEAD/2),v=[A2(AB,V2(h,L[0])),V2(h,L[1]),V2(h,L[2])];
 for(const {a,b,m,v:w,d,e} of Rdata){
  const [K0,K1]=radialMom(z,a,b,m);
  for(let j=0;j<3;j++){
   const E=V2(K0,nc(e[j]))[1];v[j]=A2(v[j],A2(A2(V2(K0,w[j]),V2(K1,d[j])),[-E,E]));
  }
 }
 return v;
}
const DZ=1n<<68n,Z=[];
for(let j=0;j<=96*25;j++){const z=2**(-16+j/96);if(z<96)Z.push(BigInt(z*Number(DZ)));}Z.push(96n*DZ);
if(Z[0]*(1n<<16n)!==DZ||Z.at(-1)!==96n*DZ)throw Error("z closure");
for(let i=1;i<Z.length;i++)if(Z[i]<=Z[i-1]||135n*(Z[i]-Z[i-1])>Z[i-1])throw Error("z Simpson guard");
const zstart=Date.now(),S=SOURCE.S;
let nd=0, maxWidth=[0,0];
function node(p,d){
 if(Date.now()-Start>490000)throw Error("point curvature total cap "+nd+" geometry "+rMS);
 nd++;const z=Number(p)/Number(d),m=SOURCE.hessianSource(p,d).map(x=>Iv(Number(x[0])/Number(S),Number(x[1])/Number(S))),u=U(z);
 const a=A2(V2(m[1],u[0]),V2(m[0],u[1]));
 const b=A2(A2(V2(m[2],u[0]),V2(nc(2),V2(m[1],u[1]))),V2(m[0],u[2]));
 maxWidth[0]=Math.max(maxWidth[0],a[1]-a[0]);maxWidth[1]=Math.max(maxWidth[1],b[1]-b[0]);
 return [a,b];
}
let I=[nc(0),nc(0)],prev=node(Z[0],DZ);
for(let i=1;i<Z.length;i++){
 const p=Z[i-1],q=Z[i],h=Iv(Number(q-p)/Number(DZ)/6,Number(q-p)/Number(DZ)/6),m=node(p+q,2n*DZ),v=node(q,DZ);
 for(let j=0;j<2;j++)I[j]=A2(I[j],V2(h,A2(A2(prev[j],v[j]),V2(nc(4),m[j]))));
 prev=v;
}
const pad=[.00093,.083],final=I.map((x,j)=>A2(x,[-pad[j],pad[j]]));
const Fprime=V2(Iv(-tl*tl,-tl*tl),final[0]),Fsecond=A2(V2(Iv(tl**4,tl**4),final[1]),V2(Iv(2*tl**3,2*tl**3),final[0]));
return {rMS,zMS:Date.now()-zstart,nd,rPanels:Rdata.length,angMax,radMax,maxWidth,pad,I,final,Fprime,Fsecond,FsecondSign:Fsecond[0]>0?"POS":Fsecond[1]<0?"NEG":"UNRESOLVED"};

})(SOURCE);
out.scalarMS=SCALAR.receipt.elapsed;out.sourcePrepMS=SOURCE.prepMS;out.anchors=SOURCE.anchor;out.elapsed=Date.now()-t;console.log(JSON.stringify(out));
if(out.FsecondSign==="UNRESOLVED")process.exitCode=2;
