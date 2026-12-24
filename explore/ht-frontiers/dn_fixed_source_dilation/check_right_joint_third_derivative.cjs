'use strict';
console.log(JSON.stringify((()=>{
const H=1n<<384n, abs=x=>x<0n?-x:x,gg=(a,b)=>b?gg(b,a%b):abs(a);
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=gg(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>M(a,R(b[1],b[0])),P=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],mx=(a,b)=>lt(a,b)?b:a,mi=(a,b)=>lt(a,b)?a:b,ab=a=>R(abs(a[0]),a[1]);
const up=(x,q)=>x>=0n?(x+q-1n)/q:-(-x/q),dn=(x,q)=>-up(-x,q),ir=(a)=>[dn(a[0]*H,a[1]),up(a[0]*H,a[1])],upper=a=>up(a[0]*H,a[1]),qfix=x=>R(x,H),cap=(x,y)=>x<y?x:y;
const f=x=>Number(x[0]*1000000n/x[1])/1e6, C=(n,k)=>{let q=1n;for(let j=1;j<=k;j++)q=q*BigInt(n-j+1)/BigInt(j);return q;};
function E(a){ // directed exp(-a), a>=0
 if(a[0]<0n)throw Error("negative Laplace argument");
 if(a[0]>=512n*a[1])return [0n,1n];
 let l=H,u=H,x=H,y=H,q=1024n*a[1];
 for(let n=1;n<=80;n++){const d=BigInt(n)*q;l=dn(l*a[0],d);u=up(u*a[0],d);if(n%2){x-=u;y-=l;}else{x+=l;y+=u;}}
 x--;for(let j=0;j<10;j++){x=dn(x*x,H);y=up(y*y,H);}
 return [x,y];
}
let fac=1n;for(let k=1;k<=81;k++) fac*=BigInt(k);if(H>=2n**81n*fac)throw Error("exp tail");
const tl=R(631,1000),tu=R(127,200),Alo=A(R(1),P(tl,2)),Qhi=D(M(R(2),tu),Alo),q=Qhi;
const odd=[S(R(1),tu),A(R(1),tl)],uMax=[S(R(1),tl),A(R(1),tu)];
const Uglob=[R(16,3),R(37),R(400),R(6532)];
const G=[R(1),D(R(3),tl),D(R(22),P(tl,2)),D(R(250),P(tl,3))];
const HH=[R(9,10),D(R(3,2),tl),D(R(7),P(tl,2)),D(R(57),P(tl,3))];
function polyadd(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>A(a[i]||R(0),b[i]||R(0)));}
const pscale=(a,r)=>a.map(x=>M(x,r));
const z=[];for(let k=0;k<=32;k++)z.push(R(k,4));for(let k=9;k<=16;k++)z.push(R(k));for(let k=18;k<=32;k+=2)z.push(R(k));for(let k=36;k<=64;k+=4)z.push(R(k));for(let k=72;k<=128;k+=8)z.push(R(k));
const Yrows=[],Gglobal=Array(4).fill(0).map(()=>R(0));
const mix=(a,b)=>Array.from({length:4},(_,k)=>a.slice(0,k+1).reduce((p,row,j)=>polyadd(p,pscale(row,M(R(C(k,j)),b[k-j]))),[]));
for(let sig=0;sig<2;sig++){
 const u=uMax[sig],v=odd[sig];
 const EE=[[R(1)],[R(0),M(R(2),u)],[R(0),R(2),M(R(4),P(u,2))],[R(0),R(0),M(R(12),u),M(R(8),P(u,3))]];
 const QQ=[[u],[R(1),M(R(2),P(u,2))],[R(0),M(R(6),u),M(R(4),P(u,3))],[R(0),R(6),M(R(24),P(u,2)),M(R(8),P(u,4))]];
 const gp=mix(EE,G).map(v=>pscale(v,R(14,5))), hp=mix(QQ,HH).map(v=>pscale(v,R(5,4)));
 const eg=[R(1),D(R(3,4),v),D(R(3),P(v,2)),D(R(18),P(v,3))];
 for(let k=0;k<4;k++)Gglobal[k]=A(Gglobal[k],M(R(7,10),eg.slice(0,k+1).reduce((w,x,j)=>A(w,M(R(C(k,j)),M(x,G[k-j]))),R(0))));
 for(let i=0;i<320;i++){
  const r0=R(i,16),r1=R(i+1,16),y=P(r0,2),gu=[],hu=[];
  const ea=E(M(P(v,2),y))[1];
  for(let k=0;k<4;k++){
   const g=gp[k].reduce((w,x,j)=>A(w,M(x,D(S(P(r1,2*j+2),P(r0,2*j+2)),R(j+1)))),R(0));
   const h=hp[k].reduce((w,x,j)=>A(w,M(x,M(R(2,2*j+1),S(P(r1,2*j+1),P(r0,2*j+1))))),R(0));
   gu.push(up(ea*upper(g),H));hu.push(up(ea*upper(h),H));
  }
  Yrows.push({y,gu,hu});
 }
}
function k4(Z,y){return P(D(Z,A(Z,y)),4);}
function kd(z0,z1,y){const z=mi(z1,mx(z0,M(R(4),y)));return D(P(z,4),P(A(z,y),5));}
const radTail=upper(R(1,1000000)); // exact audit below
const Bcoef=R(13,100),y0=R(400),c=A(y0,R(1));let factorial=1n,vt=R(0);
for(let k=0;k<=3;k++){if(k>0)factorial*=BigInt(k);vt=A(vt,D(M(R(C(3,k)*factorial),P(c,3-k)),P(Bcoef,k+1)));}
if(!lt(M(M(R(1000000),vt),qfix(E(M(Bcoef,y0))[1])),R(1,1000000)))throw Error("radial tail");
const ubox=[];
for(let i=1;i<z.length;i++){
 const l=z[i-1],h=z[i],Gsum=[0n,0n,0n,0n],Hsum=[0n,0n,0n,0n];
 const at0=l[0]===0n;
 for(const {y,gu,hu} of Yrows){
  const qh=upper(k4(h,y)),qg=at0?0n:upper(kd(l,h,y));
  for(let k=0;k<4;k++){Gsum[k]+=up(gu[k]*qg,H);Hsum[k]+=up(hu[k]*qh,H);}
 }
 ubox.push(Gsum.map((g,k)=>cap(upper(Uglob[k]),cap(upper(Gglobal[k]),g+radTail+(at0?upper(Gglobal[k]):0n))+Hsum[k]+radTail)));
}
const gamma=[];
for(const l of z){
 const p=M(Alo,l),ee=E(p),G=[];let v=H,w=H,V=H,W=H;
 for(let n=0;n<=96;n++){
  if(n>0){const q=p[1]*BigInt(n);v=dn(v*p[0],q);w=up(w*p[0],q);V+=v;W+=w;}
  G.push([dn(ee[0]*V,H),cap(H,up(ee[1]*W,H))]);
 } gamma.push(G);
}
const X=[R(1)];for(let r=1;r<=96;r++)X.push(M(X[r-1],R(2*r+1,2*(r+4))));
function CA(j){let v=R(0),c=1n,b=1n,n=2*j;for(let k=0;k<=n;k++){v=A(v,M(X[k],R(c*b)));if(k<n){c=c*BigInt(n-k)/BigInt(k+1);b*=-2n;}}return v;}
const beta=Array.from({length:49},(_,j)=>CA(j)),weights=beta.map((c,j)=>upper(D(M(c,P(q,2*j)),Alo)));
const out=[0n,0n,0n,0n];
function score(n,l,h){
 const N=R(n),s=mx(ab(S(D(N,tl),M(R(2),M(tl,l)))),ab(S(D(N,tu),M(R(2),M(tu,h))))),s1=A(D(N,P(tl,2)),M(R(2),h)),s2=D(M(R(2),N),P(tl,3));
 return [R(1),s,A(P(s,2),s1),A(A(P(s,3),M(R(3),M(s,s1))),s2)];
}
for(let i=1;i<z.length;i++){
 const l=z[i-1],h=z[i],u=ubox[i-1];
 for(let j=0;j<=48;j++){
  const n=2*j,dv=score(n,l,h),g0=gamma[i-1][n][1]-gamma[i][n][0],weight=up(weights[j]*(g0<0n?0n:g0),H);
  for(let k=0;k<4;k++){
   let V=0n;for(let d=0;d<=k;d++)V+=C(k,d)*up(upper(dv[d])*u[k-d],H);
   out[k]+=up(weight*V,H);
  }
 }
}
// Outside z=128, all modes; Poisson centered score bounds on t in the local band.
const tailZ=R(128),rate=P(S(R(1),tu),2),Ei=E(M(rate,tailZ))[1],b0=D(R(1),rate),IZ=[];
for(let k=0;k<=3;k++){
 let s=R(0),g=1n;
 for(let j=0;j<=k;j++){if(j)g*=BigInt(j);s=A(s,M(R(C(k,j)*g),M(P(tailZ,k-j),P(b0,j+1))));}
 IZ.push(M(qfix(Ei),s));
}
const MP=[[R(1)],[R(0),R(2)],[R(0),R(6),R(4)],[R(0),R(12),R(36),R(8)]];
const MZ=MP.map(v=>v.reduce((x,a,i)=>A(x,M(a,IZ[i])),R(0)));
for(let k=0;k<4;k++)out[k]+=upper(MZ.slice(0,k+1).reduce((x,a,i)=>A(x,M(R(C(k,i)),M(a,Uglob[k-i]))),R(0)));
// Omitted modes j>=49 on full z ray; use previous gamma score lemma, local t bounds.
const geom=D(R(1),S(R(1),P(q,2)));
function mtail(n){
 const s1=R(11*n,100),s2=R(n+2),gam=R(72,100),bet=R(91,100);
 const A2=A(A(M(gam,R(n)),bet),M(bet,s1)),A3=A(A(M(gam,R(n)),bet),M(M(bet,R(174,100)),s1));
 const Y=D(R(n),P(tl,2)),Z=D(M(R(2),s2),Alo),J=A(Y,Z);
 return [R(1),A2,A(P(A2,2),J),A(A(P(A3,3),M(R(3),M(A2,J))),D(R(2*n),P(tl,3)))];
}
const NM=[];
for(let k=0;k<4;k++){
 let v=Array.from({length:4},(_,j)=>mtail(98+2*j)[k]),s=R(0),j=0;
 while(v.length){s=A(s,M(v[0],M(P(P(q,2),j),P(geom,j+1))));v=v.slice(1).map((x,i)=>S(x,v[i]));j++;}
 NM.push(M(D(M(beta[48],P(q,98)),Alo),s));
}
for(let k=0;k<4;k++)out[k]+=upper(NM.slice(0,k+1).reduce((x,a,i)=>A(x,M(R(C(k,i)),M(a,Uglob[k-i]))),R(0)));
const cap3=out[3], capw=A(A(M(P(tu,6),qfix(out[3])),M(M(R(6),P(tu,5)),qfix(out[2]))),M(M(R(6),P(tu,4)),qfix(out[1])));
if(!lt(capw,R(568))||out[3]>=5581n*H)throw Error('strict local joint envelope cap');
return {zIntervals:z.length-1,rIntervals:Yrows.length/2,caps:out.map(x=>f(qfix(x))),F3:f(capw),local:[f(tl),f(tu)],check2100:lt(capw,R(2100)),sampleU:ubox.filter((_,i)=>[0,3,15,31,47,60].includes(i)).map(a=>a.map(x=>f(qfix(x))))};
})()));
