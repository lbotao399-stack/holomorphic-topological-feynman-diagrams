'use strict';
const e0=2**-49, tiny=2**-100;
const I=x=>[x,x], oL=x=>x-e0*Math.abs(x)-tiny, oU=x=>x+e0*Math.abs(x)+tiny;
const out=(x,y)=>[oL(x),oU(y)], A=(a,b)=>out(a[0]+b[0],a[1]+b[1]), S=(a,b)=>out(a[0]-b[1],a[1]-b[0]), N=a=>[-a[1],-a[0]];
const M=(a,b)=>{let p=a[0]*b[0],q=a[0]*b[1],r=a[1]*b[0],s=a[1]*b[1];return out(Math.min(p,q,r,s),Math.max(p,q,r,s));};
const clip=a=>[Math.max(0,a[0]),Math.max(0,a[1])], unit=a=>[Math.max(0,a[0]),Math.min(1,a[1])];
const Q=a=>a[0]>=0?out(a[0]*a[0],a[1]*a[1]):a[1]<=0?out(a[1]*a[1],a[0]*a[0]):[0,oU(Math.max(a[0]*a[0],a[1]*a[1]))];
const D=(a,b)=>{if(!(b[0]>0))throw Error("den");return M(a,out(1/b[1],1/b[0]));};
const Rt=x=>{const a=Math.sqrt(Math.max(0,x[0])),b=Math.sqrt(x[1]),l=Math.max(0,a*(1-2**-47)-tiny),u=b*(1+2**-47)+tiny;
  const v=l===0?0:oU(l*l);if(v>x[0]&&x[0]>0||oL(u*u)<x[1])throw Error("sqrt certificate");return [l,u];};
const PI=[3.14159265358979,3.14159265358980],SP=Rt(PI),ONE=I(1),Z=I(0),TWO=I(2);
function getPhi(x){
 let t=I(x),f=t,xx=Q(t);
 for(let k=1;k<=36;k++){t=D(M(t,N(xx)),I(k));f=A(f,D(t,I(2*k+1)));}
 return [S(f,D(M(t,xx),I(37*75)))[0],f[1]];
}
const phi1=getPhi(1);
const CE0=new Float64Array(48*4096+1), CE1=new Float64Array(48*4096+1);
{
 // Rigorous endpoint table via alternating Taylor for exp(-1/4096), then exact interval multiplication.
 const D0=4096,z0=I(1/D0);let t=ONE,z=ONE;
 for(let k=1;k<=8;k++){t=D(M(t,N(z0)),I(k));z=A(z,t);}
 const p=[S(z,D(M(t,z0),I(9)))[0],z[1]];
 let a=ONE;
 for(let j=0;j<=48*D0;j++){CE0[j]=a[0];CE1[j]=a[1];a=M(a,p);}
}
function ept(t){
 if(t<=0)return ONE;if(t>=48)return [0,2**-68];
 const i=Math.floor(t*4096),b=t-i/4096,a=[CE0[i],CE1[i]];
 // 0<=b<1/4096 dyadic exact by Sterbenz; alternating degree 2 with sign-known cubic error.
 const bq=Q(I(b)),up=A(S(ONE,I(b)),M(I(.5),bq));
 return M(a,[S(up,D(M(bq,I(b)),I(6)))[0],up[1]]);
}
const ep=t=>[ept(t[1])[0],ept(t[0])[1]];

const zJ=[Z,Z,Z], cJ=a=>[a,Z,Z],kJ=x=>cJ(I(x));
const aJ=(a,b)=>a.map((r,i)=>A(r,b[i])),sJ=(a,b)=>a.map((r,i)=>S(r,b[i]));
const mJ=(a,b)=>[M(a[0],b[0]),A(M(a[1],b[0]),M(a[0],b[1])),A(M(a[2],b[0]),M(a[0],b[2]))];
const qJ=a=>[Q(a[0]),M(TWO,M(a[0],a[1])),M(TWO,M(a[0],a[2]))];
const dJ=(a,b)=>{let v=D(a[0],b[0]);return [v,D(S(a[1],M(v,b[1])),b[0]),D(S(a[2],M(v,b[2])),b[0])];};
const eJ=a=>{const r=ep(a[0]);return [r,M(N(r),a[1]),M(N(r),a[2])];};
const pJ=a=>[clip(a[0]),a[1],a[2]],uJ=a=>[unit(a[0]),a[1],a[2]];
function angularAD(W,NX=64,ord=3){
 const WW=cJ(W), W2=qJ(WW),PR=aJ(kJ(1),W2),cells=[],dx=1/NX,xcut=1/64;
 function form(chart,a,b){
  const u=[a,ONE,Z],x=[b,Z,ONE],p=chart?u:mJ(u,x),h=chart?mJ(u,x):u,p2=qJ(p),hp=uJ(sJ(kJ(1),qJ(h))),
   dr=aJ(kJ(1),p2),dr2=qJ(dr),L=pJ(chart?dJ(hp,mJ(qJ(x),dr2)):dJ(mJ(qJ(x),hp),dr2)),
   theta0=uJ(dJ(p2,dr)),jac=mJ(kJ(.5),dJ(u,dr));
  let tot=Array(ord+1).fill(zJ);
  for(const th of [theta0,uJ(sJ(kJ(1),theta0))]){
   const an=mJ(hp,qJ(th)),bn=mJ(hp,qJ(uJ(sJ(kJ(1),th)))),H=mJ(qJ(qJ(aJ(kJ(.5),th))),jac),e2=mJ(kJ(2),aJ(L,an));
   for(const sig of [-1,1]){
    const tmp=sig<0?aJ(qJ(sJ(WW,kJ(1))),mJ(kJ(2),mJ(WW,qJ(h)))):aJ(PR,mJ(kJ(2),mJ(WW,hp)));
    const E=pJ(aJ(mJ(tmp,L),aJ(mJ(W2,an),bn)));
    const e1=pJ(mJ(kJ(2),aJ(mJ(L,aJ(WW,mJ(kJ(sig),hp))),mJ(WW,an))));
    const F=sJ(aJ(E,mJ(kJ(sig),WW)),kJ(.5)),B=mJ(H,eJ(E));
    const F1=sJ(aJ(e1,kJ(sig)),mJ(F,e1)),F2=sJ(aJ(mJ(sJ(F,kJ(2)),qJ(e1)),mJ(sJ(kJ(1),F),e2)),mJ(kJ(2*sig),e1));
    const F3=ord===3?aJ(aJ(mJ(sJ(kJ(3),F),mJ(qJ(e1),e1)),mJ(kJ(3),mJ(sJ(F,kJ(2)),mJ(e1,e2)))),mJ(kJ(3*sig),sJ(qJ(e1),e2))):zJ;

    tot=tot.map((z,i)=>aJ(z,mJ(B,[F,F1,F2,F3][i])));
   }
  }
  return [L,tot];
 }
 for(let chart=0;chart<=1;chart++){
  const beg=chart?xcut:0,stp=(1-beg)/NX,ar=out(stp*dx,stp*dx);
  for(let i=0;i<NX;i++)for(let j=0;j<NX;j++){
   const aa=unit(out(i/NX,(i+1)/NX)),bb=unit(out(beg+stp*j,beg+stp*(j+1))),
    ca=out((i+.5)/NX,(i+.5)/NX),cb=out(beg+stp*(j+.5),beg+stp*(j+.5));
   cells.push([...form(chart,aa,bb),...form(chart,ca,cb),ar,out(stp,stp)]);
  }
 }
 return cells;
}
function makePanel(W,NX=64,ord=3){
 const W2=Q(W),ew=ep(W2),PH=[[getPhi(W[0])[0],getPhi(W[1])[1]],ew,M(I(-2),M(W,ew)),M(S(M(I(4),W2),I(2)),ew)];
 const cells=angularAD(W,NX,ord),CD=M(I(227/512),PI);
 const dl=out(1/(8*NX),1/(8*NX));
 function integrate(V,primitiveOnly=false){
   // Rows are w-derivative, columns are v-derivative.
   const acc=Array.from({length:ord+1},()=>[Z,Z,Z]);acc[0][0]=CD;
   for(const sg of [-1,1]){
     const n=A(W,I(sg)),n2=Q(n),G=A(V,n2),gi=D(ONE,G),g0=Rt(gi),n3=M(n,n2);
     const cg=A(M(I(81),PH[0]),M(I(sg),phi1)),cp=M(I(81),PH[1]),cpp=M(I(81),PH[2]),cppp=M(I(81),PH[3]),fac=M(I(-1/64),SP);
     for(let k=0;k<3;k++){
       const pow=(b,k)=>k===0?ONE:k===1?b:Q(b),g=M(g0,pow(gi,k));
       const cf=(a)=>k===0?1:k===1?-a:a*(a+1);
       const J0=M(I(cf(.5)),g),J1=M(I(cf(1.5)),M(g,gi)),J2=M(I(cf(2.5)),M(g,Q(gi)));
       const f=M(n,J0), NN=Q(n), VV=V;
       const FW=[VV,S(NN,M(I(.5),VV)),S(M(I(.75),VV),M(I(3),NN))],
             FWW=[VV,S(NN,M(I(1.5),VV)),S(M(I(3.75),VV),M(I(5),NN))];
       const fw=M(FW[k],M(g,gi)),fww=M(M(I(-3),n),M(FWW[k],M(g,Q(gi))));


       acc[0][k]=A(acc[0][k],M(fac,M(cg,f)));
       acc[1][k]=A(acc[1][k],M(fac,A(M(cp,f),M(cg,fw))));
       acc[2][k]=A(acc[2][k],M(fac,A(A(M(cpp,f),M(TWO,M(cp,fw))),M(cg,fww))));
       if(ord===3){
       const PP=M(I(3),M(VV,S(M(I(4),NN),VV))),P1=S(M(I(12),NN),M(I(6),VV)),P2=I(-6);
       const V3=[PP,S(M(P1,G),M(I(3.5),PP)),A(S(M(P2,Q(G)),M(I(7),M(P1,G))),M(I(63/4),PP))];
       const fwww=M(M(g,M(gi,Q(gi))),V3[k]);

       const t3=A(A(M(cppp,f),M(I(3),M(cpp,fw))),A(M(I(3),M(cp,fww)),M(cg,fwww)));
       acc[3][k]=A(acc[3][k],M(fac,t3));
       }
     }
   }

   if(primitiveOnly)return acc;
   for(const [L,F,LC,FC,ar,dx2] of cells){
     const el=ep(M(V,L[0])),ec=ep(M(V,LC[0])),power=[ONE,N(L[0]),Q(L[0])],P0=[ONE,N(LC[0]),Q(LC[0])];
     const dv=[N(V),N(A(ONE,M(V,power[1]))),S(M(I(-2),power[1]),M(V,power[2]))];
     const dr=D(dx2,I(8)), dl2=dl;
     for(let i=0;i<=ord;i++)for(let k=0;k<3;k++){
      const [fv,fu,fx]=F[i],pc=FC[i][0],M0=M(ec,M(P0[k],pc)),raw=M(el,M(power[k],fv));
      const du=M(el,A(M(power[k],fu),M(dv[k],M(L[1],fv)))),dx=M(el,A(M(power[k],fx),M(dv[k],M(L[2],fv))));
      const pad=A(M(dl2,I(oU(du[1]-du[0]))),M(dr,I(oU(dx[1]-dx[0]))))[1],
        cen=out(M0[0]-pad,M0[1]+pad),tight=[Math.max(raw[0],cen[0]),Math.min(raw[1],cen[1])];
      if(tight[0]>tight[1])throw Error("center / whole cell disjoint");
      acc[i][k]=A(acc[i][k],M(ar,tight));
     }
   }
   // x<=1/64 in h=px chart: bounded L^k exp(-E/4)<=100 for k<=2,
   // and E/4>(9/16)^2*3*4096/64>60, leaving negligible uniform remainder.
   return acc.map(row=>row.map(a=>A(a,[-1e-18,1e-18])));

 }

 return {integrate,cellCount:cells.length};
}

function primitiveAlternative(W,V){
 const w2=Q(W),ew=ep(w2),Phi=[[getPhi(W[0])[0],getPhi(W[1])[1]],ew,M(I(-2),M(W,ew)),M(S(M(I(4),w2),I(2)),ew)];
 const SqrtPi=Rt(PI), result=Array.from({length:4},()=>[Z,Z,Z]), factor=M(I(-1/64),SqrtPi);
 result[0][0]=M(I(227/512),PI);
 const cn=[[1],[1,1],[1,2,1],[1,3,3,1]];
 for(const s of [-1,1]){
  const v=A(W,I(s)),x=Q(v),G=A(V,x),gi=D(ONE,G),root=Rt(gi),g=[root];
  for(let t=1;t<7;t++)g.push(M(g.at(-1),gi));
  const L=[
   [[v,0]],
   [[ONE,0],[N(x),1]],
   [[M(I(-3),v),1],[M(I(3),M(x,v)),2]],
   [[I(-3),1],[M(I(18),x),2],[M(I(-15),Q(x)),3]]
  ];
  const C=Phi.map((a,j)=>j===0?A(M(I(81),a),M(I(s),phi1)):M(I(81),a));
  for(let r=0;r<=3;r++)for(let k=0;k<=2;k++){
   let z=Z;
   for(let i=0;i<=r;i++){
    let f=Z;
    for(const [c,p] of L[i]){
     const l=p+.5, a=k===0?1:k===1?-l:l*(l+1);
     f=A(f,M(M(c,I(a)),g[p+k]));
    }
    z=A(z,M(I(cn[r][i]),M(C[r-i],f)));
   }
   result[r][k]=A(result[r][k],M(factor,z));
  }
 }
 return result;
}
function exactPrimitivePolynomials(){
 // Scaled by 4 common denominator, basis [x²,xv,v²], x=nu², G=x+v.
 const G2=[1n,2n,1n],xG=[1n,1n,0n],x2=[1n,0n,0n],
  Q0=[0n,12n,-3n],QpG=[12n,6n,-6n];
 const L=[[-12n,72n,-60n],[18n,-180n,210n],[-45n,630n,-945n]],
  RR=[Q0.map(x=>4n*x),QpG.map((x,i)=>4n*x-14n*Q0[i]),G2.map((x,i)=>-24n*x-28n*QpG[i]+63n*Q0[i])];
 for(let k=0;k<3;k++)for(let i=0;i<3;i++)if(L[k][0]*G2[i]+L[k][1]*xG[i]+L[k][2]*x2[i]!==RR[k][i])throw Error("primitive analytic polynomial parity");
}
exactPrimitivePolynomials();
function primitiveFixtures(){
 let count=0,w0Third=null;
 for(const w of [25/16,500/313])for(const v of [0,.5,2,128]){
  const W=out(w,w),V=I(v),newer=makePanel(W,1).integrate(V,true),alt=primitiveAlternative(W,V);
  for(let r=0;r<4;r++)for(let k=0;k<3;k++){
   const a=newer[r][k],b=alt[r][k];
   if(a[0]>b[1]||b[0]>a[1])throw Error("independent primitive Jet mismatch "+[w,v,r,k]);
   if(v===0&&r===3&&k===0){if(a[1]>=0||b[1]>=0)throw Error("nonzero primitive W3");if(w===25/16)w0Third=[a,b];}
   count++;
  }
 }
 return {count,w0Third};
}
const primalCheck=primitiveFixtures();
module.exports={makePanel,I,A,S,M,D,out};
{
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("bank");
const start=Date.now();const result=((BANK,angular)=>{
const H=1n<<144n,F=(p,q)=>p>=0n?p/q:-((-p+q-1n)/q),C=(p,q)=>-F(-p,q),R=(p,q)=>[F(p*H,q),C(p*H,q)],M=(a,b)=>{
 const p=a.flatMap(x=>b.map(y=>x*y)),l=p.reduce((x,y)=>x<y?x:y),h=p.reduce((x,y)=>x>y?x:y);return [F(l,H),C(h,H)];};
const A=(x,y)=>[x[0]+y[0],x[1]+y[1]],N=x=>[-x[1],-x[0]],S=(x,y)=>A(x,N(y)),mulN=(x,k)=>k>=0n?[x[0]*k,x[1]*k]:[x[1]*k,x[0]*k];
const inv=x=>{if(x[0]<=0n)throw Error("den");return [F(H*H,x[1]),C(H*H,x[0])];},D=(a,b)=>M(a,inv(b));const I=n=>[BigInt(n)*H,BigInt(n)*H];
function rootFloor(x){let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));if(x<=1n)return x;for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b;}}
function sqrt(a){return [rootFloor(a[0]*H),rootFloor(a[1]*H)+1n];}
function pow(x,n){let a=I(1),b=x;while(n>0){if(n%2)a=M(a,b);n=Math.floor(n/2);if(n>0)b=M(b,b);}return a;}
const Cn=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
function seq(k,seed,d0){
 const rows=[null,{v:seed,D:d0}];
 for(let m=1;m<=112;m++){
  const {v,D}=rows[m],a=Array(v.length+1).fill(0n);
  for(let j=0;j<a.length;j++)a[j]=BigInt(2*m+j)*(v[j]||0n)+BigInt(m-k+j-2)*(v[j-1]||0n);
  while(a.length>1&&a.at(-1)===0n)a.pop();
  if(a.some(x=>x<0n))throw Error("positive rational recurrence guard");
  rows.push({v:a,D:BigInt(2*(m+k))*D});
 }
 return rows;
}
const h=seq(0,[1n],1n),bb=seq(0,[0n,2n,1n],1n),d1=seq(1,[0n,1n],1n),d2=seq(2,[0n,1n,4n],4n);
let rowChecks=0;
for(let m=1;m<=106;m++){
 for(let j=0;j<=m+1;j++)if((h[m].v[j]||0n)+(bb[m].v[j]||0n)!==Cn(m+1,j)*h[m].D)throw Error("B complement");
 for(let k=1;k<=2;k++){
  const v=k===1?d1[m]:d2[m],den=h.slice(m,m+k+1).reduce((x,y)=>x*y.D,1n);
  for(let l=0;l<=m+k+1;l++){
   let s=0n;
   for(let j=0;j<=k;j++){
    const q=h[m+j],t=q.v.reduce((a,b,i)=>a+b*Cn(k-j,l-i),0n);
    s+= (j%2?-1n:1n)*Cn(k,j)*t*(den/q.D);
   }
   if(s*v.D!==(v.v[l]||0n)*den)throw Error("D finite differences");
  }
 }
 rowChecks++;
}
function rationalFunction(row,degree,box){
 let value=I(0);
 for(let j=row.v.length-1;j>=0;j--)value=A(R(row.v[j],row.D),M(value,box));
 return D(value,pow(A(I(1),box),degree));
}
function pinMass(row){
 const {v,D:den,N}=row,d=v.length-1,BD=BigInt(d+1),n=96n,xx=n*n;
 let lo=0n,hi=0n;const cu=[[0n,0n]];
 for(let j=0;j<=d;j++){const [a,b]=R(v[j]*N,den*BD);lo+=a;hi+=b;cu.push([lo,hi]);}
 function cdf(p,q){
  if(!p)return I(0);if(p===q)return cu[d+1];
  let m=(BD+1n)*p/q;if(m>BD)m=BD;
  let l=0n,h=0n,L=0n,U=0n;
  function E(i,a,b){l+=a;h+=b;L+=a*cu[Number(i)][0];U+=b*cu[Number(i)][1];}
  E(m,H,H);for(let i=m,a=H,b=H;i>0n;){
   const X=i*(q-p),Y=(BD-i+1n)*p;if(X>Y)throw Error("cdf left");
   a=F(a*X,Y);b=C(b*X,Y);i--;E(i,a,b);
  }
  for(let i=m,a=H,b=H;i<BD;){
   const X=(BD-i)*p,Y=(i+1n)*(q-p);if(X>Y)throw Error("cdf right");
   a=F(a*X,Y);b=C(b*X,Y);i++;E(i,a,b);
  }
  return [F(L,h),C(U,l)];
 }
 const v0=Array.from({length:97},(_,i)=>cdf(BigInt(i*i),xx));
 return Array.from({length:96},(_,i)=>{const b=S(v0[i+1],v0[i]);return [b[0]<0n?0n:b[0],b[1]];});
}



const pow0=pow,U=(a,b)=>[a[0],b[1]],one=I(1),two=I(2),zero=I(0),exact=x=>[x,x];
const pos=x=>[x[0]<0n?0n:x[0],x[1]],ns=128;
const panelIndex=Number(process.argv[3]??0);if(!Number.isInteger(panelIndex)||panelIndex<0||panelIndex>7)throw Error("panel index");
const width0=R(25n,16n),deltaW=M(S(R(500n,313n),width0),R(1n,8n)),w0=A(width0,M(I(panelIndex),deltaW)),w1=A(width0,M(I(panelIndex+1),deltaW)),w=U(w0,w1),x=pow(w,2),d=A(one,x),iw=inv(w),d0=R(89n,25n),x0=R(64n,25n),c0=R(64n,89n),q0=R(80n,89n);

const ve0=[0,.03125,.0625,.09375,.125,.1875,.25,.3125,.375,.4375,.5,.625,.75,.875,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5,6,7,8,10,12,14,16,20,24,28,32,40,48,56,64,80,96,128,160,192,256,320,384,480,576];
const ve=ve0.flatMap((v,i)=>{const u=ve0[i+1];return u!==undefined&&v>=3/32&&u<=8?[v,(v+u)/2]:[v];});
const refs=ve.map(v=>{const a=25n*BigInt(v*64),b=89n*64n;return [a,a+b];});
const xW=x;
const vdata=ve.slice(0,-1).map((v,i)=>{
 const uL=R(...refs[i]),uR=R(...refs[i+1]),uC=M(R(1n,2n),A(uL,uR)),uW=U(uL,uR);
 return {uL,uR,uC,uW,vm:D(M(d0,uC),S(one,uC)),vv:U(R(BigInt(v*64),64n),R(BigInt(ve[i+1]*64),64n)),i};
});
function moments(n,b0){
 const [p,q]=refs[b0], [p1,q1]=refs[b0+1];
 return Array.from({length:3},(_,k)=>{
  const b=4+k,B=n+4+k;
  function tail(p,q){let t=0n;for(let j=0;j<b;j++)t+=Cn(B,j)*p**BigInt(j)*(q-p)**BigInt(B-j);return [t,q**BigInt(B)];}
  const [a,b0]=tail(p,q),[c,d0]=tail(p1,q1);let num=a*d0-b0*c,den=b0*d0;
  for(let i=0;i<k;i++){num*=BigInt(4+i);den*=BigInt(n+5+i);}
  return R(num,den);
 });
}
function jetsFromRows(q,m,h){
 let J=[];
 const sq=pow(q,2);
 J.push([h[0],M(M(I(-m),q),h[1]),M(sq,S(M(I(2*m),h[1]),M(I(m*(m+1)),h[2])))]);
 for(let k=1;k<=3;k++)
  J.push([h[k],M(q,A(M(I(-k),h[k]),M(I(m+k),h[k+1]))),
   M(sq,A(S(M(I(k*(k+1)),h[k]),M(I(2*(k+1)*(m+k)),h[k+1])),M(I((m+k)*(m+k+1)),h[k+2])))]);
 return J;
}
const Cst=a=>[a,zero,zero],jS=(a,b)=>a.map((x,i)=>S(x,b[i])),jA=(a,b)=>a.map((x,i)=>A(x,b[i]));
const jM=(a,b)=>[M(a[0],b[0]),A(M(a[0],b[1]),M(a[1],b[0])),A(A(M(a[0],b[2]),M(a[2],b[0])),M(two,M(a[1],b[1])))];
const jsc=(a,b)=>a.map(v=>M(v,b));
function zplus(a,b,c,z){return jA(Cst(I(a)),jM(z,jA(Cst(I(b)),jsc(z,I(c)))));}
function lratio(n,V,x,d){
 const wt=pow(D(x,x0),(n+2)/2),q=inv(A(d,V)),qq0=inv(A(d0,V));
 const r=M(wt,pow(D(A(d0,V),A(d,V)),n+5));
 const s=M(I(n+5),S(qq0,q)),sp=M(I(n+5),S(pow(q,2),pow(qq0,2)));
 return [r,M(r,s),M(r,A(pow(s,2),sp))];
}
function compose(joe,U){
 const invu=inv(S(one,U)),p=M(d0,pow(invu,2)),pp=M(two,M(d0,pow(invu,3))),p2=pow(p,2);
 return [joe[0],M(joe[1],p),A(M(joe[2],p2),M(joe[1],pp))];
}

// seq stores the seed at index 1, but recurrence parameters must start at actual m=5.
function higher(k,seed,den){
 const R=Array(5).fill(null);R.push({v:seed,D:den});
 for(let m=5;m<=105;m++){
  const {v,D}=R[m],a=Array(v.length+1).fill(0n);
  for(let j=0;j<a.length;j++)a[j]=BigInt(2*m+j)*(v[j]||0n)+BigInt(m-k+j-2)*(v[j-1]||0n);
  while(a.at(-1)===0n)a.pop();
  if(a.some(x=>x<0n))throw Error("positive row");
  R.push({v:a,D:D*BigInt(2*(m+k))});
 }
 return R;
}
const d3=higher(3,[0n,9n,81n,258n,162n,45n,5n],1024n),d4=higher(4,[0n,45n,450n,1827n,3420n,1827n,450n,45n],16384n),d5=higher(5,[0n,35n,385n,1815n,4565n,5929n,2739n,605n,55n],32768n),d6=higher(6,[0n,63n,756n,4004n,12012n,21450n,21164n,8580n,1716n,143n],131072n),rows=[bb,d1,d2,d3,d4,d5,d6];
let higherParity=0;
for(let m=5;m<=105;m++)for(let k=3;k<=6;k++){
 const rr=rows[k][m],den=h.slice(m,m+k+1).reduce((acc,cur)=>acc*cur.D,1n);
 for(let l=0;l<=m+k+1;l++){
  let t=0n;for(let i=0;i<=k;i++){const v=h[m+i];t+=(i%2?-1n:1n)*Cn(k,i)*(den/v.D)*v.v.reduce((s,c,j)=>s+c*Cn(k-i,l-j),0n);}
  if(t*rr.D!==(rr.v[l]||0n)*den)throw Error("higher finite difference parity");
 }
 higherParity++;
}


function shiftRow(row,k){
 const d=row.v.length-1,v=Array(d+k+1).fill(0n);let D=row.D;
 for(let r=0;r<k;r++)D*=BigInt(d+r+1);
 for(let j=0;j<=d;j++){
  let x=row.v[j];
  for(let r=0;r<k;r++)x*=BigInt(j+r+1);
  v[j+k]=x;
 }
 return {v,D,N:row.N};
}
const mesh=[];
for(let octave=12;octave>=1;octave--)for(let q=16;q<32;q++)mesh.push(BigInt(q)*H/(16n<<BigInt(octave)));
mesh.push(H);
const widthMesh=mesh.slice(0,-1).map((u,i)=>mesh[i+1]-u);
const meshDelta=widthMesh.map((v,i)=>{
 const dx=R(v,mesh[i]),sq=pow(dx,2),sup=R(mesh[i+1],mesh[i]);
 return M(sq,sup);
});
function pinTable(m){
 return mesh.map(u=>rows.map((r,k)=>rationalFunction(r[m],m+k+1,exact(u))));
}
function lookup(b,m,G){
 let lo=b[0],hi=b[1], out=[];
 function merge(v){
   if(!out.length){out=v;return;}
   out=out.map((a,k)=>[a[0]<v[k][0]?a[0]:v[k][0],a[1]>v[k][1]?a[1]:v[k][1]]);
 }
 if(lo<mesh[0]){
  const zz=hi<mesh[0]?hi:mesh[0];
  merge(rows.map((r,k)=>rationalFunction(r[m],m+k+1,[lo,zz])).map(pos));
  if(hi<=mesh[0])return out;
  lo=mesh[0];
 }
 let l=0,h=mesh.length-1;while(h-l>1){const j=(l+h)>>1;if(mesh[j]<=lo)l=j;else h=j;}
 if(hi>H)throw Error("scalar domain");
 for(let j=l;mesh[j]<hi||j===l;j++){
  if(j>=widthMesh.length)throw Error("end lookup");
  const a=lo>mesh[j]?lo:mesh[j],b=hi<mesh[j+1]?hi:mesh[j+1],d=widthMesh[j],
   t0=R(a-mesh[j],d),t1=R(b-mesh[j],d);
  const row=G[j].map((x,k)=>{
   const y=G[j+1][k],c=t=>A(M(S(one,t),x),M(t,y)),
    p=c(t0),q=c(t1),v=[p[0]<q[0]?p[0]:q[0],p[1]>q[1]?p[1]:q[1]],err=M(meshDelta[j],x);
   return pos(A(v,[-M(R(3n,2n),err)[1],M(R(3n,16n),err)[1]]));
  });
  merge(row);if(hi<=mesh[j+1])break;
 }
 return out;
}
const Xrows=Array.from({length:96},(_,i)=>{
 const a=R(BigInt(i*i),9216n),b=R(BigInt((i+1)**2),9216n),c0=M(R(1n,2n),A(a,b)),sq=sqrt(c0);
 return {a,b,c:c0,sq};
});
function pinMoments(row){
 const r0=pinMass(row), r1=pinMass(shiftRow(row,1)),r2=pinMass(shiftRow(row,2));
 return Xrows.map(({a,b,c,sq},i)=>{
  const m0=r0[i],m1=S(r1[i],M(c,m0)),m2=pos(A(S(r2[i],M(two,M(c,r1[i]))),M(pow(c,2),m0)));
  if(i===0)return {a,b,c,sq,m0};
  const xa=pow(D(c,a),2),xb=D(b,c),mx=xa[1]>xb[1]?xa:xb,ee=M(R(1n,2n),M(m2,D(mx,pow(a,2))));
  return {a,b,c,sq,m0,mu1:D(m1,c),aa:M(R(5n,12n),ee),bb:M(R(15n,4n),ee)};
 });
}
function pinVector(m,mass,delta,V,G){
 const vv0=exact(V[0]),vv1=exact(V[1]),xl=exact(x[0]),xu=exact(x[1]),dl=U(D(xl,A(A(one,xl),vv1)),D(xu,A(A(one,xu),vv0))),sc=sqrt(pos(dl));
 let z=[delta,zero,zero,zero,zero,zero];
 for(let i=0;i<96;i++){
  const {a,b,c,sq,m0,mu1,aa,bb}=mass[i];
  if(i<=1){
    const complete=lookup(M(sc,sqrt(U(a,b))),m,G);
    for(let k=0;k<6;k++)z[k]=A(z[k],M(m0,complete[k]));
    continue;
  }
  const vv=lookup(M(sc,sq),m,G);
  for(let k=0;k<6;k++){
   const d=k===0?M(I(m),vv[1]):S(M(I(k),vv[k]),M(I(m+k),vv[k+1])),
    main=A(M(m0,vv[k]),M(mu1,d)),err=[-M(aa,vv[k])[1],M(bb,vv[k])[1]];
   z[k]=A(z[k],pos(A(main,err)));
  }
 }
 return z;
}

const ai=angular.I,aa0=angular.A,as0=angular.S,am0=angular.M,ad0=angular.D,ao0=angular.out;
const Hf=Number(H),xFloat=b=>ao0(Number(b[0])/Hf,Number(b[1])/Hf),clipF=b=>[Math.max(0,b[0]),Math.max(0,b[1])];
const codec=new DataView(new ArrayBuffer(8)),mask=(1n<<52n)-1n;
function fpToFixed(x,dir){
 if(!Number.isFinite(x))throw Error("nonfinite pin transport");
 codec.setFloat64(0,x,false);const z=codec.getBigUint64(0,false),sg=(z>>63n)?-1n:1n,e=Number((z>>52n)&2047n),
  m=(z&mask)+(e===0?0n:(1n<<52n)),sh=(e===0?-1074:e-1075)+144;
 if(sh>=0)return sg*(m<<BigInt(sh));
 return dir===0?F(sg*m,1n<<BigInt(-sh)):C(sg*m,1n<<BigInt(-sh));
}
const fixedBox=b=>[fpToFixed(b[0],0),fpToFixed(b[1],1)];
const meshF=mesh.map(x=>Number(x)/Hf), stepF=widthMesh.map(x=>Number(x)/Hf), errF=meshDelta.map(xFloat);
function lookupF(b,m,G){
 let lo=Math.max(0,b[0]),hi=b[1],out=[];
 const merge=z=>{out=out.length?out.map((v,k)=>[Math.min(v[0],z[k][0]),Math.max(v[1],z[k][1])]):z;};
 if(lo<meshF[0]){
  merge(rows.map((r,k)=>clipF(xFloat(rationalFunction(r[m],m+k+1,fixedBox([lo,Math.min(hi,meshF[0])]))))));
  if(hi<=meshF[0])return out;
  lo=meshF[0];
 }
 if(hi>1)throw Error("pin floating table domain");
 let loI=0,hiI=meshF.length-1;while(hiI-loI>1){const j=(loI+hiI)>>1;if(meshF[j]<=lo)loI=j;else hiI=j;}
 for(let j=loI;meshF[j]<hi||j===loI;j++){
  if(j>=stepF.length)throw Error("pin segment");
  const a=Math.max(lo,meshF[j]),b=Math.min(hi,meshF[j+1]),d=stepF[j],
       t0=ad0(as0(ai(a),ai(meshF[j])),ai(d)),t1=ad0(as0(ai(b),ai(meshF[j])),ai(d));
  const segment=G[j].map((x,k)=>{
   const y=G[j+1][k], f=t=>aa0(am0(as0(ai(1),t),x),am0(t,y)),left=f(t0),right=f(t1),er=am0(errF[j],x),
      whole=[Math.min(left[0],right[0]),Math.max(left[1],right[1])];
   return clipF(aa0(whole,[-am0(ai(1.5),er)[1],am0(ai(.1875),er)[1]]));
  });
  merge(segment);if(hi<=meshF[j+1])break;
 }
 return out;
}
function floatsPin(m,mass,delta,V,G,x=xW){
 const vv0=exact(V[0]),vv1=exact(V[1]),xl=exact(x[0]),xu=exact(x[1]),dl=U(D(xl,A(A(one,xl),vv1)),D(xu,A(A(one,xu),vv0))),sc=clipF(xFloat(sqrt(pos(dl))));
 let z=[xFloat(delta),ai(0),ai(0),ai(0),ai(0),ai(0)];
 for(let i=0;i<96;i++){
  const {sq,m0,mu1,aa,bb,wider}=mass[i];
  if(i<=1){
   const B=lookupF(am0(sc,wider),m,G);
   for(let k=0;k<6;k++)z[k]=aa0(z[k],am0(m0,B[k]));
   continue;
  }
  const v=lookupF(am0(sc,sq),m,G);
  for(let k=0;k<6;k++){
   const d=k===0?am0(ai(m),v[1]):as0(am0(ai(k),v[k]),am0(ai(m+k),v[k+1])),
      core=aa0(am0(m0,v[k]),am0(mu1,d)),error=[-am0(aa,v[k])[1],am0(bb,v[k])[1]];
   z[k]=aa0(z[k],clipF(aa0(core,error)));
  }
 }
 return z.map(v=>fixedBox(clipF(v)));
}
function massFloat(ma){return ma.map(({a,b,sq,m0,mu1,aa,bb},i)=>i<=1?
 {wider:clipF(xFloat(sqrt(U(a,b)))),m0:xFloat(m0)}:
 {sq:xFloat(sq),m0:xFloat(m0),mu1:xFloat(mu1),aa:xFloat(aa),bb:xFloat(bb)});}
let anchors=0;

function mkpoly(n){
 const all=[[[1]]];
 function add(y,p,k,t){for(let i=0;i<p.length;i++)y[i+k]=(y[i+k]||0)+t*p[i];}
 for(let r=0;r<3;r++){
  const a=all[r],b=Array.from({length:r+2},()=>Array(r+2).fill(0));
  for(let j=0;j<=r;j++){
   add(b[j],a[j],0,n+2-r+2*j);add(b[j],a[j],1,-2*(n+5)-2*j);
   for(let k=1;k<a[j].length;k++){b[j][k]+=2*k*a[j][k];b[j][k+1]-=2*k*a[j][k];}
   add(b[j+1],a[j],0,j===0?2:-2);add(b[j+1],a[j],1,j===0?-2:2);
  }
  all.push(b);
 }
 const q=[[ (n+1)*(n+2),-2*(n+5)*(2*n+5),4*(n+5)*(n+6)],
  [2*(2*n+5),-2*(6*n+29),8*(n+6)],[-4,8,-4]];
 if(q.some((row,i)=>row.some((v,k)=>v!==all[2][i][k])))throw Error("integer width recurrence parity "+n);
 return all;
}
function polysJet(p,z){
 let R0=Cst(zero);
 for(let i=p.length-1;i>=0;i--)R0=jA(Cst(I(p[i])),jM(R0,z));
 return R0;
}
function sourceAt(n,mass,delta,V,U,G,WW,P,ord){
 const m=n+5,x=pow(WW,2),d=A(one,x),iw=inv(WW),q=inv(A(d,V)),z0=M(x,q),z=[z0,M(N(z0),q),M(two,M(z0,pow(q,2)))];
 const latent=jetsFromRows(q,m,floatsPin(m,mass,delta,V,G,x));
 let fact=1;
 for(let k=1;k<latent.length;k++){fact*=m+k-1;latent[k]=jsc(latent[k],I(fact));}
 const r=lratio(n,V,x,d);
 return P.slice(0,ord+1).map((rows,i)=>{
  const f=rows.reduce((a,b,j)=>jA(a,jM(polysJet(b,z),latent[j])),Cst(zero));
  return compose(jM(jsc(f,pow(iw,i)),r),U);
 });
}

const wm=M(R(1n,2n),A(w0,w1)), blank=()=>[zero,zero,zero,zero],mkTable=()=>vdata.map(()=>({a0:blank(),a1:blank(),rem:[blank(),blank(),blank(),blank()]})),
 Table=[mkTable(),mkTable()],cap=Date.now()+Number(process.env.JOINT_CAP_MS??140000);
for(let j=0;j<BANK.length;j++){
 if(Date.now()>cap)throw Error("mode cap "+j);
 const n=2*j,a=BANK[j],mass=pinMoments({v:a[0].map(BigInt),D:BigInt(a[1]),N:BigInt(a[2])}),delta=R(BigInt(a[3][0]),BigInt(a[3][1])),
 p=M(c0,pow(q0,n)), GX=pinTable(n+5), G=GX.map(row=>row.map(xFloat)), mf=massFloat(mass), P=mkpoly(n);
 for(let b=0;b<vdata.length;b++){
  const {uC,uW,vm,vv}=vdata[b];
  if((j===0||j===25||j===50)&&[0,.5,8,256].includes(ve[b])){
    for(const V0 of [vm,vv]){
      const f=floatsPin(n+5,mf,delta,V0,G),q=pinVector(n+5,mass,delta,V0,GX);
      for(let k=0;k<6;k++)if(f[k][0]>q[k][1]||q[k][0]>f[k][1])throw Error("transport exact overlap "+[j,b,k]);
      anchors++;
    }
  }
  const [z0,z1,z2]=moments(n,b),
       C0=M(p,z0),C1=M(p,S(z1,M(uC,z0))),C2=M(p,pos(A(S(z2,M(two,M(uC,z1))),M(pow(uC,2),z0))));
  for(let t=0;t<2;t++){
   const W=t===0?w:wm,ord=t===0?3:2,{a0,a1,rem}=Table[t][b],ff=sourceAt(n,mf,delta,vm,uC,G,W,P,ord),rw=sourceAt(n,mf,delta,vv,uW,G,W,P,ord);
   for(let k=0;k<=ord;k++){
    a0[k]=A(a0[k],A(M(C0,ff[k][0]),M(C1,ff[k][1])));
    a1[k]=A(a1[k],M(C1,ff[k][0]));
    for(let r=0;r<3;r++)rem[k][r]=A(rem[k][r],M(C2,rw[k][r]));
   }
  }
 }
 if(j%10===0||j===50)console.log(JSON.stringify({mode:j,phase:"source",elapsed:Date.now()-start}));
}
const sourceTime=Date.now()-start,Fb=a=>angular.out(...a.map(x=>Number(x)/Number(H))), aa=angular.A,mm=angular.M,ii=angular.I;

const dw=Fb(S(w,wm)), pwide=angular.makePanel(Fb(w),48), pm=angular.makePanel(Fb(wm),96,2);
const sanity=pwide.integrate(ii(0),true)[3][0];if(sanity[1]>=0)throw Error("primitive width-third at v=0 missing");
function both(V){
 const c=pm.integrate(V),d=pwide.integrate(V);
 return [d.map((row,i)=>i===3?row:row.map((a,k)=>{
  const b=aa(c[i][k],mm(dw,d[i+1][k])),t=[Math.max(a[0],b[0]),Math.min(a[1],b[1])];
  if(t[0]>t[1])throw Error('width transport disjoint');return t;
 })),c];
}
function ref(C,U){const a=Fb(D(d0,pow(S(one,U),2))),b=Fb(D(M(two,d0),pow(S(one,U),3)));
 return C.map(q=>[q[0],mm(q[1],a),aa(mm(q[2],mm(a,a)),mm(q[1],b))]);}
function contract(src,gm,gw,ord){
 let ans=ii(0),Eall=ii(0);
 for(let j=0;j<=ord;j++){
  const k=ord-j,fac=ii(Number(Cn(ord,j))),{a0,a1,rem}=src,
   V=mm(fac,aa(mm(Fb(a0[j]),gm[k][0]),mm(Fb(a1[j]),gm[k][1]))),
   E=mm(mm(ii(.5),fac),aa(aa(mm(Fb(rem[j][2]),gw[k][0]),mm(ii(2),mm(Fb(rem[j][1]),gw[k][1]))),mm(Fb(rem[j][0]),gw[k][2])));
  ans=aa(ans,aa(V,E)); Eall=aa(Eall,E);
 }
 return [ans,Eall];
}
let T=ii(0),Tc=ii(0),Tw=ii(0),Er=ii(0),Erm=ii(0),Erw=ii(0),logs=[];
for(let t=0;t<vdata.length;t++){
 if(Date.now()>cap)throw Error("geometry cap "+t);
 const {uC,uW,vm,vv}=vdata[t],gm=both(Fb(vm)),gw=both(Fb(vv)),
   a0=ref(gm[0],uC),a1=ref(gw[0],uW),b0=ref(gm[1],uC),b1=ref(gw[1],uW);
 const [q,e]=contract(Table[0][t],a0,a1,2),[qc,ec]=contract(Table[1][t],b0,b1,2),[qw,ew]=contract(Table[0][t],a0,a1,3);
 T=aa(T,q);Tc=aa(Tc,qc);Tw=aa(Tw,qw);Er=aa(Er,e);Erm=aa(Erm,ec);Erw=aa(Erw,ew);
 logs.push({v:[ve[t],ve[t+1]],q,qc,qw});
}
const linear=aa(Tc,mm(dw,Tw)),I0=[Math.max(linear[0],T[0]),Math.min(linear[1],T[1])];
if(I0[0]>I0[1])throw Error("full width transport inconsistent");
return {panelIndex,modes:BANK.length,higherParity,rowChecks,anchors,sourceTime,elapsed:Date.now()-start,T,Tc,Tw,Er,Erm,Erw,linear,I0,primitiveV0Sanity:sanity,primalCheck,logs};
})(BANK,module.exports);
console.log(JSON.stringify(result));
}
