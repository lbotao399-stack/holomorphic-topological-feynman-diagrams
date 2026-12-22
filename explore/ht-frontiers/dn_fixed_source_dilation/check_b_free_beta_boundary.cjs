'use strict';
const BANK=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));if(BANK.length!==51)throw Error("bank");
const start=Date.now();const out=((BANK)=>{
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
 for(let m=1;m<=108;m++){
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
const W=[R(25n,16n)[0],R(500n,313n)[1]],Wi=inv(W),W2=pow(W,2),A0=A(I(1),W2),c=D(W2,A0);
const cL=D(pow(R(25n,16n),2),A(I(1),pow(R(25n,16n),2))),cU=D(pow(R(500n,313n),2),A(I(1),pow(R(500n,313n),2)));
const sqc=sqrt([cL[0],cU[1]]),u=D(M(I(2),Wi),A0),v=D(M(I(2),S(I(1),M(I(3),W2))),M(W2,pow(A0,2)));
const q0=(w)=>D(M(I(2),w),A(I(1),pow(w,2))),qL=q0(R(500n,313n)),qU=q0(R(25n,16n));
const wl=R(25n,16n),wu=R(500n,313n),XL=pow(wl,2),XU=pow(wu,2),Den0=M(W2,pow(A0,2));
const xp=(n,x)=>M(I(n+1),A(M(I(n),pow(S(x,I(1)),2)),S(I(2),M(I(6),x))));
const J=[];
let value=I(0),slope=I(0),curv=I(0);
for(let j=0;j<BANK.length;j++){
 const [a,b,c1,dd]=BANK[j],mass=pinMass({v:a.map(BigInt),D:BigInt(b),N:BigInt(c1)}),m=2*j+1,n=2*j;
 let B=R(BigInt(dd[0]),BigInt(dd[1])),D1=I(0),D2=I(0);
 for(let k=0;k<mass.length;k++){
  const box=M(sqc,[R(BigInt(k),96n)[0],R(BigInt(k+1),96n)[1]]);
  // Endpoint monotonicity of B_m(s²), direct positive rational enclosure for D.
  const lo=rationalFunction(bb[m],m+1,[box[0],box[0]]),hi=rationalFunction(bb[m],m+1,[box[1],box[1]]);
  B=A(B,M(mass[k],[lo[0],hi[1]]));
  D1=A(D1,M(mass[k],rationalFunction(d1[m],m+2,box)));
  D2=A(D2,M(mass[k],rationalFunction(d2[m],m+3,box)));
 }
 const B1=M(mulN(D1,BigInt(m)),u);
 const pref=n? [M(cU,pow(qL,n))[0],M(cL,pow(qU,n))[1]]:[cL[0],cU[1]];
 const ss=D(S(I(n+2),M(I(n),W2)),M(W,A0));
 const e0=xp(n,XL),e1=xp(n,XU),pc=n>=4?[e0[0],e1[1]]:n===2?[xp(n,R(5n,2n))[0],e0[1]>e1[1]?e0[1]:e1[1]]:[e1[0],e0[1]];
 const cc1=S(I(4*n+10),M(I(4*n+6),W2));
 value=A(value,M(pref,B));slope=A(slope,M(pref,A(M(ss,B),B1)));
 curv=A(curv,M(pref,D(S(A(M(pc,B),M(cc1,mulN(D1,BigInt(m)))),mulN(D2,BigInt(4*m*(m+1)))),Den0)));
}
const Cd=R(227n*314159265358979323846264338327950288419716939937510n,512n*10n**50n),CD=[Cd[0],Cd[1]+C(227n*H,512n*10n**50n)];
const z=a=>a.map(x=>Number(x)/Number(H));

// Entire omitted boundary-mode tail, using q<=800/881, h shape derivative bounds.
const Q=R(800n,881n),qq=pow(Q,2),geo=inv(S(I(1),qq)),X=R(256000n,100000n),Dlo=R(28n,1n);
const poly=n=>A(A(M(I(n+1),A(M(I(n),pow(S(X,I(1)),2)),S(M(I(6),X),I(2)))),S(M(I(4*n+6),X),I(4*n+10))),I(8));
const f0=poly(102),f1=S(poly(104),f0),f2=A(S(poly(106),mulN(poly(104),2n)),f0);
const series=A(A(M(f0,geo),M(f1,M(qq,pow(geo,2)))),M(f2,M(pow(qq,2),pow(geo,3))));
const tail=M(M(R(91n,35700n),pow(Q,102)),M(R(101n,100n),D(series,Dlo)))[1];
// prefactor C_D*c <(7/5)*.72 <1.01.
const out=M(curv,CD);
return {rowChecks,modes:BANK.length,value:z(M(value,CD)),slope:z(M(slope,CD)),truncatedBoundaryCurvature:z(out),tail:Number(tail)/Number(H),fullBoundaryCurvature:z(A(out,[-tail,tail]))};

})(BANK);out.elapsed=Date.now()-start;console.log(JSON.stringify(out));
if(out.fullBoundaryCurvature[0]<=0)process.exitCode=2;
