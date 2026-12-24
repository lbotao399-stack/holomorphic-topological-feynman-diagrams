
'use strict';
const R=(a,b=1n)=>[BigInt(a),BigInt(b)],A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),S=(a,b)=>A(a,R(-b[0],b[1])),L=(a,b)=>a[0]*b[1]<b[0]*a[1],Q=x=>M(x,x);
const dec=x=>{const[a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};

const d=R(1,100),one=R(1),zero=R(0),hm=R(-1,2),hp=R(1,2),omit=dec('.008866');
const rows=[['.05170357255264','-20.30251974248673','22.45483148681316'],['.05904999505623','-22.10372793693933','24.45155888521806']].map(x=>x.map(dec));
let slope=dec('-.0009825'),maxSlope=slope;const out=[];
for(const [h,l,u] of rows){
 const c=S(h,omit),du=M(d,u),dl=M(d,l);
 function f(x){
  if(L(x,zero))return M(d,A(M(c,A(x,hp)),M(R(1,2),M(du,S(Q(x),R(1,4))))));
  return M(d,A(A(M(c,A(x,hp)),M(R(-1,8),du)),M(R(1,2),M(dl,Q(x)))));
 }
 const rr1=D(S(zero,c),du),rr2=D(S(zero,c),dl),modes=[hm,zero,hp];
 if(L(hm,rr1)&&L(rr1,zero))modes.push(rr1);
 if(L(hm,rr2)&&L(rr2,hp)&&L(zero,rr2))modes.push(rr2);
 const end=f(hp),min=modes.map(s=>S(end,f(s))).reduce((a,b)=>L(a,b)?a:b);
 const piece=S(slope,min);if(L(maxSlope,piece))maxSlope=piece;
 slope=S(slope,end);out.push({minSuffix:Number(min[0])/Number(min[1]),full:Number(end[0])/Number(end[1]),leftSlopeUpper:Number(slope[0])/Number(slope[1])});
}
const ap=R(617,400),bp=R(13,8),a=R(25,16),b=R(500,313),r=R(625,617);
if(!L(maxSlope,dec('-.00079'))||L(M(ap,r),a)||L(a,M(ap,r))||!L(M(b,r),bp))throw Error('left or enlarged contrast guard');
const g=(x,y)=>{while(y){const t=x%y;x=y;y=t;}return x;};
const show=x=>{const k=g(x[0],x[1]);return {num:String(x[0]/k),den:String(x[1]/k),val:Number(x[0]/k)/Number(x[1]/k)};};
console.log(JSON.stringify({out,maxSlope:show(maxSlope),leftEdge:show(ap),r:show(r)}));