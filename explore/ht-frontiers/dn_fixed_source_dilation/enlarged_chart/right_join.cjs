
'use strict';
const R=(a,b=1n)=>[BigInt(a),BigInt(b)],A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>R(a[0]*b[1],a[1]*b[0]),S=(a,b)=>A(a,R(-b[0],b[1])),L=(a,b)=>a[0]*b[1]<b[0]*a[1],Q=x=>M(x,x);
const dec=x=>{const[a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};
const one=R(1),zero=R(0),hm=R(-1,2),hp=R(1,2),omit=dec('.001587');
const rows=[['.02414848379090','-14.24893124568440','15.64231718415392'],['.01898812856032','-13.24647000658978','14.50022783820764'],['.01470164685379','-9.45998198928576','9.80069980516728']].map(x=>x.map(dec));
let slope=dec('.00163053'),minSlope=slope;
const out=[];
const widths=[R(1,100),R(1,100),S(R(13,8),R(25313,15650))];
for(let i=0;i<rows.length;i++){
 const [h,l,u]=rows[i],d=widths[i];
 const c=S(h,omit),du=M(d,u),dl=M(d,l);
 function f(x){
  if(L(x,zero))return M(d,A(M(c,A(x,hp)),M(R(1,2),M(du,S(Q(x),R(1,4))))));
  return M(d,A(A(M(c,A(x,hp)),M(R(-1,8),du)),M(R(1,2),M(dl,Q(x)))));
 }
 const rr1=D(S(zero,c),du),rr2=D(S(zero,c),dl),modes=[hm,zero,hp];
 if(L(hm,rr1)&&L(rr1,zero))modes.push(rr1);
 if(L(zero,rr2)&&L(rr2,hp))modes.push(rr2);
 const min=modes.map(f).reduce((a,b)=>L(a,b)?a:b),end=f(hp);
 const piece=A(slope,min);if(L(piece,minSlope))minSlope=piece;
 slope=A(slope,end);out.push({min:Number(min[0])/Number(min[1]),end:Number(end[0])/Number(end[1]),slopeEnd:Number(slope[0])/Number(slope[1])});
}
const b=R(500,313),B=R(13,8);
if(!L(dec('.00126'),minSlope)||!L(M(b,R(807,800)),B))throw Error('exterior or enlarged crossover guard');
const g=(x,y)=>{while(y){const t=x%y;x=y;y=t;}return x;};
const show=x=>{const k=g(x[0],x[1]);return {num:String(x[0]/k),den:String(x[1]/k),val:Number(x[0]/k)/Number(x[1]/k)};};
console.log(JSON.stringify({out,minSlope:show(minSlope),rightEdge:show(B)}));