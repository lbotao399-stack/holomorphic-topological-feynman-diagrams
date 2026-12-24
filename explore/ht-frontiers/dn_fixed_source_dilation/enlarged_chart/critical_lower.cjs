
'use strict';
const R=(x,y=1n)=>[BigInt(x),BigInt(y)], g=(x,y)=>{while(y){const z=x%y;x=y;y=z;}return x<0n?-x:x;},mk=(x,y)=>{const k=g(x,y)*(y<0n?-1n:1n);return[x/k,y/k];};
const A=(x,y)=>mk(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>mk(x[0]*y[0],x[1]*y[1]),S=(x,y)=>A(x,R(-y[0],y[1])),D=(x,y)=>mk(x[0]*y[1],x[1]*y[0]),lt=(x,y)=>x[0]*y[1]<y[0]*x[1],Q=x=>M(x,x),P=x=>M(x,Q(x));
const min=(x,y)=>lt(x,y)?x:y,max=(x,y)=>lt(x,y)?y:x;
const dec=x=>{const[a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};
const d=R(175,40064),a=R(25,16),b=R(500,313),wN=R(80,51),loA=dec('-.0009825'),loN=dec('-.00031327686010'),hiB=dec('.00163053'),
 pL=dec('.004510761702'),pU=A(pL,dec('.006726862376')),zero=R(0);
const C=[
 ['.04673060112881','.17846915507995','-8.59444570183008','8.03745952917090'],
 ['.04381561029998','.17527066214938','-8.32531012812092','7.77025974697964'],
 ['.04099264897115','.17216084218746','-8.06708236641587','7.51426902062539'],
 ['.03825269567609','.16913383686393','-7.81918905630401','7.26887347196028'],
 ['.03559048718158','.16619733097409','-7.58112268965783','7.03358206260047'],
 ['.03299170713679','.16335212274764','-7.35245338860672','6.80796293771248'],
 ['.03048360279267','.16056881292580','-7.13274156426903','6.59161097785241'],
 ['.02804358173360','.15786685680339','-6.92164043616469','6.38403279750671']
].map(x=>x.map(dec));
function integ(L,U,rev,lower=false){
 let val=zero;
 for(let i=0;i<C.length;i++){
  const l=A(a,M(R(i),d)),r=A(l,d),m=A(l,M(R(1,2),d)),x=max(L,l),y=min(U,r);if(!lt(x,y))continue;
  const [hl,hu,vl,vu]=C[i],cc=lower?S(hl,pL):A(hu,pU),B=rev?S(m,L):S(U,m),e=R(rev?1:-1);
  function part(s,t,p){
   if(!lt(s,t))return zero;
   return A(A(M(M(cc,B),S(t,s)),M(M(R(1,2),A(M(cc,e),M(B,p))),S(Q(t),Q(s)))),M(M(R(1,3),M(e,p)),S(P(t),P(s))));
  }
  val=A(val,A(part(S(x,m),S(min(y,m),m),lower?vu:vl),part(S(max(x,m),m),S(y,m),lower?vl:vu)));
 }
 return val;
}

const B=R(13,8), ext=dec('.00126'),outW=A(b,R(1,75));
const knots=[a,R(80,51),R(160,101),b], // exact cold-prior and staged directed derivative anchors
 grads=['-.002167','-.00144218212912','.00028868499896','.00163053'].map(dec),
 split=['1.5655','1.576','1.5906'].map(dec);
let lo=R(0);
for(let i=0;i<3;i++){
 const l=knots[i],u=knots[i+1],c=split[i];
 if(!lt(l,c)||!lt(c,u))throw Error('invalid anchor split');
 const L=A(M(S(c,l),grads[i]),integ(l,c,false,true)),
       U=S(M(S(u,c),grads[i+1]),integ(c,u,true,false));
 lo=A(lo,A(L,U));
}
const simple=knots.slice(0,-1).reduce((s,l,i)=>A(s,M(S(knots[i+1],l),grads[i])),R(0));
const end=A(simple,M(S(B,b),ext)), early=A(lo,M(S(outW,b),ext)), rCupper=D(outW,a), rB=D(B,a);
if(!lt(dec('.00000287'),end)||!lt(dec('.00000062'),early)||!lt(outW,B)||!lt(M(a,R(807,800)),outW))throw Error('finite chart critical dilation inequalities');
const o=x=>{const y=g(x[0],x[1]);return {num:String(x[0]/y),den:String(x[1]/y),approx:Number(x[0]/y)/Number(x[1]/y)};};
console.log(JSON.stringify({lowerInteriorDifference:o(lo),earlyWidth:o(outW),earlyValueDifference:o(early),endValueDifference:o(end),criticalRatioUpper:o(rCupper),largestNonemptyRatio:o(rB)}));
const AL=R(617,400), LL=R(6281,4000), UU=R(12661,8000), BB=R(13,8),
lp=dec('-.00000433188'), up=dec('.00000327635'),
xL=min(wN,LL), nAnchor=dec('-.00031327686010');
// Formula F(a)-F(AL) <= .02 F'(a) - Integral (w-AL) HL.
const LE=[
 [AL,A(a,dec('-.01')),'.05904999505','-22.10372794','24.45155889','.008866'],
 [A(a,dec('-.01')),a,'.05170357255','-20.30251975','22.45483149','.008866']
];
let FAL=A(M(S(a,AL),loA),zero);
for(const[l,r,c,vL,vU,pad]of LE){
 const m=M(R(1,2),A(l,r)),h=M(R(1,2),S(r,l)),cc=S(dec(c),dec(pad)),bb=S(m,AL),e=R(1);
 for(const [u,v,ss] of [[M(R(-1),h),zero,dec(vU)],[zero,h,dec(vL)]])
  FAL=S(FAL,A(A(M(M(bb,cc),S(v,u)),M(M(R(1,2),A(M(e,cc),M(bb,ss))),S(Q(v),Q(u)))),M(M(R(1,3),M(e,ss)),S(P(v),P(u)))));
}
const FLAL=A(FAL,A(M(S(wN,a),nAnchor),A(S(zero,integ(a,wN,true,true)),S(M(S(LL,wN),lp),integ(wN,LL,true,true))))); 
const FBRU=M(S(BB,b),dec('.00127132'));
function inth(L,U){let ans=zero;for(let i=0;i<C.length;i++){const l=A(a,M(R(i),d)),r=A(l,d),m=A(l,M(R(1,2),d)),x=max(L,l),y=min(U,r);if(!lt(x,y))continue;const[hl,hu,vl,vu]=C[i];for(const[s,t,p]of[[x,min(y,m),vu],[max(x,m),y,vl]])if(lt(s,t))ans=A(ans,A(M(S(t,s),S(hl,pL)),M(M(R(1,2),p),S(Q(S(t,m)),Q(S(s,m))))));}return ans;}
function gate(r){
  const l=M(r,AL),rr=D(BB,r);
  if(!lt(LL,l)||!lt(l,b)||!lt(a,rr)||!lt(rr,UU))return null;
  const wP=R(160,101),pHi=dec('.00126114428745');let du=null;for(const g of ['1.576','1.577','1.578','1.579','1.580','1.581']){const y=dec(g);if(!lt(y,l))continue;const v=A(A(M(S(y,LL),lp),integ(LL,y,false,false)),!lt(wP,l)?S(M(S(l,y),pHi),A(integ(y,l,true,true),M(S(l,y),inth(l,wP)))):A(S(M(S(wP,y),pHi),integ(y,wP,true,true)),A(M(S(l,wP),pHi),integ(wP,l,false,false))));du=du===null?v:min(du,v);}const L=A(FLAL,du);
  const U=S(FBRU,A(M(S(rr,UU),up),integ(rr,UU,true,false)));
  return {r:o(r),FAL:o(FAL),FLAL:o(FLAL),L:o(L),U:o(U)};
}
const v=gate(R(10299,10000)); if(!v||!lt(R(BigInt(v.L.num),BigInt(v.L.den)),dec('-.00000025'))||!lt(dec('.0000329'),R(BigInt(v.U.num),BigInt(v.U.den))))throw Error('expanded dilation sign gate');console.log(JSON.stringify(v));