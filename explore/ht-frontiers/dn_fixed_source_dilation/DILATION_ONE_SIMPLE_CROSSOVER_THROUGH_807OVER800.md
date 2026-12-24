# Weighted local Hessian dilation chart through r=807/800
Same normalized F, repaired finite strict convexity bracket [a,b]=[25/16,500/313]. This improves the finite contrast crossover range to every 1<r≤807/800=1.00875 once underlying author/cold proofs accepted. No claim beyond this chart or scale. Exact rational author ledger ht-dn-right-repaired-dilation-807over800-code.md.

Use repaired point Hessian intervals and exact finite signed third intervals on each of eight W panels. For s relative to panel midpoint, true physical Hessian is bounded above by Tc_upper + pad_upper + Tw_sign s; Tw_sign uses lower slope for s<0 and upper for s>0. Lower uses Tc_lower − pad_lower + Tw_opposite s. Here pad_upper=.004510761702+.006726862376 from matched omitted and positive tail upper and pad_lower=.004510761702 since retained tail nonnegative. This is the signed mean-value enclosure with exact interval, not interpolation of sampled Hessian.

At r0=807/800 let e=r0 a, z=b/r0, c=7827/5000, w_N=80/51. Then a<c<w_N<e<b. Left normalized endpoint derivative average D_r0(a) is bounded by three exact weighted pieces: on [a,c], forward from F′(a) upper using upper Hessian weighted (c−s); on [c,w_N], backward from the independently staged negative anchor F′(w_N) upper using lower positive Hessian weighted (s−c); on [w_N,e], forward from F′(w_N) upper using upper Hessian weighted (e−s). Sum and divide by e−a. Right normalized endpoint use F′(b) lower minus upper Hessian integral weighted (s−z) divided by b−z. Exact (affine or piecewise affine Hessian times linear weight) integrations give left <−.00000352616 and right >.00039645825.

Monotone dependence of D_r(a) on r (increasing) and D_r(b/r) on r (decreasing) under strict convexity gives these endpoint signs for all smaller r>1. D_r(w) strictly increases on [a,b/r], so exactly one interior zero of D_r and simple zero of raw F(rw)−F(w) there. No broader r range or right-width count asserted. 

The independent checker returns left upper −3.5261684341204183e−6 and right lower 0.0003964582537367529 (diagnostic decimals of outward rational bounds). Both slope anchors from the repaired bracket extension were cold-replayed.

```js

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
const r=R(807,800), e=M(r,a),z=D(b,r),c=R(7827,5000);
if(!lt(a,c)||!lt(c,wN)||!lt(wN,e)||!lt(e,b))throw Error("invalid fixed-width covering");
const v0=A(M(S(c,a),loA),integ(a,c,false)),
 v1=S(M(S(wN,c),loN),integ(c,wN,true,true)),
 v2=A(M(S(e,wN),loN),integ(wN,e,false));
const Dleft=D(A(A(v0,v1),v2),S(e,a)),Dright=S(hiB,D(integ(z,b,true),S(b,z)));
if(!lt(Dleft,dec('-.0000035'))||!lt(dec('.0003964'),Dright))throw Error("sharper weighted dilation range not certified");
const show=x=>({numerator:String(x[0]),denominator:String(x[1]),approx:Number(x[0])/Number(x[1])});
console.log(JSON.stringify({r:show(r),split:show(c),leftUpper:show(Dleft),rightLower:show(Dright)}));
```
