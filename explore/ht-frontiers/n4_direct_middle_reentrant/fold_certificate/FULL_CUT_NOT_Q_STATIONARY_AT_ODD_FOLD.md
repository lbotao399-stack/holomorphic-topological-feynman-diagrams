# Optional exact distinction: full cut is not q-stationary at the odd fold

The joint analytic proof and physical A/B normalization are in [ACTUAL_MONODROMY_ODD_FOLD_AND_DRIFT.md](ACTUAL_MONODROMY_ODD_FOLD_AND_DRIFT.md). In addition to B(0)>0, a tiny directed calculation gives
∂_q log B(0) ∈ (−9.324,−3.850)
throughout c∈[.185,.186], q∈[.846,.847], covering the actual fold. This positive B is the normalized analytic constant. The original direct ordered conjugate chord depends only on c, since the two direct pins are (c,±sqrt(1−c²)); the other fixed source/discontinuity and height prefactors are q-independent. Thus the full physical restored cut also has nonzero q-derivative at the limiting odd fold (its real directional sign after removal of the fixed phase is negative). By joint continuity both nonzero full value and nonzero full q derivative persist in some neighborhood on the physical square-root cover. This is a distinct statement from either the odd fold stationarity or a sign for q_*′(ε) along the odd fold.

Proof: with d=sqrt(1−c²), φ=q arccos(c), A=c+cos φ, R=sin φ/d, b=c/A, and t_±=(1−b∓bR)/2, let w_j=∇_Z log t_j at Z=0. Then
w_+ = ((1+R)/(2At_+),1/(2dt_+)),
w_- = ((1−R)/(2At_-),−1/(2dt_-)),
w_r = (−1/c,0).
Use f_0 proportional to sqrt(t_+ t_-/b)/(2dA); the inverse determinant 1/(2dA) follows from the signed area of the affine pin map. Set S=w_++w_-−w_r and P=1+|S|²/8−(|w_+|²+|w_-|²−|w_r|²)/4, so B(0) is a fixed positive constant times f_0 P. At fixed c, A_q=−sin φ arccos(c), b_q=−b A_q/A, R_q=cos φ arccos(c)/d, and t_±,q follow by the product rule. Since w_r is q-independent,
P_q=S·S_q/4−(w_+·w_+,q+w_-·w_-,q)/2.
Also (log f_0)_q=(t_+,q/t_+ + t_-,q/t_-−b_q/b)/2−A_q/A. These exact derivatives are paired outward. The preceding positive P is bounded away from zero, so division by P is legitimate throughout the real rectangle.

The signed scalar normalization, fixed discontinuity and ordered chord factors are explicit in the source file [EVEN_NO_LOG_N4.md](../../odd_antipodal_cubic_optimal_moments/EVEN_NO_LOG_N4.md) at ref 5c4d24f under `explore/ht-frontiers/odd_antipodal_cubic_optimal_moments/`: the scalar C4 formula is the same universal eigenvalue kernel specialized there to another angular density. This differentiation does not import its exposed-antipodal density hypothesis.

Replay below, source SHA-256 7a4aa24c9e824b43be3b833b279874adf1132fa4abf33e5f8e110e30117f3c43. Directed log-derivative integer numerators over 2^96: -738667212402689494571612517890, -305105834970666642266581569373. Displays are approximate; the rational endpoint bounds are strict.

```javascript
const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const pI=(a,n)=>{let v=F(1);while(n--)v=mul(v,a);return v;};
function tc(a,sine){let z=F(0),k=sine?1:0;for(let j=0;j<=8;j++){let n=2*j+k,f=1n;for(let m=2n;m<=n;m++)f*=m;z=add(z,mul(F(j%2?-1:1,f),pI(a,n)));}
 let n=18+k,f=1n;for(let m=2n;m<=n;m++)f*=m;let E=div(pI(a,n),F(f))[1];return [z[0]-E,z[1]+E];}

const hull=(a,b)=>[a[0],b[1]], C=hull(F(185,1000),F(186,1000)),Qas=hull(F(846,1000),F(847,1000)),th=hull(F(1383,1000),F(1386,1000));
if(tc(F(1383,1000),false)[0]<=C[1]||tc(F(1386,1000),false)[1]>=C[0])throw "theta bounds";
const phi=mul(Qas,th), cs=hull(tc([phi[1],phi[1]],false),tc([phi[0],phi[0]],false)),sn=hull(tc([phi[0],phi[0]],true),tc([phi[1],phi[1]],true));
const d=sq(sub(F(1),pI(C,2))),A=add(C,cs),b=div(C,A),R=div(sn,d),z=mul(b,R),tp=div(sub(sub(F(1),b),z),F(2)),tm=div(add(sub(F(1),b),z),F(2));
if(tp[0]<=0n||tm[0]<=0n||b[0]<=0n)throw "origin exterior";
const WP=[div(add(F(1),R),mul(mul(F(2),A),tp)),div(F(1),mul(mul(F(2),d),tp))];
const WM=[div(sub(F(1),R),mul(mul(F(2),A),tm)),neg(div(F(1),mul(mul(F(2),d),tm)))];
const WR=[neg(div(F(1),C)),F(0)];
const norm=v=>add(pI(v[0],2),pI(v[1],2)),S=[sub(add(WP[0],WM[0]),WR[0]),sub(add(WP[1],WM[1]),WR[1])];
const Rphys=sub(add(F(1),div(norm(S),F(8))),div(sub(add(norm(WP),norm(WM)),norm(WR)),F(4)));
if(Rphys[0]<=0n)throw "even physical constant not separated";
const drift=div(hull(F(132366,100000),F(136920,100000)),mul(F(2),hull(F(60570,100000),F(60573,100000))));
if(drift[0]<=F(1092,1000)[1]||drift[1]>=F(1131,1000)[0])throw "drift endpoint";

const A1=neg(mul(sn,th)),B1=neg(div(mul(b,A1),A)),RR1=div(mul(cs,th),d);
const t1p=neg(div(add(mul(B1,add(F(1),R)),mul(b,RR1)),F(2))),t1m=div(add(mul(B1,sub(R,F(1))),mul(b,RR1)),F(2));
const lp=div(t1p,tp),lm=div(t1m,tm),la=div(A1,A);
const WP1=[mul(WP[0],sub(sub(div(RR1,add(F(1),R)),la),lp)),neg(mul(WP[1],lp))],
 WM1=[mul(WM[0],sub(sub(neg(div(RR1,sub(F(1),R))),la),lm)),neg(mul(WM[1],lm))],
 S1=[add(WP1[0],WM1[0]),add(WP1[1],WM1[1])];
const dot=(u,v)=>add(mul(u[0],v[0]),mul(u[1],v[1]));
const Rphys1=sub(div(dot(S,S1),F(4)),div(add(dot(WP,WP1),dot(WM,WM1)),F(2)));
const logf1=sub(div(sub(add(lp,lm),div(B1,b)),F(2)),la),logB1=add(logf1,div(Rphys1,Rphys));
if(logB1[1]>=0n)throw "q slope not separated";
const out={origin:[tp,tm,b].map(show),positiveFullCutFactor:show(Rphys),drift:show(drift),logBq:show(logB1),logBqNumerators:logB1.map(String),positiveFactorNumerators:Rphys.map(String)};
text(out);out;

```

The independent exact replay compared both endpoints with their claimed rational bounds, and passed.
