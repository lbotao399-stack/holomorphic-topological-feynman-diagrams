> **Stationary-rectangle implication withdrawn pending a corrected replay (2026-12-22).** An audit found that the complex near-fan majorant omitted the parameter radius of the constant barycentric coefficient `t_2^0` in one multiplication. With parameters held fixed the missing radius is zero; the fixed point checks are a separate result. However the present text does not certify the whole-face parameter Cauchy interpolation remainder. The inference that there is a stationary zero in this particular narrow rectangle must not be cited until the repaired full-face audit is available. The exact mathematical implication from verified face signs is unchanged; this omission is not evidence against the proposed zero.

# A narrow intermediate-aspect critical rectangle: analytic and topological certificate

For actual N4 F=9J₅−J₃, consider
c_L=3700329/20000000=.18501645, c_H=3700560/20000000=.185028,
q_L=.844, q_H=.849, q_M=.8465.
The completed rectangle proof uses F(c_L,q_M)<0 and strict positive F on the other three faces (c=c_H, q=q_L, q=q_H). The directed signs have passed, proving an exact simultaneous F=F_q=0 in the interior rectangle. It does not by itself establish F_c≠0 or F_qq>0.

## Exact stable radial formula

Use the triangulation from the analytic barycentric origin, hence t=(1−λ)t⁰+λe(u), Z=λZ_e and original chart determinant t_i⁰ λ. The direction edge squared length is D. With W=√(t_+t_-/t_r), let T_m be its λ Taylor polynomial through m=L−2, L=3,5. The exact sector finite part equals
t_i⁰D^−L/2 [ Σ_(n<m) a_n/(n−m) + (a_m/2)log D + ∫₀¹ λ^(1−L)(W−T_m) dλ ].
This follows by analytic continuation in L after subtracting the polynomial over the full unit interval. The edge factor contributes the displayed +½ log D even though the summed pole cancels. This is the same physical prescription as in the intermediate fan proof.

On λ≤1/8, use the exact rationalized residual
λ^(1−L)(W−T_m)= [λ^−(m+1)(t_+t_-−t_r T_m²)]/[t_r(W+T_m)].
The numerator is an exact polynomial beginning in degree m+1, because W²=t_+t_-/t_r and T_m agrees through m. Compute only the coefficient indices n≥m+1 of that polynomial and remove their common λ power before any numerical evaluation. This is analytic at λ=0 and drastically improves cancellation. The panel guard checks a nonzero W+T_m branch: for each barycentric weight require a positive real center and radius ≤one quarter its real lower center; then Re W≥½√[lower(t_+)lower(t_-)/upperAbs(t_r)], and a separately propagated lower Re T_m suffices for the sum. The field denominator requires real positive lower t_r. Above λ=1/8 the residual is ordinary and can be evaluated directly. At λ≥1/2 use the earlier analytic corner sectors, factoring W's vanishing coordinate powers separately from the smooth polynomial part; no mixed complex singular endpoint remains. Every analytic tensor panel is checked by a magnitude certificate as before. The degree-39 exact Gaussian rule now brackets each of its twenty Legendre roots by integer signs and encloses its positive Gaussian weight via the usual derivative/adjacent-polynomial identity. Approximate cosines are used solely to find initial root brackets; exact sign and counting certify all roots. Tensor and scalar Cauchy panel errors have ρ≤1/3 and Taylor order 39, so allowances 8M·3^−40 and 4M·3^−40 suffice. Binary64 arithmetic is directed by the same audited outward kernels and pairwise summation as the earlier fan note.

## Separate analytic face majorants

For the upper face keep c=.185028 fixed and use the complex q disk |q−.8465|≤.05. Here θ≈1.3847, the real midpoint φ has cos φ∈(.38,.40) and sin φ∈(.91,.94), and |δφ|<.07. Elementary complex sine/cosine estimates give both pole-coordinate changes <.076. The origin shares t_r=c/(c+cosφ), t_±=[1−t_r∓t_r sinφ/d]/2 remain in Re t_i>.11 and |t_i|<.7: for t_r its change relative to disk center is <.051 from |c+cosφ|>.489, and the normalized tangent share change is <.079. The real central smallest t_±>.179. For a diameter-direction pair's edge length, use the exact formula D=(1−2u)²+4u(1−u)cos²(Δ/2) for real u and complex phase difference Δ. On the potentially shortest edge its half-gap from antipodality is α=θ(1−q)/2. The center α is >.106 and perturbation modulus <.035, hence Re sin²α≥sin²(.071)−sinh²(.035)>.003. The other rear edge has half-gap near 1.278, so the identical bound is stronger; the direct-direct edge has lower Re length c²>.03. Therefore Re D>.003 on every edge.

For either q face keep q=.844 or .849 fixed, and use complex |c−(c_L+c_H)/2|≤.02. The bound |arccos′ c|<1.03 gives angle perturbation <.0206, φ perturbation <.0175 and cosine/sine perturbations <.018. The origin share variation is even smaller (rear <.039 and tangent share <.050); the same Re t_i>.11 holds. The smallest lower-rear half-gap remains within .002 of its real center >.104, so each edge has Re D>.003 here as well.

On all these disks the original continued fan gives a convenient rough bound |F|<10^14, independently of the more stable point evaluator. For instance take radial Taylor radius 1/16 and split 1/32. The Taylor weight is bounded by 8 there: |e_i−t_i⁰|≤1, so Re t_i>.11−1/16. Its local finite term for either L has magnitude <750000 before D^−L/2 (geometric ratio 1/2 plus the resonant coefficient times |log(1/32)+(1/2)log D|<7). In the ordinary λ tail use |W|≤4(1−λ)^−1/2, λ≥1/32; split at .5 to bound the contribution <90000. Thus each radial row with its edge factor has magnitude <10^6(.003)^−5/2, times |t_i⁰|. Summing edge factors and the physical coefficients 9,−1 gives the claimed bound.

Parameter interpolation on each face uses symmetric rational nodes and a Cauchy contour centered at its normalized midpoint. The top normalized radius is 10 and each side radius is 400000/231. If W is the directed bound on the absolute full node product and u_j are the negative centered nodes in the symmetric pairs, the contour remainder is at most 10^14 W/[(R−1/2)Π(R²−u_j²)]. A line through the two interval endpoint midpoint values is reproduced exactly by interpolation; deviations of the node values from it are bounded by the directed Lebesgue constant. This yields whole-face positivity if the remaining lower secant margin is strict. The precise bound is directed in the replay.

## Topological consequence conditional on the directed face guards

Let S be the closure inside the rectangle of the strict negative set {F<0}. The strictly negative anchor at (c_L,q_M) gives some point of S with c>c_L by continuity. Compactness gives a member (c*,q*) maximizing c. The three positive faces keep this maximum in the open rectangle. Necessarily F(c*,q*)=0, or a small positive c shift would remain negative. Moreover F(c*,q)≥0 for every q in the rectangle: a negative point on that line would give a point of S with c>c*. Thus ∂_qF(c*,q*)=0 and ∂²_qF(c*,q*)≥0. Along q=q* increasing c immediately gives F≥0, so ∂_cF(c*,q*)≥0. Since the chosen point is a limit of strict negative points, it is on an actual sign boundary. If the latter derivative is positive this yields a simple branch with strict local maximum (the analytic q-slice cannot vanish identically because its side endpoints are positive); if zero the gradient itself vanishes, so it is a singular fixed-q root and not an ordinary fold with F_q≠0. No strict determinant claim follows from the signs alone.

## Directed receipts: all faces passed

In the common actual F normalization the strict directed bounds are:
- Bottom negative anchor: F(.18501645,.8465)∈[−4.9025948101189·10^−7,−4.610922132997074·10^−7], verified by the separate exact anchor replay in ht_n4_critical_rectangle_exact_anchors.md.
- Top c=.185028: F≥3.980400595442079·10^−6 throughout q∈[.844,.849]. Its interpolation error upper is 6.373500855975464·10^−7, and its maximum nodal secant deviation upper is 1.1697844684022166·10^−6. The Lebesgue and node-product upper numerators over 2^96 are 203850535967985720502431765235 and 4755294552854896156660.
- Side q=.844: F≥6.273475390076284·10^−7 throughout c∈[.18501645,.185028]. Its interpolation error upper is 5.092801207017427·10^−13 and nodal deviation upper 1.523420678495737·10^−8.
- Side q=.849: F≥6.673013827565548·10^−7 on the same whole c interval. Its interpolation error upper is 5.092801207017427·10^−13 and nodal deviation upper 1.5626085314581662·10^−8. Both side Lebesgue and node-product upper numerators over 2^96 are 165886666876053656089000263657 and 18829851497198210319909020.

Thus there is an actual simultaneous zero F=F_q=0 strictly inside the stated rectangle, approached by strictly negative points and with F≥0 on the higher-c half-neighborhood. Both F_c and F_qq there are nonnegative. At fixed c its q zero is of finite even order, because q-side positivity excludes an identically zero analytic slice. If F_c>0, the actual simple branch has a strict even-order local maximum. If F_c=0, its full gradient vanishes and its Hessian is PSD singular: positive semidefiniteness follows by testing the higher-c half-space and reversing directions, and positive definiteness would preclude the strictly negative points approaching it. This alternative is not a generic fold. The exact signs alone do not choose among these cases. Coherent positive F_c and F_qq at the rational center pertain to that point, not the critical zero.

The conclusion is robust under any continuous perturbation of F of uniform size less than 4·10^−7 on the rectangle, as the sign configuration remains. Under a C¹ perturbation the same maximum argument still produces a simultaneous F=F_q=0; analytic even-order/type refinements require corresponding regularity.

## Standalone positive-face replay

SHA-256 `c63c82ca76ab4a78e3ab1445ad4b93994e5ec791381bfdf6f286ecae24d099f0`, 22906 ASCII bytes, LF separators and no terminal LF. It uses 13 top nodes and seven nodes on each side, with two shared corners memoized exactly as rational parameter pairs. The separate negative-anchor replay is pinned in the note above. Run in Node; no third-party package. The full positive-face replay is intentionally substantial; signs and interpolation decisions remain directed.

```js
const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];

const Cct=[0,240764,960736,2152983,3806023,5903937,8426519,11349477,14644661,18280336,22221488,26430163,30865828,35485766,40245484,45099143,50000000,54900857,59754516,64514234,69134172,73569837,77778512,81719664,85355339,88650523,91573481,94096063,96193977,97847017,99039264,99759236,100000000]; // rational Chebyshev-like nodes
const Gcd=(a,b)=>b?Gcd(b,a%b):a<0n?-a:a;
const Rat=(n,d=1n)=>{let g=Gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const Ra=(a,b)=>Rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rm=(a,b)=>Rat(a[0]*b[0],a[1]*b[1]);
const CW=Cct.map((ci,i)=>{let p=[Rat(1n)];for(let j=0;j<Cct.length;j++)if(i!==j){let a=Rat(-BigInt(Cct[j]),BigInt(ci-Cct[j])),b=Rat(100000000n,BigInt(ci-Cct[j])),v=[...p.map(x=>Rm(a,x)),Rat(0n)];for(let k=0;k<p.length;k++)v[k+1]=Ra(v[k+1],Rm(b,p[k]));p=v;}return p.reduce((a,b,j)=>Ra(a,Rm(b,Rat(1n,BigInt(j+1)))),Rat(0n));});
if(CW.some(x=>x[0]<0n)||CW.reduce(Ra,Rat(0n))[0]!==CW.reduce(Ra,Rat(0n))[1])throw "quadrature weights";
function atSeries(t,sg){let t2=pw(t,2),z=F(0),x=t;for(let j=0;j<48;j++){z=add(z,mul(F(sg===1?1:(j%2?-1:1),2*j+1),x));x=mul(x,t2);}let e=F(1,10n**34n)[1];return add(z,[-e,e]);}
const PI=sub(mul(F(16),atSeries(F(1,5),-1)),mul(F(4),atSeries(F(1,239),-1))), LOG2=mul(F(2),atSeries(F(1,3),1));
function logNeg(w){let k=0,v=w;while(v[1]<Q||v[0]<Q/2n){if(v[0]>=Q/2n)break;v=mul(two,v);k++;}return sub(mul(F(k),LOG2),mul(F(2),atSeries(div(sub(v,one),add(v,one)),1)));}

const KGL=20,fac=n=>{let p=1n;for(let i=2n;i<=BigInt(n);i++)p*=i;return p;};
const bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const lpnum=(n,z)=>{let a=0n;for(let k=0;k<=n/2;k++){
 let v=bin(n,k)*bin(2*n-2*k,n)*z**BigInt(n-2*k)*Q**BigInt(2*k);a+=k%2?-v:v;}return a;};
const lpn=(n,z)=>{let p=one,q=z;for(let j=2;j<=n;j++){let r=div(sub(mul(F(2*j-1),mul(z,q)),mul(F(j-1),p)),F(j));p=q;q=r;}return n?q:p;};
const glroot=[],glwt=[];
for(let j=0;j<KGL;j++){
 let u=Math.cos(Math.PI*(j+.75)/(KGL+.5));
 for(let k=0;k<20;k++){let p=1,q=u;for(let n=2;n<=KGL;n++){let r=((2*n-1)*u*q-(n-1)*p)/n;p=q;q=r;}let d=KGL*(p-u*q)/(1-u*u),v=u-q/d;if(v===u)break;u=v;}
 let mid=BigInt(Math.round(u*2**48))*2n**48n,rad=1n<<70n,lo=mid-rad,hi=mid+rad,sl=lpnum(KGL,lo),sh=lpnum(KGL,hi);
 if(lo<=-Q||hi>=Q||sl===0n||sh===0n||(sl>0n)===(sh>0n))throw "root bracket";
 while(hi-lo>1n<<20n){let v=(lo+hi)/2n,sv=lpnum(KGL,v);if(sv===0n){lo=v;hi=v;break;}
  if((sv>0n)===(sl>0n)){lo=v;sl=sv;}else{hi=v;sh=sv;}}
 if(j&&hi>=glroot[j-1][0])throw "overlap root";glroot.push([lo,hi]);
 let p=lpn(KGL-1,[lo,hi]),v=sub(one,mul([lo,hi],[lo,hi])),w=div(v,mul(F(KGL*KGL),mul(p,p)));if(w[0]<=0n)throw "nonpositive GL weight";glwt.push(w);
}
const st=glroot.map(z=>mul(half,add(one,z))),wt=glwt;
let sw=wt.reduce(add,F(0));if(sw[0]>Q||sw[1]<Q)throw "weight sum";

const absmax=a=>max(a.map(abs)),up=(a,b)=>-fl(-a*b,Q), B=(a,r=0n)=>[a,r], bJ=x=>B(x),
 ba=(a,b)=>B(add(a[0],b[0]),a[1]+b[1]), bn=a=>B(neg(a[0]),a[1]), bs=(a,b)=>ba(a,bn(b)),
 bm=(a,b)=>B(mul(a[0],b[0]),up(absmax(a[0]),b[1])+up(absmax(b[0]),a[1])+up(a[1],b[1])),
 bp=(a,n)=>{let z=B(one);while(n--)z=bm(z,a);return z;}, bl=a=>a[0][0]-a[1], bu=a=>absmax(a[0])+a[1];
const ll=F(1,32), lp=mul(F(-5),LOG2), H0=72, KP=20, BIG=2;

const sinc=(x,cs)=>{let z=cs?one:x,s=z,xx=mul(x,x);for(let j=1;j<36;j++){z=mul(neg(xx),mul(z,F(1,(2*j+(cs?0:1))*(2*j-(cs?1:0)))));s=add(s,z);}let e=F(1,10n**32n)[1];return add(s,[-e,e]);};
const pointgeom=(c,q)=>{let d=sq(sub(one,pw(c,2))),theta=sub(mul(half,PI),atSeries(div(c,d),-1)),phi=mul(q,theta),p=sinc(phi,true),s=sinc(phi,false);
 let R=div(c,add(c,p)),S=sub(one,R),z=div(mul(R,s),d),ts=[mul(half,sub(S,z)),mul(half,add(S,z)),R],pins=[[c,d],[c,neg(d)],[neg(p),s]];return {ts,pins};};
const geomD=(u,g,j,k,ball=false)=>{if(ball){let X=ba(B(g.pins[k][0]),bm(u,B(sub(g.pins[j][0],g.pins[k][0])))),Y=ba(B(g.pins[k][1]),bm(u,B(sub(g.pins[j][1],g.pins[k][1]))));return ba(bp(X,2),bp(Y,2));}
 let X=add(g.pins[k][0],mul(u,sub(g.pins[j][0],g.pins[k][0]))),Y=add(g.pins[k][1],mul(u,sub(g.pins[j][1],g.pins[k][1])));return add(pw(X,2),pw(Y,2));};
const Wt=(a)=>div(sq(mul(a[0],a[1])),sq(a[2]));
function orig(l,u,g,i,j,k,ball=false){
 const A=ball?ba:add,M=ball?bm:mul,S=ball?bs:sub,C=ball?B:x=>x,one0=C(one);
 let r=S(one0,l),t=g.ts.map(x=>M(r,C(x)));
 t[j]=A(t[j],M(l,u));t[k]=A(t[k],M(l,S(one0,u)));return t;
}
function corner(x,z,g,i,j,k,swap,second,ball=false){
 const A=ball?ba:add,M=ball?bm:mul,S=ball?bs:sub,C=ball?B:x=>x,P=ball?bp:pw,O=C(one);
 let a=second?P(z,2):z, r=second?M(x,a):x,v=second?x:M(x,a),l=S(O,r),u=swap?S(O,v):v;
 let near=swap?k:j,far=swap?j:k;
 let t=[];t[i]=C(g.ts[i]);t[near]=second?A(M(a,C(g.ts[near])),l):A(C(g.ts[near]),M(l,a));
 t[far]=A(M(r,C(g.ts[far])),M(l,S(O,v)));
 let ji=P(x,(i===2||near===2)?1:2);
 if(second)ji=M(C(two),M(ji,P(z,i===2?0:2)));
 return {l,u,t,ji};
}
function outerVal(l,u,t,ji,g,i,j,k){
 let D=geomD(u,g,j,k),L=mul(pw(l,2),D);
 return mul(g.ts[i],mul(ji,mul(Wt(t),div(sub(div(F(9),L),one),mul(L,sq(D))))));
}
function outerBound(l,u,t,ji,g,i,j,k){
 let ld=bl(l),D=geomD(u,g,j,k,true),dd=bl(D);
 if(ld<=0n||dd<=0n||bl(t[0])<=0n||bl(t[1])<=0n||bl(t[2])<=0n)return null;
 let L=mul(pw(pt(ld),2),pt(dd)),w=div(sq(mul(pt(bu(t[0])),pt(bu(t[1])))),sq(pt(bl(t[2]))));
 return mul(g.ts[i],mul(pt(bu(ji)),mul(w,div(add(div(F(9),L),one),mul(L,sq(pt(dd)))))))[1];
}
const polyMul=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>F(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c;};
function innerVal(u,g,i,j,k){
 let ee=[F(0),F(0),F(0)];ee[j]=u;ee[k]=sub(one,u);
 let rr=ee.map((x,z)=>mul(ll,sub(div(x,g.ts[z]),one)));
 let P=[F(0),F(0),F(0)],D=[one];for(let n=0;n<3;n++){
  let qq=[one];for(let m=0;m<3;m++)if(m!==n)qq=polyMul(qq,[one,rr[m]]);
  for(let k=0;k<=2;k++)P[k]=add(P[k],mul(F(n===2?-1:1,2),mul(rr[n],qq[k])));
  D=polyMul(D,[one,rr[n]]);
 }
 let a=[Wt(g.ts)];
 for(let n=0;n<H0;n++){
   let x=F(0);for(let m=0;m<=2;m++)if(n>=m)x=add(x,mul(P[m],a[n-m]));
   for(let m=1;m<=3;m++)if(n+1-m>=1)x=sub(x,mul(mul(F(n+1-m),D[m]),a[n+1-m]));
   a.push(div(x,F(n+1)));
 }
 let DD=geomD(u,g,j,k),rt=sq(DD),log=add(lp,mul(half,neg(logNeg(DD)))),T=[F(0),F(0)];
 for(let si=0;si<2;si++){let L=3+2*si,b=L-2,s=F(0);for(let n=0;n<=H0;n++)s=add(s,mul(a[n],n===b?log:F(1,n-b)));
  T[si]=div(s,mul(pw(ll,b),mul(pw(DD,si+1),rt)));}
 return mul(g.ts[i],sub(mul(F(9),T[1]),T[0]));
}
function innerBound(u,g,i,j,k){
 let DD=geomD(u,g,j,k,true),dd=bl(DD);if(dd<=0n)return null;
 let ee=[B(F(0)),B(F(0)),B(F(0))];ee[j]=u;ee[k]=bs(B(one),u);
 let a=ee.map((x,z)=>bm(bs(x,B(g.ts[z])),B(F(1,16)))), lows=a.map((x,z)=>g.ts[z][0]-bu(x));
 if(lows.some(x=>x<=0n))return null;
 let W=div(sq(mul(pt(g.ts[0][1]+bu(a[0])),pt(g.ts[1][1]+bu(a[1])))),sq(pt(lows[2])));
 let de=pt(dd),rt=sq(de), lg=F(40), bound=F(0),tail=F(0);
 for(let l=0;l<2;l++){let p=2*l+1,scale=div(mul(g.ts[i],F(l?9:1)),mul(pw(ll,p),mul(pw(de,l+1),rt)));
  bound=add(bound,mul(scale,mul(W,add(two,mul(lg,F(1,2**p))))));
  tail=add(tail,mul(scale,mul(W,F(1,2n**BigInt(H0)))));}
 return [bound[1],tail[1]];
}
const mid=(a,b)=>fl(a+b,2n), rr=(a,b)=>(3n*(b-a)+1n)/2n;
const panelBall=(a,b)=>B(pt(mid(a,b)),rr(a,b));
function integrate1(bnd,val){
 let stack=[[0n,Q]],out=F(0),np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=pt(b-a),A=F(0);for(let i=0;i<KP;i++)A=add(A,mul(wt[i],val(add(pt(a),mul(width,st[i])))));
 let E=mul(F(4n,3n**40n),[0n,p[0]])[1]+p[1];out=add(out,mul(width,add(A,[-E,E])));np++;
 }
 return [out,np];
}
function integrate2(bnd,val,x0=0n,x1=Q,y0=0n,y1=Q){
 let stack=[[x0,x1,y0,y1]],out=F(0),np=0;
 while(stack.length){
 let [a,b,c,d]=stack.pop(),p=bnd(panelBall(a,b),panelBall(c,d));
 if(p===null){let x=mid(a,b),y=mid(c,d);
  if(b-a>=d-c)stack.push([a,x,c,d],[x,b,c,d]);else stack.push([a,b,c,y],[a,b,y,d]);continue;}
 let X=pt(b-a),Y=pt(d-c),A=F(0),xs=st.map(t=>add(pt(a),mul(X,t))),ys=st.map(t=>add(pt(c),mul(Y,t)));
 for(let i=0;i<KP;i++){let t=F(0);for(let j=0;j<KP;j++)t=add(t,mul(wt[j],val(xs[i],ys[j])));A=add(A,mul(wt[i],t));}
 let E=mul(F(8n,3n**40n),[0n,p])[1];out=add(out,mul(mul(X,Y),add(A,[-E,E])));np++;
 }
 return [out,np];
}
function pointF(c,q){
 let g=pointgeom(c,q),out=F(0),stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=integrate1(u=>innerBound(u,g,i,j,k),u=>innerVal(u,g,i,j,k));out=add(out,a);stats.push(n);
 let [b,m]=integrate2((l,u)=>outerBound(l,u,orig(l,u,g,i,j,k,true),B(one),g,i,j,k),(l,u)=>outerVal(l,u,orig(l,u,g,i,j,k),one,g,i,j,k),ll[0],Q/2n);
 out=add(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=integrate2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return outerBound(A.l,A.u,A.t,A.ji,g,i,j,k);},(x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec);return outerVal(A.l,A.u,A.t,A.ji,g,i,j,k);},0n,Q/2n);
 out=add(out,r);stats.push(p);}
 }
 return [out,stats];
}

const zpad=2**-1070, eps=2**-52, dm=x=>x-(Math.abs(x)*eps+zpad),du=x=>x+(Math.abs(x)*eps+zpad);
const FD=(a,b=1)=>{let x=a/b;return [dm(x),du(x)];}, oo=[1,1], dd2=[2,2], hh=[.5,.5];
const da=(a,b)=>[dm(a[0]+b[0]),du(a[1]+b[1])],dn=a=>[-a[1],-a[0]],ds=(a,b)=>da(a,dn(b));
function dmu(a,b){let x=a[0]*b[0],y=a[0]*b[1],z=a[1]*b[0],w=a[1]*b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function ddi(a,b){if(b[0]<=0&&b[1]>=0)throw "double division";let x=a[0]/b[0],y=a[0]/b[1],z=a[1]/b[0],w=a[1]/b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function dqp(a,n){let z=oo;while(n--)z=dmu(z,a);return z;}
function dqr(a){if(a[0]<0)throw "sqrt";let lo=dm(Math.sqrt(a[0])),hi=du(Math.sqrt(a[1]));while(du(lo*lo)>a[0])lo=dm(lo);while(dm(hi*hi)<a[1])hi=du(hi);return [lo,hi];}
const dbi=a=>[dm(Number(a[0])/2**96),du(Number(a[1])/2**96)];
const DL2=dbi(LOG2), DLP=dmu([-5,-5],DL2), Dll=[1/32,1/32], dwt=wt.map(dbi), dst=st.map(dbi);
function dlog(a){let v=a,k=0;while(v[0]<.5){v=dmu(dd2,v);k++;}while(v[0]>1){v=dmu(hh,v);k--;}
 let r=ddi(ds(v,oo),da(v,oo)),p=r,t=r,r2=dmu(r,r);if(Math.max(Math.abs(r[0]),Math.abs(r[1]))>.34)throw "invalid log chart";
 for(let j=1;j<48;j++){p=dmu(p,r2);t=da(t,ddi(p,[2*j+1,2*j+1]));}
 return da(ds(dmu(dd2,t),dmu([k,k],DL2)),[-1e-30,1e-30]);}
const dsum=(a,v)=>{let j=0;while(a[j]){v=da(a[j],v);a[j]=null;j++;}a[j]=v;};
const dfinish=a=>a.filter(v=>v).reduce(da,[0,0]);
function dgeomD(u,g,j,k){
 let X=da(g.pins[k][0],dmu(u,ds(g.pins[j][0],g.pins[k][0]))),Y=da(g.pins[k][1],dmu(u,ds(g.pins[j][1],g.pins[k][1])));let D=da(dqp(X,2),dqp(Y,2));if(D[0]<=0)throw "angular";return D;
}
const dwt0=(a)=>dqr(ddi(dmu(a[0],a[1]),a[2]));
function dorig(l,u,g,i,j,k){
 let r=ds(oo,l),t=g.ts.map(x=>dmu(r,x));t[j]=da(t[j],dmu(l,u));t[k]=da(t[k],dmu(l,ds(oo,u)));return t;
}
function dcorner(x,z,g,i,j,k,swap,second){
 let a=second?dqp(z,2):z, r=second?dmu(x,a):x,v=second?x:dmu(x,a),l=ds(oo,r),u=swap?ds(oo,v):v;
 let near=swap?k:j,far=swap?j:k;let t=[];
 t[i]=g.ts[i];t[near]=second?da(dmu(a,g.ts[near]),l):da(g.ts[near],dmu(l,a));t[far]=da(dmu(r,g.ts[far]),dmu(l,ds(oo,v)));
 let ji=dqp(x,(i===2||near===2)?1:2);if(second)ji=dmu(dd2,dmu(ji,dqp(z,i===2?0:2)));return {l,u,t,ji};
}
function douter(l,u,t,ji,g,i,j,k){
 let D=dgeomD(u,g,j,k),L=dmu(dqp(l,2),D);
 return dmu(g.ts[i],dmu(ji,dmu(dwt0(t),ddi(ds(ddi([9,9],L),oo),dmu(L,dqr(D))))));
}
const dpoly=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>[0,0]);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=da(c[i+j],dmu(a[i],b[j]));return c;};
function dinner(u,g,i,j,k){
 let ee=[[0,0],[0,0],[0,0]];ee[j]=u;ee[k]=ds(oo,u);
 let rr=ee.map((x,z)=>dmu(Dll,ds(ddi(x,g.ts[z]),oo)));
 let P=[[0,0],[0,0],[0,0]],D=[oo];for(let n=0;n<3;n++){
  let qq=[oo];for(let m=0;m<3;m++)if(m!==n)qq=dpoly(qq,[oo,rr[m]]);
  for(let k=0;k<=2;k++)P[k]=da(P[k],dmu(n===2?[-.5,-.5]:hh,dmu(rr[n],qq[k])));
  D=dpoly(D,[oo,rr[n]]);
 }
 let a=[dwt0(g.ts)];
 for(let n=0;n<H0;n++){
   let x=[0,0];for(let m=0;m<=2;m++)if(n>=m)x=da(x,dmu(P[m],a[n-m]));
   for(let m=1;m<=3;m++)if(n+1-m>=1)x=ds(x,dmu(dmu([n+1-m,n+1-m],D[m]),a[n+1-m]));
   a.push(ddi(x,[n+1,n+1]));
 }
 let DD=dgeomD(u,g,j,k),rt=dqr(DD),log=da(DLP,dmu(hh,dlog(DD))),T=[];
 for(let si=0;si<2;si++){let L=3+2*si,b=L-2,s=[0,0];for(let n=0;n<=H0;n++)s=da(s,dmu(a[n],n===b?log:FD(1,n-b)));
 T.push(ddi(s,dmu(dqp(Dll,b),dmu(dqp(DD,si+1),rt))));}
 return dmu(g.ts[i],ds(dmu([9,9],T[1]),T[0]));
}
function dint1(bnd,val){
 let stack=[[0n,Q]],out=[],np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=dbi(pt(b-a)),aa=dbi(pt(a)),A=[];for(let i=0;i<KP;i++)dsum(A,dmu(dwt[i],val(da(aa,dmu(width,dst[i])))));
 let E=dbi([0n,mul(F(4n,3n**40n),[0n,p[0]])[1]+p[1]])[1];dsum(out,dmu(width,da(dfinish(A),[-E,E])));np++;
 }
 return [dfinish(out),np];
}
function dint2(bnd,val,x0=0n,x1=Q,y0=0n,y1=Q){
 let stack=[[x0,x1,y0,y1]],out=[],np=0;
 while(stack.length){
 let [a,b,c,d]=stack.pop(),p=bnd(panelBall(a,b),panelBall(c,d));
 if(p===null){let x=mid(a,b),y=mid(c,d);
  if(b-a>=d-c)stack.push([a,x,c,d],[x,b,c,d]);else stack.push([a,b,c,y],[a,b,y,d]);continue;}
 let X=dbi(pt(b-a)),Y=dbi(pt(d-c)),aa=dbi(pt(a)),cc=dbi(pt(c)),A=[],xs=dst.map(t=>da(aa,dmu(X,t))),ys=dst.map(t=>da(cc,dmu(Y,t)));
 for(let i=0;i<KP;i++){let t=[];for(let j=0;j<KP;j++)dsum(t,dmu(dwt[j],val(xs[i],ys[j])));dsum(A,dmu(dwt[i],dfinish(t)));}
 let E=dbi([0n,mul(F(8n,3n**40n),[0n,p])[1]])[1];dsum(out,dmu(dmu(X,Y),da(dfinish(A),[-E,E])));np++;
 }
 return [dfinish(out),np];
}
function dpointF(c,q){
 let g=pointgeom(c,q),dg={ts:g.ts.map(dbi),pins:g.pins.map(a=>a.map(dbi))},out=[],stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=dint1(u=>innerBound(u,g,i,j,k),u=>dinner(u,dg,i,j,k));dsum(out,a);stats.push(n);
 let [b,m]=dint2((l,u)=>outerBound(l,u,orig(l,u,g,i,j,k,true),B(one),g,i,j,k),(l,u)=>douter(l,u,dorig(l,u,dg,i,j,k),oo,dg,i,j,k),ll[0],Q/2n);
 dsum(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=dint2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return outerBound(A.l,A.u,A.t,A.ji,g,i,j,k);},(x,z)=>{let A=dcorner(x,z,dg,i,j,k,swap,sec);return douter(A.l,A.u,A.t,A.ji,dg,i,j,k);},0n,Q/2n);
 dsum(out,r);stats.push(p);}
 text({sector:i,a,b,after:dfinish(out)});
 }
 return [dfinish(out),stats];
}

const lR=F(1,8), dlR=[1/8,1/8], dminusOne=[-1,-1];
const bpoly=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>B(F(0)));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=ba(c[i+j],bm(a[i],b[j]));return c;};
const dpolyeval=(p,x)=>p.reduceRight((s,a)=>da(a,dmu(s,x)),[0,0]);
const bpolyeval=(p,x)=>p.reduceRight((s,a)=>ba(a,bm(s,x)),B(F(0)));

const dpladd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>da(a[i]??[0,0],b[i]??[0,0]));
const dplmulSc=(a,t)=>a.map(x=>dmu(x,t));
function dprep(g){
 g.P=[];
 for(let i=0;i<3;i++){
 let j=(i+1)%3,k=(i+2)%3,dx=g.ts.map(x=>[dn(x),[0,0]]);dx[j][1]=oo;dx[k][0]=da(dx[k][0],oo);dx[k][1]=dn(oo);
 let rr=dx.map((a,j)=>a.map(x=>ddi(x,g.ts[j]))), H=[];
 for(let n=0;n<3;n++){let t=[[0,0]];for(let k=0;k<3;k++){
 let p=[oo];for(let z=0;z<=n;z++)p=dpoly(p,rr[k]);
 let w=FD((k===2?-1:1)*(n%2?-1:1),2);t=dpladd(t,dplmulSc(p,w));}H.push(t);}
 let A=[[dwt0(g.ts)]];
 for(let n=1;n<=3;n++){let t=[[0,0]];for(let k=0;k<n;k++)t=dpladd(t,dpoly(H[k],A[n-1-k]));A.push(dplmulSc(t,FD(1,n)));}
 let N=[];
 for(let m of [1,3]){
 let ex=Array.from({length:2*m+1},()=>[[0,0]]);for(let n=0;n<=m;n++)for(let p=0;p<=m;p++)ex[n+p]=dpladd(ex[n+p],dpoly(A[n],A[p]));
 let yy=[];for(let n=m+1;n<=2*m+1;n++){
 let s=dpladd(dplmulSc(ex[n]??[[0,0]],g.ts[2]),dpoly(ex[n-1],dx[2])).map(dn);
 if(n===2)s=dpladd(s,dpoly(dx[0],dx[1]));yy.push(s);}
 N.push(yy);}
 g.P.push({A,N});}
 return g;
}
function dcoef(u,g,i,j,k){return {a:g.P[i].A.map(x=>dpolyeval(x,u))};}
function bcoef(u,g,i,j,k){
 let ee=[B(F(0)),B(F(0)),B(F(0))];ee[j]=u;ee[k]=bs(B(one),u);
 let dx=ee.map((x,z)=>bs(x,B(g.ts[z]))), rr=dx.map((x,z)=>bm(x,B(div(one,g.ts[z]))));
 let a=[B(Wt(g.ts))],h=[];
 for(let n=0;n<3;n++){
  let a=B(F(0));for(let j=0;j<3;j++)a=ba(a,bm(B(F(j===2?-1:1,2)),bm(rr[j],bp(bn(rr[j]),n))));
  h.push(a);}
 for(let n=1;n<=3;n++){let c=B(F(0));for(let j=0;j<n;j++)c=ba(c,bm(h[j],a[n-1-j]));a.push(bm(c,B(F(1,n))));}
 return {a,dx};
}
function dnumpoly(a,dx,g,si){
 let m=1+2*si, T=a.slice(0,m+1),p=dpoly(dpoly(T,T),[g.ts[2],dx[2]]).slice(m+1).map(dn);
 if(!si)p[0]=da(p[0],dmu(dx[0],dx[1]));return [T,p];}
function bnumpoly(a,dx,g,si){
 let m=1+2*si, T=a.slice(0,m+1),p=bpoly(bpoly(T,T),[B(g.ts[2]),dx[2]]).slice(m+1).map(bn);
 if(!si)p[0]=ba(p[0],bm(dx[0],dx[1]));return [T,p];}
function dRpoly(u,g,i,j,k){
 let {a}=dcoef(u,g,i,j,k),D=dgeomD(u,g,j,k),rt=dqr(D),lg=dmu(hh,dlog(D));
 let r3=da(dn(a[0]),dmu(lg,a[1]));
 let r5=da(da(dmu(FD(-1,3),a[0]),dmu([-.5,-.5],a[1])),da(dn(a[2]),dmu(lg,a[3])));
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],r5),D),r3),dmu(D,rt)));
}
function bRpoly(u,g,i,j,k){
 let {a}=bcoef(u,g,i,j,k),D=geomD(u,g,j,k,true),d=bl(D);
 if(d<=0n||4n*d<D[0][0])return null;
 let r3=bu(a[0])+up(F(40)[1],bu(a[1])),r5=up(F(1,3)[1],bu(a[0]))+up(half[1],bu(a[1]))+bu(a[2])+up(F(40)[1],bu(a[3]));
 return [mul(g.ts[i],div(add(div(mul(F(9),pt(r5)),pt(d)),pt(r3)),mul(pt(d),sq(pt(d)))))[1],0n];
}
function dRnear(l,u,g,i,j,k){
 let {a}=dcoef(u,g,i,j,k),t=dorig(l,u,g,i,j,k),D=dgeomD(u,g,j,k),W=dwt0(t),zz=[];
 for(let si=0;si<2;si++){let T=a.slice(0,2+2*si),p=g.P[i].N[si].map(x=>dpolyeval(x,u));zz.push(ddi(dpolyeval(p,l),dmu(t[2],da(W,dpolyeval(T,l)))));}
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],zz[1]),D),zz[0]),dmu(D,dqr(D))));
}
function bRnear(l,u,g,i,j,k){
 let {a,dx}=bcoef(u,g,i,j,k),t=orig(l,u,g,i,j,k,true),D=geomD(u,g,j,k,true),d=bl(D);
 if(d<=0n||4n*d<D[0][0]||t.some(x=>bl(x)<=0n||4n*bl(x)<3n*x[0][0]))return null;
 let low=mul(half,sq(div(mul(pt(bl(t[0])),pt(bl(t[1]))),pt(bu(t[2])))))[0], zz=[];
 for(let si=0;si<2;si++){let [T,p]=bnumpoly(a,dx,g,si),lb=low+bl(bpolyeval(T,l));if(lb<=0n)return null;
 zz.push(div(pt(bu(bpolyeval(p,l))),mul(pt(bl(t[2])),pt(lb))));}
 return mul(g.ts[i],div(add(div(mul(F(9),zz[1]),pt(d)),zz[0]),mul(pt(d),sq(pt(d)))))[1];
}
function dRfar(l,u,t,ji,j0,g,i,j,k){
 let {a}=dcoef(u,g,i,j,k),D=dgeomD(u,g,j,k),L=dmu(dqp(l,2),D),W=dmu(ji,dwt0(t)), 
 t1=dmu(j0,dpolyeval(a.slice(0,2),l)),t3=dmu(j0,dpolyeval(a,l));
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],ds(W,t3)),L),ds(W,t1)),dmu(L,dqr(D))));
}
function bRfar(l,u,t,ji,j0,g,i,j,k){
 let {a}=bcoef(u,g,i,j,k),ld=bl(l), D=geomD(u,g,j,k,true),d=bl(D);
 if(ld<=0n||d<=0n||4n*ld<l[0][0]||4n*d<D[0][0]||t.some(x=>bl(x)<=0n||4n*bl(x)<x[0][0]))return null;
 let L=mul(pw(pt(ld),2),pt(d)),W=mul(pt(bu(ji)),sq(div(mul(pt(bu(t[0])),pt(bu(t[1]))),pt(bl(t[2]))))),
 T1=pt(bu(bm(j0,bpolyeval(a.slice(0,2),l)))),T3=pt(bu(bm(j0,bpolyeval(a,l))));
 return mul(g.ts[i],div(add(div(mul(F(9),add(W,T3)),L),add(W,T1)),mul(L,sq(pt(d)))))[1];
}
function dpointFR(c,q){
 let g=pointgeom(c,q),dg=dprep({ts:g.ts.map(dbi),pins:g.pins.map(a=>a.map(dbi))}),out=[],stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=dint1(u=>bRpoly(u,g,i,j,k),u=>dRpoly(u,dg,i,j,k));dsum(out,a);stats.push(n);
 let [la,ln]=dint2((l,u)=>bRnear(l,u,g,i,j,k),(l,u)=>dRnear(l,u,dg,i,j,k),0n,lR[0]);dsum(out,la);stats.push(ln);
 let [b,m]=dint2((l,u)=>bRfar(l,u,orig(l,u,g,i,j,k,true),B(one),B(one),g,i,j,k),(l,u)=>dRfar(l,u,dorig(l,u,dg,i,j,k),oo,oo,dg,i,j,k),lR[0],Q/2n);
 dsum(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=dint2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return bRfar(A.l,A.u,A.t,A.ji,sec?bm(B(two),bm(x,z)):x,g,i,j,k);},
 (x,z)=>{let A=dcorner(x,z,dg,i,j,k,swap,sec);return dRfar(A.l,A.u,A.t,A.ji,sec?dmu(dd2,dmu(x,z)):x,dg,i,j,k);},0n,Q/2n);
 dsum(out,r);stats.push(p);}

 }
 return [dfinish(out),stats];
}

const N0=100000000;
const nodesTop=[0,1703709,6698730,14644661,25000000,37059048,50000000,62940952,75000000,85355339,93301270,98296291,100000000];
const nodesSide=[0,6698730,25000000,50000000,75000000,93301270,100000000];
function interpGuard(vals,nds,R){
 const nd=nds.map(j=>F(j,N0));let L=0n,W=0n;
 for(let z=0;z<2048;z++){let x=I(F(z,2048),F(z+1,2048)),w=one,u=0n;
 for(let i=0;i<nd.length;i++){w=mul(w,sub(x,nd[i]));let l=one;
 for(let k=0;k<nd.length;k++)if(k!==i)l=mul(l,div(sub(x,nd[k]),sub(nd[i],nd[k])));u+=absmax(l);}
 L=max([L,u]);W=max([W,absmax(w)]);}
 let den=one;for(let j=0;j<(nd.length-1)/2;j++)den=mul(den,sub(pw(R,2),pw(sub(nd[j],half),2)));
 let E=dbi(div(mul(F(10n**14n),[0n,W]),mul(sub(R,half),den)))[1];
 const amid=a=>.5*(a[0]+a[1]),A=[amid(vals[0]),amid(vals[0])],B=[amid(vals[vals.length-1]),amid(vals[vals.length-1])],D=ds(B,A);
 let dev=0;for(let j=0;j<vals.length;j++){let err=ds(vals[j],da(A,dmu(dbi(nd[j]),D)));dev=Math.max(dev,Math.abs(err[0]),Math.abs(err[1]));}
 const v=ds([Math.min(A[0],B[0]),Math.min(A[0],B[0])],da(dmu(dbi([0n,L]),[0,dev]),[0,E]));
 return {v,L:String(L),W:String(W),E,dev};
}
const mem={}, A0=3700329n,A1=3700560n,Cden=20000000n,Qden=1000n,NL=100000000n;
function calc(cn,cd,qn,qd){
 let ct=Rat(cn,cd),qt=Rat(qn,qd),key=ct+"/"+qt;
 if(mem[key])return mem[key];
 let [v,stat]=dpointFR(F(cn,cd),F(qn,qd));mem[key]=v;
 text({cn:String(cn),cd:String(cd),qn:String(qn),qd:String(qd),v,np:stat.reduce((a,b)=>a+b,0)});
 if(v[0]<=0)throw "positive face point";return v;
}
const top=nodesTop.map(n=>calc(A1,Cden,844n*NL+5n*BigInt(n),Qden*NL));
const gt=interpGuard(top,nodesTop,F(10));text({face:"top",...gt});if(gt.v[0]<=0)throw "top interpolation";
for(let qj of [844n,849n]){
 const sid=nodesSide.map(n=>calc(A0*NL+(A1-A0)*BigInt(n),Cden*NL,qj,Qden));
 const gs=interpGuard(sid,nodesSide,F(400000,231));text({face:String(qj),...gs});if(gs.v[0]<=0)throw "side interpolation";
}

```

Independent cold replay exited successfully for both the complete three-face checker and the bottom-anchor runner. The fixed center jet is not used to determine critical type.
