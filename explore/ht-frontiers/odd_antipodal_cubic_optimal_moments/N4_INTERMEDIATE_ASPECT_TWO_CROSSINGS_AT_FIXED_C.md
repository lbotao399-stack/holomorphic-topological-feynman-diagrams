# Directed intermediate-aspect signs from the exact barycentric fan

For the actual N4 physical family q=φ/θ, c=cosθ, use F=9J₅−J₃ in the original undivided normalization. This is an exact sign computation at c=367/2000=.1835 and three intermediate aspects. It localizes two crossings of the same horizontal c level in disjoint q intervals. It does not, on its own, locate or classify the intermediate stationary/double-root event.

## Exact factorization and chart resolution

Rotate by −φ so p_±=(c,±√(1−c²)), p_r=(−cosφ,sinφ). Use the exact barycentric origin shares t^0 as in ht_n4_quantitative_global_fixed_aspect_two_root_guard.md. Fan sectors parameterize the original simplex by t=(1−λ)t^0+λe(u), where opposite edge i has e_i=0, e_j=u, e_k=1−u. The simplex Jacobian is t_i^0 λ. Thus Z=λZ_e, D=Z_e·Z_e and the two radial row integrals are weighted by t_i^0 D^−L/2 λ^(1−L), L=3,5. This uses actual Dirichlet weight W=√(t_+ t_−/t_r), positive physical branches, and the same radial continuation.

For λ≤ℓ=1/32, expand W(ℓ z)=Σ A_n z^n. If r_i=ℓ(e_i−t_i^0)/t_i^0, then QW′=PW with Q=∏(1+r_i z) and P=Σ β_i r_i∏_(j≠i)(1+r_jz), β=(1/2,1/2,−1/2). This gives the efficient exact three-term linear coefficient recurrence in the checker. The actual small-radial meromorphic finite term is
D^−L/2 ℓ^(2−L)[Σ_(n≠L−2) A_n/(n+2−L)+A_(L−2)(log ℓ+(1/2)log D)].
The half-edge logarithm comes from multiplying the radial pole by the L-dependent edge factor; it must not be discarded even though the summed residue vanishes. At each angular complex panel the adaptive guard checks Re t_i>0 for |λ|≤2ℓ, so the discarded coefficient tail past n=72 has bound M·2^−72 after radial denominators, with M the guarded weight bound on that circle. This tail is propagated through the explicit edge factors and added separately.

In the ordinary region ℓ≤λ≤1/2 use u,λ directly. On λ≥1/2 put s=1−λ, split u into its two halves, and let v=u or 1−u so each geometric corner is s,v∈[0,1/2]. Resolve the square as either s=x, v=x z or v=x, s=x z². The two vanishing barycentric factors are then each x times a nonvanishing factor; in the second sector the opposite-edge share also has z². The Jacobian x, or 2xz, makes all residual powers of x,z nonnegative integers, since the two relevant weight exponents sum to 0 or 1. The checker factors these powers explicitly, exposing only the three nonvanishing weight factors in each analytic quadrant. The combined outer integrand in any chart, apart from t_i^0 and its resolved weight/Jacobian, is [9/(λ²D)−1]/[λ²√D]. This expression already includes the radial Jacobian λ; there is no additional λ multiplier.

## Directed numerical enclosure

All geometry calculations, analytic panel guards and quadrature rules are directed dyadic BigInt. Compute θ=π/2−arctan(c/√(1−c²)) and φ=qθ, using the existing Machin/atanh style exact π and arctan bounds (the arctan argument is <1/3 here), and factorial sine/cosine series with a separately appended tail. At every accepted panel use complex balls centered at its real midpoint: sum/multiplication radius inequalities bound all perturbed mapped coordinates, and the checker refuses acceptance unless every needed denominator and weight radicand has strictly positive real part. These balls give an explicit analytic magnitude M for the complete panel integrand including its angular edge denominator. The complex ball radius is BIG times the full width in each coordinate. Each tensor rule has exact rational integration weights for the equally pinned positive interpolatory rule; the code verifies all weights nonnegative and their sum one. The degree-16 replay takes BIG=6 and the degree-32 replay takes BIG=2. For panel average the degree-n Cauchy remainder at ratio ρ=1/(2 BIG), followed by positivity and exactness on the Taylor polynomial, implies error ≤4Mρ^(n+1) in one parameter and ≤8Mρ^(n+1) in two (successive one-parameter replacement). The checker adds these allowances on every panel, not a convergence-fit estimate.

For samples inside accepted panels, the code uses outward binary64 intervals to keep the tensor rule practical. Binary64 arithmetic conversion from dyadic BigInt is enclosed by immediate outward padding; the padding at least covers one local ulp (the absolute-value factor 2^−52 plus a strictly positive subnormal allowance). Every rounded arithmetic operation is separately enclosed. Any candidate square root is accepted only after directed squaring certifies both bounds; logarithms use a directed range-reduced atanh series with absolute tail, not the host logarithm. Interval partial sums use pairwise bins to avoid unnecessarily accumulating first-order error from the large individual sector masses. Consequently the narrow final intervals, obtained only after signed cancellation across sectors, are actual directed bounds and not comparisons of unbounded floats.

During exploratory localization only, a nonrigorous adaptive fan quadrature points to a likely low-root turn near (c,q)=(.1850173,.8465) with F_c≈.606 and F_qq≈.37. None of that determines the type or position of the actual critical event. The rigorous statements in this note are only the directed signs and intermediate crossings below.

## Exact receipts and what they locate

In the original undivided actual normalization the directed intervals are:
- q=.700: [0.0015291461218112086, 0.0015317977522499864].
- q=.846: [−0.0009389984975314294, −0.0009049220066117412].
- q=.930: [0.0007763773046463027, 0.0009417826458957281].

These force at least one sign-changing zero at the exact fixed c=.1835 in each separate q interval (.700,.846), (.846,.930). Both are actual intermediate origin-interior configurations. The strict signs persist on an unspecified open interval of nearby c values, so this is not an isolated numerical crossing. It does not assert that the two zeros belong to the same connected branch, and does not localize a zero of (F,F_q) or (F,F_c). In particular, the previously proved existence dichotomy remains unchanged.

The q=.846 replay uses the degree-16 rule. The two positive points use the degree-32 rule together with a stronger accepted-panel requirement that each relevant complex positive lower bound be at least a fourth of its real center, preventing overly pessimistic near-zero complex denominator guards. An earlier degree-32 trial without this strengthening straddled at q=.700 and is not used. The standalone sources below are ASCII LF with no terminal LF. Each accepted arithmetic run is the source reported; the explicit fail guard was added to the negative replay after its identical arithmetic completed.

A further critical-point certificate would require directed fan jets or a full rectangular sign barrier. The fixed sector coordinates here are suited to genuine parameter differentiation, including the edge-log term, without heuristic differences of two nearly canceled answers.

### Negative point, degree 16

SHA-256 `43a32b757f283c308fdf97e3fab3be3a153a1e86ce0908e27dea89e62335b461`, 14228 ASCII bytes.

```js
const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];

const Cct=[0,960736,3806023,8426519,14644661,22221488,30865828,40245484,50000000,59754516,69134172,77778512,85355339,91573481,96193977,99039264,100000000]; // rational Chebyshev-like nodes
const Gcd=(a,b)=>b?Gcd(b,a%b):a<0n?-a:a;
const Rat=(n,d=1n)=>{let g=Gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const Ra=(a,b)=>Rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rm=(a,b)=>Rat(a[0]*b[0],a[1]*b[1]);
const CW=Cct.map((ci,i)=>{let p=[Rat(1n)];for(let j=0;j<Cct.length;j++)if(i!==j){let a=Rat(-BigInt(Cct[j]),BigInt(ci-Cct[j])),b=Rat(100000000n,BigInt(ci-Cct[j])),v=[...p.map(x=>Rm(a,x)),Rat(0n)];for(let k=0;k<p.length;k++)v[k+1]=Ra(v[k+1],Rm(b,p[k]));p=v;}return p.reduce((a,b,j)=>Ra(a,Rm(b,Rat(1n,BigInt(j+1)))),Rat(0n));});
if(CW.some(x=>x[0]<0n)||CW.reduce(Ra,Rat(0n))[0]!==CW.reduce(Ra,Rat(0n))[1])throw "quadrature weights";
function atSeries(t,sg){let t2=pw(t,2),z=F(0),x=t;for(let j=0;j<48;j++){z=add(z,mul(F(sg===1?1:(j%2?-1:1),2*j+1),x));x=mul(x,t2);}let e=F(1,10n**34n)[1];return add(z,[-e,e]);}
const PI=sub(mul(F(16),atSeries(F(1,5),-1)),mul(F(4),atSeries(F(1,239),-1))), LOG2=mul(F(2),atSeries(F(1,3),1));
function logNeg(w){let k=0,v=w;while(v[1]<Q||v[0]<Q/2n){if(v[0]>=Q/2n)break;v=mul(two,v);k++;}return sub(mul(F(k),LOG2),mul(F(2),atSeries(div(sub(v,one),add(v,one)),1)));}

const absmax=a=>max(a.map(abs)),up=(a,b)=>-fl(-a*b,Q), B=(a,r=0n)=>[a,r], bJ=x=>B(x),
 ba=(a,b)=>B(add(a[0],b[0]),a[1]+b[1]), bn=a=>B(neg(a[0]),a[1]), bs=(a,b)=>ba(a,bn(b)),
 bm=(a,b)=>B(mul(a[0],b[0]),up(absmax(a[0]),b[1])+up(absmax(b[0]),a[1])+up(a[1],b[1])),
 bp=(a,n)=>{let z=B(one);while(n--)z=bm(z,a);return z;}, bl=a=>a[0][0]-a[1], bu=a=>absmax(a[0])+a[1];
const ll=F(1,32), lp=mul(F(-5),LOG2), H0=72, KP=17, BIG=6;
const wt=CW.map(w=>F(w[0],w[1])), st=Cct.map(h=>F(h,100000000));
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
const mid=(a,b)=>fl(a+b,2n), rr=(a,b)=>BigInt(BIG)*(b-a);
const panelBall=(a,b)=>B(pt(mid(a,b)),rr(a,b));
function integrate1(bnd,val){
 let stack=[[0n,Q]],out=F(0),np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=pt(b-a),A=F(0);for(let i=0;i<KP;i++)A=add(A,mul(wt[i],val(add(pt(a),mul(width,st[i])))));
 let E=mul(F(4n,12n**17n),[0n,p[0]])[1]+p[1];out=add(out,mul(width,add(A,[-E,E])));np++;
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
 let E=mul(F(8n,12n**17n),[0n,p])[1];out=add(out,mul(mul(X,Y),add(A,[-E,E])));np++;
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
 let E=dbi([0n,mul(F(4n,12n**17n),[0n,p[0]])[1]+p[1]])[1];dsum(out,dmu(width,da(dfinish(A),[-E,E])));np++;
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
 let E=dbi([0n,mul(F(8n,12n**17n),[0n,p])[1]])[1];dsum(out,dmu(dmu(X,Y),da(dfinish(A),[-E,E])));np++;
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

let j=846;let v=dpointF(F(367,2000),F(j,1000));text({j,z:v[0],panels:v[1]});if(v[0][1]>=0)throw "negative point guard";
```

### Positive points, degree 32

SHA-256 `32677af276c4c873bf2ba3b50cb0288e065eab45e496309dd335a48df9336c94`, 14454 ASCII bytes.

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

const absmax=a=>max(a.map(abs)),up=(a,b)=>-fl(-a*b,Q), B=(a,r=0n)=>[a,r], bJ=x=>B(x),
 ba=(a,b)=>B(add(a[0],b[0]),a[1]+b[1]), bn=a=>B(neg(a[0]),a[1]), bs=(a,b)=>ba(a,bn(b)),
 bm=(a,b)=>B(mul(a[0],b[0]),up(absmax(a[0]),b[1])+up(absmax(b[0]),a[1])+up(a[1],b[1])),
 bp=(a,n)=>{let z=B(one);while(n--)z=bm(z,a);return z;}, bl=a=>a[0][0]-a[1], bu=a=>absmax(a[0])+a[1];
const ll=F(1,32), lp=mul(F(-5),LOG2), H0=72, KP=33, BIG=2;
const wt=CW.map(w=>F(w[0],w[1])), st=Cct.map(h=>F(h,100000000));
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
 if(ld<=0n||dd<=0n||bl(t[0])<=0n||bl(t[1])<=0n||bl(t[2])<=0n||4n*ld<l[0][0]||4n*dd<D[0][0]||t.some(x=>4n*bl(x)<x[0][0]))return null;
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
 let DD=geomD(u,g,j,k,true),dd=bl(DD);if(dd<=0n||4n*dd<DD[0][0])return null;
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
const mid=(a,b)=>fl(a+b,2n), rr=(a,b)=>BigInt(BIG)*(b-a);
const panelBall=(a,b)=>B(pt(mid(a,b)),rr(a,b));
function integrate1(bnd,val){
 let stack=[[0n,Q]],out=F(0),np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=pt(b-a),A=F(0);for(let i=0;i<KP;i++)A=add(A,mul(wt[i],val(add(pt(a),mul(width,st[i])))));
 let E=mul(F(4n,4n**33n),[0n,p[0]])[1]+p[1];out=add(out,mul(width,add(A,[-E,E])));np++;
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
 let E=mul(F(8n,4n**33n),[0n,p])[1];out=add(out,mul(mul(X,Y),add(A,[-E,E])));np++;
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
 let E=dbi([0n,mul(F(4n,4n**33n),[0n,p[0]])[1]+p[1]])[1];dsum(out,dmu(width,da(dfinish(A),[-E,E])));np++;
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
 let E=dbi([0n,mul(F(8n,4n**33n),[0n,p])[1]])[1];dsum(out,dmu(dmu(X,Y),da(dfinish(A),[-E,E])));np++;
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

for(let j of [700,930]){let v=dpointF(F(367,2000),F(j,1000));text({j,z:v[0],panels:v[1]});if(v[0][0]<=0)throw "positive point guard";}
```
