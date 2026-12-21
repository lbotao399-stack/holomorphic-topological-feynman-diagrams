# Strictly positive asymptotically narrow sign for the ORIGINAL second DD tent label

For the actual named compensated DD old core (N,N,D,N,N,N), DD sourced ear, N,N,D exterior, with the original exterior tents and the original zero-centered Gaussian at old1, the full uncut inverse-ratio Mellin coefficient is strictly positive:
  m_+(−1/2)=E_inv+2J_inv > 0.00058.
Therefore this **individual physical label** has the positive active orientation for every sufficiently small positive L/A; no signed exterior contrast or auxiliary conductance window is imposed. Its previously certified large-width interval remains true; this does not assert positivity in the intervening widths or a no-crossover theorem. The other original named label (E−2J) does not follow from this adverse bound.

The two exact rational replays in the [active comparator note](DD_UNCUT_INVERSE_MELLIN_TWO_SHAPE_COMPARATOR.md#directed-integer-replays-for-the-two-disjoint-positive-active-contributions) give lower bounds >0.024022 and >0.002178, respectively (their exact fractions are printed and satisfy the stricter inequalities by rational multiplication). Hence E_inv>0.026200. We prove the true mixed inverse adverse loss −J_inv<0.01281, using only positive two-dimensional intervals after exact angular integration.

## Angular estimate on one native shape box

Set t=1−z², l=z², y=t r/(1+t²r), so (z,y)∈(0,1)², b=Cov(x,y)=(1−2y)/(1−ty), and α=Var x=(1−ty)^(-1). By the exact folded sign argument in DD_UNCUT_INVERSE_MELLIN_TWO_SHAPE_COMPARATOR.md, the **only** adverse terms for E+2J are bare on y>1/2 and Wick on y<1/2; each is an unsigned integral over the actual conditional paired Gaussian. Standardize x,y to unit marginals and put u=|standardized x/standardized y|, q=|b|/√(α P) and d=√(α/P), P=Var y. Then the physical absolute ratio is d u, with
  d=√[t/(t+4ly)], q=d|1−2y|.
The signed-folded standardized bare density at correlation q>0, after removing its sign, is
  B_q(u)=sqrt(1−q²)/π [1/k_−−1/k_+],
and the corresponding Wick density divided by lα is
  T_q(u)=2(1−q²)^(3/2)u²/π [1/k_−²−1/k_+²],
where k_±=1+u²±2qu. For example the ratio constraint leaves an exponential squared radial variable and the Wick factor adds its second endpoint moment. Their exact masses are 2 arcsin(q)/π and (2/π)[arcsin(q)+q sqrt(1−q²)]. The latter also follows by differentiating the bivariate Gaussian sign correlation under x² reweight.

On a native box obtain q_lo,q_hi,d_lo,d_hi by monotonic corners of t,z,y: d decreases in z and y, and q decreases in z, decreases in y on the left half and increases in y on the right half. In the positive rational parts of B,T, increasing q increases the difference (write as 4qu/[(1+u²)²−4q²u²] and its squared analog). Thus evaluate the ratio kernels at q_hi and rescale them by sqrt[(1−q_lo²)/(1−q_hi²)] or its cube, respectively. Use the upper lα corner for Wick, since l/(1−(1−l)y) increases in both l,y.

The inverse-ear absolute cap is one for physical ratio w=du≤1. It further improves to .85 for w≤1/2, by the elementary bound |q f'_λ(q)|≤2/(3√3) for all λ, giving inverse-ear amplitude ≤[2/(3√3 w)] log[(1+w)/(1−w)]≤4 log3/(3√3)<.85 at w=1/2. For w≥1, the radial ear sum gives a better universal cap than 2/w **after the positive radial precision interpolation of each folded difference**: it is at most (1+F_m(1))/w, with m=2 bare, m=3 Wick and F_m(a)=E sqrt[Z/(Z+a p)], Z~Gamma(m,1). Indeed both ear factors individually ≤1, and the term with residual width 1−|y/x| uses a≥1 because k r≥(1−|y/x|)²[1+(2−t)²r] on the interpolated segment, exactly as in the original width certificate. Thus F_2(1)=128/231<.555 and F_3(1)=640/1001<.64 give respective caps 1.555/w and 1.64/w. For a shape box the effective angular cap is therefore .85 on u≤d_hi^(-1)/2, 1 on the rest of u≤d_hi^(-1), and c_m/(d_lo u) above. On the intermediate region where shape variation can place w below one but u>d_hi^(-1), the latter upper is still ≥1, so remains valid. These bounds are applied to the positive b-sector density before native integration.

The resulting angular integrals are elementary. For bare, using ratio inversion of B_q, the upper bracket after removing 2/π is
  arcsin(q)+sqrt(1−q²)[(c_m/d_lo) ∫₀^(d_hi) v Δ1(v)dv−∫₀^(d_hi) Δ1(v)dv−.15∫₀^(d_hi/2) Δ1(v)dv],
where Δj(v)=k_−^(-j)−k_+^(-j)≥0. For Wick the bracket after removing 2/π is
  arcsin(q)+q sqrt(1−q²)+(1−q²)^1.5[(c_m/d_lo)∫₀^(d_hi) v Δ2(v)dv−∫₀^(d_hi)Δ2(v)dv−.15∫₀^(d_hi/2) v²Δ2(v)dv].
Here the high-u tail inversion for T has density v^(-2)T_q(v), while its low-u subtraction uses v². Primitive formulas are as in DD_UNCUT_INVERSE_MELLIN_TWO_SHAPE_COMPARATOR.md. These are exact angular integrals of the step comparator; no angular grid and no approximation to the signed real integral is made.

## Native rectangle certificate and omitted strips

The actual positive K_t integrates in (z,y) under the improved cutoff-free upper density
  (5/6) y(1−y)^2 sqrt(R)/[D(1+s)] H2,
  D=t(1−y)+l y, R=(1−y)/(1−ty), s=√(l y/D),
where H2 is the three-term phase/chord upper from the L=A proof, applied at the actual shape or interval bound. In particular K≤(5/6)(1−y) since y(1−y)/D≤1. At each shape the adverse conditional integrated bare/Wick cap is ≤2: the inverse-ear cap ≤2 and the bare Gaussian sign positivity give the bare bound; for Wick use the same bound with l Var x<1. The sharper caps 2q(16+9q²)/25 (bare sign correlation) and 2l|b| (Wick, since x²|y/x||W|≤2|xy| and sign pairing recovers |E xy|) may be intersected with the angular upper, as done in the replay.

Put δ=2^(−13). The central square [δ,1−δ]^2 is split along each half by eight uniform subdivisions per dyadic annulus, giving 192 intervals per coordinate and 36864 boxes. Each box uses a directed interval upper of the K function above, the exact angle comparator at the monotone q,d corners, and its exact dyadic area. Elementary log and atan bounds in the replay use directed binary64 arithmetic and finite convergent power-series remainders; π is enclosed by the Machin combination of those same interval atan series. Products, sums and square-root brackets are individually outward rounded, and final tests compare to downward-rounded rational thresholds. There is no point sampling of an unbounded angle integrand. The actual replay the replay below gives sums less than 7798/10^6 for Wick-left and 4886/10^6 for bare-right (unrounded upper outputs about .007797391606651 and .004885984578436). The former two positive thresholds, not any printed binary decimals, enter the sign test.

On the discarded four shape strips the combined upper loss is <δ. For z≤δ use K≤(5/6)y(1−y)/t and t≥1−δ²; with adverse mark cap two this costs ≤5δ/[18(1−δ²)]<3δ/10. For z≥1−δ use K≤(5/6)(1−y)²/l and l≥(1−δ)², costing ≤5δ/[9(1−δ)²]<3δ/5. On y≤δ split z≤1−√δ (so t≥√δ and K≤(5/6)y/√δ) and its complement (K≤5/6); together they cost ≤(5/2)δ^(3/2). The top y strip costs ≤(5/6)δ² from K≤(5/6)(1−y). With √δ<1/90 these sum to less than δ. Intersection double counts only in the safe direction. Thus the total mixed adverse loss is <(7798+4886)/10^6+1/8192<.01281.

Finally the exact original-tents narrow expansion gives K_+(L)=(√π/4) m_+(−1/2)(L/A)+o(L/A). Since m_+(−1/2)>.026200−2(.01281)=.00058, this certifies the individual actual original tent sign for all sufficiently narrow finite widths without extrapolation from the unit-width result. The proof gives no explicit narrow threshold and no sign of the other named component or of a possible intervening crossover.


## Cold-replayed directed shape certificate

```javascript
const dv=new DataView(new ArrayBuffer(8));
function up(x){if(x===Infinity)return x;if(x===0)return Number.MIN_VALUE;dv.setFloat64(0,x);dv.setBigUint64(0,dv.getBigUint64(0)+(x>0?1n:-1n));return dv.getFloat64(0);}
const dn=x=>-up(-x), I=x=>[x,x];
function add(a,b){return[dn(a[0]+b[0]),up(a[1]+b[1])]}
function neg(a){return[-a[1],-a[0]]}
const sub=(a,b)=>add(a,neg(b));
function mul(a,b){let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[dn(Math.min(...z)),up(Math.max(...z))]}
function div(a,b){if(b[0]<=0)throw 0;return mul(a,[dn(1/b[1]),up(1/b[0])]);}
const im=(a,x)=>mul(a,I(x)), one=a=>sub(I(1),a);
function sq(a){return[a[0]*a[1]<=0?0:dn(Math.min(a[0]*a[0],a[1]*a[1])),up(Math.max(a[0]*a[0],a[1]*a[1]))]}
function sqrt1(x){if(x<=0)return I(0);let v=Math.sqrt(x),a=dn(v),b=up(v);while(up(a*a)>x)a=dn(a);while(dn(b*b)<x)b=up(b);return[a,b]}
function rt(a){return[sqrt1(a[0])[0],sqrt1(a[1])[1]]}
const clip=(a,l,h)=>[Math.max(a[0],l),Math.min(a[1],h)];
const pi=sub(im(atan0(div(I(1),I(5))),16),im(atan0(div(I(1),I(239))),4)); // 25/8 < pi < 101/32, e.g. Machin plus alternating sums
const ps=div(I(5),im(pi,64));
function atan0(x){let p=x, xx=sq(x), a=I(0);for(let j=0;j<15;j++){let term=div(p,I(2*j+1));a=j%2?sub(a,term):add(a,term);p=mul(p,xx);}let pe=div(p,I(31)),e=Math.max(-pe[0],pe[1]);return[dn(a[0]-e),up(a[1]+e)];}
const halfAtan=atan0(I(.5));
function at(x){if(x[1]<=.5)return atan0(x);return add(halfAtan,atan0(div(sub(x,I(.5)),add(I(1),im(x,.5)))));}
function phiPt(x){if(x<=0)return I(0);if(x>=1)return im(pi,.5);let X=I(x), y=one(X);let th=x<=.5?at(rt(div(X,y))):sub(im(pi,.5),at(rt(div(y,X))));return clip(sub(th,rt(mul(X,y))),0,pi[1]/2);}
function phi(x){x=clip(x,0,1);return[phiPt(x[0])[0],phiPt(x[1])[1]]}
function ff(z,k2){function f(x,k,lo){if(x===0)return 0;if(k===0)return Math.sign(x);const y=div(I(x),rt(add(I(k),sq(I(x)))));return y[lo?0:1];}return clip([f(z[0],k2[z[0]>=0?1:0],true),f(z[1],k2[z[1]>=0?0:1],false)],-1,1);}

function logSmall(a) { // |a|<=1/3
 let t=a,u=sq(a),s=I(0);for(let k=0;k<20;k++){s=add(s,div(t,I(2*k+1)));t=mul(t,u);}
 let err=div(t,im(one(u),41));let e=Math.max(-err[0],err[1]);return im([dn(s[0]-e),up(s[1]+e)],2);
}
let ln2=logSmall(div(I(1),I(3)));
function logPt(a){let n=0;while(a>=2){a/=2;n++}while(a<1){a*=2;n--}return add(logSmall(div(sub(I(a),I(1)),add(I(a),I(1)))),im(ln2,n));}
function logI(a){return [logPt(a[0])[0],logPt(a[1])[1]]}
function atanP(a){if(a<0)return neg(atanP(-a));if(a>1)return sub(im(pi,.5),at(div(I(1),I(a))));return at(I(a));}
function atanI(a){return[atanP(a[0])[0],atanP(a[1])[1]]}
function abs(a){return [a[0]*a[1]<=0?0:Math.min(Math.abs(a[0]),Math.abs(a[1])),Math.max(Math.abs(a[0]),Math.abs(a[1]))]}

function primitive(a,d,c,D,w,mode){
 let s=rt(D),k=add(add(mul(a,sq(w)),im(mul(d,w),2)),c);
 let I0=div(sub(atanI(div(add(mul(a,w),d),s)),atanI(div(d,s))),s);
 if(mode===0)return I0;
 let I1=sub(div(logI(div(k,c)),im(a,2)),mul(div(d,a),I0));
 if(mode===1)return I1;
 let H0=div(add(sub(div(add(mul(a,w),d),k),div(d,c)),mul(a,I0)),im(D,2));
 if(mode===2)return H0;
 const H1=sub(div(sub(div(I(1),c),div(I(1),k)),im(a,2)),mul(div(d,a),H0)); if(mode===3)return H1;return div(sub(sub(I0,im(mul(d,H1),2)),mul(c,H0)),a);
}
function qd(z,y,g){
 let l=sq(I(z)),t=one(l),Y=I(y),d=rt(div(t,add(t,im(mul(l,Y),4))));
 return [mul(d,abs(sub(I(1),im(Y,2)))),d];
}
function upper(z,y,g){
 let l=sq(z),t=one(l),Y=one(y),D=add(mul(t,Y),mul(l,y)),R=div(Y,one(mul(t,y))),s=rt(clip(div(mul(l,y),D),0,1));
 let H=div(add(I(3),im(s,2)),im(sq(add(I(1),s)),3));let H2=div(mul(s,add(I(1),im(s,4))),im(mul(sq(add(I(1),s)),add(I(1),s)),60));
 let rho=clip(div(mul(l,y),one(mul(t,y))),0,1);
 let H3=mul(div(I(43),I(225)),mul(mul(l,one(rho)),div(s,sq(add(I(1),s)))));
 H=clip(sub(sub(H,H2),H3),0,1);
 let k=im(mul(mul(mul(y,sq(Y)),rt(R)),H),5);
 let K=div(k,im(mul(D,add(I(1),s)),6))[1];
 K=Math.min(K,mul(Y,div(I(5),I(6)))[1]);
 let dhi=qd(z[0],y[0],g)[1][1],dlo=qd(z[1],y[1],g)[1][0];
 let qhi=qd(z[0],y[g?1:0],g)[0][1],qlo=qd(z[1],y[g?0:1],g)[0][0];
 if(qhi>=1)throw Error("shape cutoff too small");
 let alphaL=div(I(l[1]),one(mul(t,y)));
 // Use monotone l/(1-(1-l)y), not correlated t,l box.
 alphaL=div(I(l[1]),one(mul(one(I(l[1])),I(y[1]))));
 let babs=abs(div(sub(I(1),im(y,2)),one(mul(t,y))));
 let cap=g?im(mul(I(qhi),add(div(I(16),I(25)),mul(sq(I(qhi)),div(I(9),I(25))))),2)[1]:im(mul(l,babs),2)[1];
 let Q=I(qhi),Dq=one(sq(Q)),dt=rt(Dq), scale=rt(div(one(sq(I(qlo))),Dq));
 let ww=I(dhi),fac=g?div(I(311),I(200)):div(I(41),I(25));
 let P=(j,v=ww)=>sub(primitive(I(1),neg(Q),I(1),Dq,v,j),primitive(I(1),Q,I(1),Dq,v,j));
 let angle=atanI(div(Q,dt));
 let out;
 if(g)out=im(div(mul(scale,add(angle,mul(dt,sub(sub(mul(div(fac,I(dlo)),P(1)),P(0)),mul(div(I(3),I(20)),P(0,im(ww,.5))))))),pi),2);
 else {let core=add(add(angle,mul(Q,dt)),mul(mul(Dq,dt),sub(sub(mul(div(fac,I(dlo)),P(3)),P(2)),mul(div(I(3),I(20)),P(4,im(ww,.5))))));out=im(div(mul(mul(alphaL,mul(scale,sq(scale))),core),pi),2);}
 return up(K*Math.min(out[1],cap));
}
function gen(D,k){let a=[2**(-D)];for(let j=D;j>1;j--)for(let i=1;i<=k;i++)a.push(2**(-j)*(1+i/k));return a.concat(a.slice(0,-1).reverse().map(x=>1-x));}
function run(D,k){
 let p=gen(D,k),sum=[0,0],n=0;
 for(let i=0;i<p.length-1;i++)for(let j=0;j<p.length-1;j++){
 let z=[p[i],p[i+1]],y=[p[j],p[j+1]],g=Number(y[0]>=.5);
 let V=up((z[1]-z[0])*(y[1]-y[0]));sum[g]=up(sum[g]+up(V*upper(z,y,g))); n++;}
 return {D,k,n,sum,all:up(up(sum[0]+sum[1])+2**(-D))};
}

const r=run(13,8);
// Compare binary upper outputs to a downward-rounded rational threshold.
if (!(r.sum[0]<dn(7798/1000000) && r.sum[1]<dn(4886/1000000))) throw Error("native interior bound");
// Tail strictly < delta; exact integer comparison with 1281/100000.
if ((7798n+4886n)*8192n+1000000n >=12810n*8192n) throw Error("sum threshold");
console.log(r);
```
