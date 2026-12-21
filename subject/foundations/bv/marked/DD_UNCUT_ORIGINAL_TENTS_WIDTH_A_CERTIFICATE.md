# Both original named DD tent signs at the actual representative width L=A

Full uncut theorem: with the original exterior tents f0=tent_(A/2), g=tent_A and original old1 Gaussian exp[−(x1/L)^2], both named compensated DD labels (K4 cores N,D,N,D,D,N and N,N,D,N,N,N, DD ears, N,N,D exterior) have their strictly positive active orientation for every **L≥A**. This includes the actual finite representative width L=A, with an exact bound rather than interpolation from larger widths. Exterior reversal still negates the answer. No sign below A, narrow crossover, or arbitrary width assertion is made.

This sharpens the *native positive kernel itself*, keeps the radial Gamma marker cap and split covariance structure of the previous moderate-width proof, and uses a sharper analytic exponential integral for width loss. The rational rectangle size remains 32×32 per elementary comparator throughout.

## Sharper native K: exact removed-conductance phase averages

Use the original notation t∈(0,1), l=1−t,r<1/(tl) and the exact positive K_t(r) kernel. In its w integral change X=(w+l²)^(-1/2), uniform under the remaining primitive. Its upper endpoint is Xmax=1/√l and lower endpoint Xmin=√[r/(1+l²r)]; put s=Xmin/Xmax. The normalized phase
  a=(1−wr)/(1−tlr)=(1−s²/(X/Xmax)²)/(1−s²)
lies in [0,1]. Direct integrals over X/Xmax uniform on [s,1] give
  E a=1/(1+s), E a²=(s+3)/[3(1+s)^2], E a³=(s²+4s+5)/[5(1+s)^3].
The prior constant and width certificates upper-bounded this phase power a^(3/2) by one. Since √a≤1−(1−a)/2−(1−a)^2/8, its average is at most
  H(s)−s(1+4s)/[60(1+s)^3],  H(s)=(3+2s)/[3(1+s)^2].
This already gives a large improvement without any finer native boxes.

Keep also the positive angular integrand G(ξ)=Φ(ξ)/ξ^(3/2)=∫₀¹√u/(1−ξu)^(1/2) du. It is increasing convex, with G(0)=2/3 and G(1)=π/2. In the w integral its argument is ξ=t+l v with v=tl/w, and its chord bound is
  G(ξ)/(π/2) ≤ 1−(43/75)l(1−v),
using π>25/8. This applies directly to Φ(ξ)/(w+l²)^(3/2)=G(ξ) t^(3/2) w^(−3/2), or equivalently to the usual bound Φ(ξ)≤π/2 through Φ(ξ)≤G(ξ) on [0,1]. In the flat X average used here, use the latter inequality, so the preceding phase moments are unaffected. Since 1−v≥(1−tlr)(1−a), the subtracted part is bounded below using a^(3/2)≥a² and
  E[a²(1−a)]=2s(s+4)/[15(1+s)^3] ≥ (E a−E a²)/2=s/[3(1+s)^2].
Thus every one-sided native upper from the earlier replays gains the additional valid nonnegative factor
  H(s) − s(1+4s)/[60(1+s)^3] − (43/75)l(1−tlr) s/[3(1+s)^2].
For a monotone corner rectangle use the lower s bound in every term: H decreases, while the two subtracted s functions increase on [0,1]. Use also the lower l and lower 1−tlr at corners. This gives a certified cell upper, never relying on the unknown sign of a mixed chart. It is an improvement on the actual positive time majorant, not an assertion of pointwise sign of the original mark.

## Exact bounds with the new native factor

The rest of each native comparator is unchanged from DD_UNCUT_ORIGINAL_TENTS_WIDTH_5_OVER_2_CERTIFICATE.md and DD_UNCUT_ORIGINAL_TENTS_MODERATE_GAUSSIAN_CERTIFICATE.md. In particular bare/Wick angle refinements and covariance sign halves are exactly the same. The 32×32 sums in DD_UNCUT_ORIGINAL_TENTS_WIDTH_A_REPLAY.js are exact positive integer/corner bounds including the factor above. Their strict outer rational uppers (units 10^(−6)) are:
                           b≥0      b<0
  constant bare A0 cap     9488     3741
  constant Wick cap        7353     1829
  width bare total        15028    21207
  width Wick total         7353     1829
  width bare tail C0       31705    12243
  width Wick tail C2       23362     6245
The signs retain the complete physical fold: positive part comparator uses constant bare b≥0 plus constant Wick b<0, and negative part uses their reverse. Thus −.011094<J<.011317 and, with E=5/126, O_−(0)>.01704 and O_+(0)>.01749. For width loss, the minus adverse total is ≤.021207+.007353 and tail caps are bare b<0 and Wick b≥0; the plus adverse total is ≤.015028+.001829 and tail caps bare b≥0 and Wick b<0. These are the same covariance one-sided arguments as before, now with substantially tighter exact native weights.

## Exact unit-width tent loss

Take v0=1/2 in the positive mass-preserving angular comparator of the 7A/4 certificate. For m=2 or 3 radial Gamma shape, the width-dependent ear cap uses one a≥1 and the other a≥1/9, so it is bounded by 2F_m with
  F_m ≤ (F_m(1)+F_m(1/9))/2,  F_m(a)=E[√(Z/(Z+a p))],  Z~Gamma(m,1), p~Gamma(4,1).
The nomenclature here uses F_m both for the average cap and its single-argument function; the right side defines the bound. In the Beta(4,m) variable U=p/(p+Z), the same quantity admits positive series
  F_m(a)=F_m(1) Σ_{j≥0} (1/2)_j (4)_j [(m+9/2)_j j!]^(-1) (1−a)^j.
At a=1/9 retain terms through j=24; each subsequent term ratio is ≤8/9, so the remaining upper is eight times the last term. The exact replay yields F_2<.7104 and F_3<.7767 for the average caps. Preserve the positive comparator density C v on [0,v0] and atom M−C v0²/2 at v0, as in the earlier mass-preserving proof. The replay confirms the atom is strictly positive for both labels. Hence the exact comparator loss at d=L/A is decreasing, and it suffices to evaluate at d=1.

For damping g_R(v)=1−exp(−R²/v²) with a=R²/v0²≤1, the exact tail integral is
  ∫₀^v0 v g_R(v)dv=(R²/2)[(1−e^(−a))/a+E1(a)].
The bracket equals 1−γ−log a+Σ_{j≥1} (−1)^(j+1) a^j/[j(j+1)!]; this is the standard exponential-integral expansion obtained by integrating its derivative and using the Euler constant limit. At a≤1 its alternating correction is bounded above by a/2−a²/12+a³/72. For the atom at v0 use the exact 5th-order upper a−a²/2+a³/6−a⁴/24+a⁵/120. Thus all original exterior tent integrations at d=1 are elementary moments m_j=E[(|x0|/A)^j] and mlog=269/12000. The replay derives these moments from the tent polynomial, and certifies γ>57/100 from H80−log81 using log81=4 log3 with the finite atanh upper series (Euler's familiar lower sequence H_n−log(n+1)<γ). No fixed time or width sample is taken.

Combining the exact outer caps, positive comparator, Beta series and tent moments gives one-sided **normalized** width losses <.016982 for minus and <.013380 for plus at L=A, below their respective strict constant gaps .01704 and .01749. The resulting normalized positive margins exceed .000058 and .004110, respectively. Multiplication by the physical exterior mass 5/48 gives the actual signs. Monotonicity of the positive loss comparator, not monotonicity of the unknown actual signed amplitude, proves every larger width. DD_UNCUT_ORIGINAL_TENTS_WIDTH_A_REPLAY.js executes all stated finite rational checks; no printed decimal enters a sign decision.

## Exact directed replay

```javascript
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

function runC(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num,b1den,b2num,b2den,cnum,cden;
  if(wick){
    b1num=Z*Z*Y; b1den=2n*(n*n*n+Z*Z*(2n*Y-n));
    b2num=which===0?n-y:Y-n; b2den=n;
    let yy=which===0?Y:y,T=n*n-Z*Z, qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*Z*Z*yy;
    cnum=24n*(2n*qd*qd-qn*qn); cden=50n*qd*qd;
  }else{
    b1num=(n*n-z*z)*n; b1den=n*n*n+z*z*(2n*y-n);
    let yy=which===0?Y:y;
    b2num=yy*(2n*n-yy)*(which===0?n-y:Y-n); b2den=4n*n*n*n;
    yy=which===0?y:Y;
    let T=n*n-z*z,qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*z*z*yy;
    cnum=16n*qd*qd+9n*qn*qn; cden=25n*qd*qd;
  }
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*cnum*hn,b1den*b2den*A_den*S*cden*hd);
 }
 let den=(wick?6n:12n)*S*n*n, num=5n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
function runBare(n0,which){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let zz=2n*Y<n?Z:z;
  let b1num=Y*n*n, b1den=2n*(n*n*n+zz*zz*(2n*Y-n));
  let b2num=which===0?n-y:Y-n,b2den=n;
  let yy=which===0?y:Y, T=n*n-z*z, qn=T*(which===0?n-yy:yy-n),qd=T*n+2n*z*z*yy;
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*(16n*qd*qd+9n*qn*qn)*hn,b1den*b2den*A_den*S*25n*qd*qd*hd);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
const upRoot=(a,b)=>{let q=ceil(a*S*S,b), z=isqrt(q);return z*z===q?z:z+1n};
const downRoot=(a,b)=>isqrt((a*S*S)/b);
function runMass(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=downRoot(Q_num,Q_den);
  let num=(S-QL)*(which===0?n-y:Y-n), den=S*n;
  let pU_num=(n*n-z*z)*n,pU_den=pU_num+2n*z*z*y;
  let pL_num=(n*n-Z*Z)*n,pL_den=pL_num+2n*Z*Z*Y;
  if(2n*Z<=n){
    let g=which===0?Y:y;
    let wnum=g*(2n*n-g),wden=4n*n*n;
    let dh=(2n*y<n?Z:z);
    let dnum=n*n*n+dh*dh*(2n*y-n), dden=n*n*n;
    num*=upRoot(n*n-z*z,n*n)*wnum*upRoot(wnum,wden)*dden*dden;
    den*=S*wden*S*dnum*dnum;
  }else{
    let pp=pL_den-pL_num, gy=2n*n-y;
    num*=upRoot(pU_num,pU_den)*pp*upRoot(pp,pL_den)*n**3n*gy*upRoot(gy,2n*n);
    den*=S*pL_den*S*8n*z**3n*2n*n*S;
  }
  if(wick){num*=4n*(pL_den-pL_num);den*=pL_den;}
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
 total+=ceil(num*S*hn,den*hd);
 }
 let den=30n*S*n*n,num=64n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

function confirm(o,x){if(BigInt(o.upper_num)*1000000n>=x*BigInt(o.upper_den))throw Error("native integer cap");return o;}
const cBP=confirm(runC(32,0,0),9488n),cBN=confirm(runC(32,1,0),3741n),cWP=confirm(runC(32,0,1),7353n),cWN=confirm(runC(32,1,1),1829n);
const mBP=confirm(runBare(32,0),15028n),mBN=confirm(runBare(32,1),21207n);
const tBP=confirm(runMass(32,0,0),31705n),tBN=confirm(runMass(32,1,0),12243n),tWP=confirm(runMass(32,0,1),23362n),tWN=confirm(runMass(32,1,1),6245n);
const ga=(a,b)=>b?ga(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{let d=ga(a,b);return[a/d,b/d];}, add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function Fcap(k){let F1=f(1n);for(let j=0n;j<4n;j++)F1=mul(F1,f(2n*(k+j),2n*(k+j)+1n));let p=f(1n),sum=f(1n);for(let j=1n;j<=24n;j++){p=mul(p,f(8n*(2n*j-1n)*(j+3n),9n*j*(2n*j+2n*k+7n)));sum=add(sum,p);}return mul(F1,mul(f(1n,2n),add(f(1n),add(sum,mul(f(8n),p)))));}
if(!lt(Fcap(2n),f(7104n,10000n))||!lt(Fcap(3n),f(7767n,10000n)))throw Error("Beta upper");
let log3=f(0n);for(let j=0n;j<9n;j++)log3=add(log3,f(2n,(2n*j+1n)*2n**(2n*j+1n)));log3=add(log3,f(8n,57n*2n**19n));
let H80=f(0n);for(let i=1n;i<=80n;i++)H80=add(H80,f(1n,i));
if(!lt(f(57n,100n),sub(H80,mul(f(4n),log3))))throw Error("Euler bound");
function moment(n){let p=n+1n;return mul(f(24n,5n),add(sub(f(1n,p*2n**p),f(3n,(p+1n)*2n**(p+1n))),f(2n,(p+2n)*2n**(p+2n))));}
let M2=moment(2n),M4=moment(4n),M6=moment(6n),M8=moment(8n),M10=moment(10n),ML=f(269n,12000n);
function loss(m,b,w){
 let MM=add(f(5n,126n),f(2n*m,1000000n));
 let C=add(mul(f(16n,9n),mul(f(7104n,10000n),add(f(5n,48n),f(2n*b,1000000n)))),mul(f(320n,81n),mul(f(7767n,10000n),f(2n*w,1000000n))));
 let atom=sub(MM,mul(f(1n,8n),C));
 if(!lt(f(0n),atom))throw Error("positive comparator");
 let at=add(sub(add(sub(mul(f(4n),M2),mul(f(8n),M4)),mul(f(32n,3n),M6)),mul(f(32n,3n),M8)),mul(f(128n,15n),M10));
 let tail=add(sub(add(add(mul(f(43n,200n),M2),ML),M4),mul(f(2n,3n),M6)),mul(f(4n,9n),M8));
 return add(mul(atom,at),mul(C,tail));
}
if(!lt(loss(28560n,12243n,23362n),f(16982n,1000000n)))throw Error("minus width loss");
if(!lt(loss(16857n,31705n,6245n),f(13380n,1000000n)))throw Error("plus width loss");
if(!lt(f(1704n,100000n),sub(f(5n,126n),f(22634n,1000000n))))throw Error("minus gap");
if(!lt(f(1749n,100000n),sub(f(5n,126n),f(22188n,1000000n))))throw Error("plus gap");
console.log("Both original fully uncut named DD tents certified for L>=A.");
```
