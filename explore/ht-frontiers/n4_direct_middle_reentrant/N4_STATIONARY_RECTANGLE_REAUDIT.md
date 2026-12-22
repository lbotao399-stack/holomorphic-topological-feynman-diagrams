# Independent repair audit: the original N4 three-face rectangle does NOT use the affected parameter near-fan numerator

The rectangle uses two logically separate bounds in the original stationary-rectangle certificate. Scalar quadrature at every real rational interpolation node sets no origin/pin parameter balls; parameters are held fixed while angular/radial arguments vary. Thus its B(g.ts[2]) is the correct origin interval. Its interpolant remainder derives from the original radial subtraction on a fixed tail, not the recently repaired rationalized numerator over complex parameter balls. This note checks that independent modulus bound from scratch. The original three-face existence argument is reinstated; it yields an interior simultaneous zero of F and its q derivative, without classifying its local type. The parameter-jet verifier is separate.

## Phase and origin bound

At all three complex disk centers, .185<c0<.1851, 1.384<theta0=arccos(c0)<1.385, 1.168<phi0=q0 theta0<1.176, .38<cos(phi0)<.4, .91<sin(phi0)<.94, d0=sqrt(1−c0²)>.982. Hence b0=c0/(c0+cos(phi0))<.3277. The smallest center barycentric share is greater than (1−.3277−.3277*.94/.982)/2>.179, and all center shares are <.5 (sin(phi0)/d0<1).

At fixed top c on the q disk of radius .05, |delta phi|<.06925 and |delta sin(phi)|, |delta cos(phi)|<.0695 by cosh(.06925)<1.003. The perturbation denominator stays >.4955 in modulus. Thus |delta b|<.3277*.0695/.4955<.0461, and for z=b sin(phi)/d, |delta z|<(.0461*.94+.3738*.0695)/.982<.071. Each origin share changes by less than .059.

On each fixed-q side c disk of radius .02, |c|<.2051, |d|>.978, |d'|<.21, |theta'|<1.023, |delta sin(phi)|,|delta cos(phi)|<.0174 from q≤.849 and cosh(.0174)<1.001. The denominator modulus is >.5276. The centered identity
delta b=[(delta c) cos(phi0)−c0 delta cos(phi)]/[(c+cos(phi))(c0+cos(phi0))]
gives |delta b|<(.02*.4+.1851*.0174)/(.5276*.565)<.038. The delta of sin(phi)/d is <.0174/.978+.94*.0042/(.978*.982)<.022, hence |delta z|<.038*.94/.982+.3657*.022<.045. Each share changes by less than .042. Thus on all disks Re t_i^0>.11, |t_i^0|<.7, and for each real edge share e_i in [0,1], |e_i−t_i^0| ≤ max(t_i^center,1−t_i^center)+.059<1.

## Edge denominator

For the shortest rear edge use D=(2u−1)^2+4u(1−u) sin²(alpha) with alpha=theta(1−q)/2. At top center alpha>.106, and the complex radius is <.035. At either side center alpha>.104, its radius is <.002. In both, Re sin²(alpha)>sin²(.071)−sinh²(.035)>.003, since sin(.071)>.0709 and sinh(.035)<.0351. The other rear edge uses alpha=theta(1+q)/2, whose real part stays in (1.24,1.32) and imaginary magnitude is below .035; sin(1.24)>.9 gives the stronger bound. The direct-direct edge's c² has real part >.165²−.02²>.003. Thus Re D>.003 on every real-u edge. Every pin component has modulus <2, so |D|<8. Positive-real D powers have the same analytic branches as at the real centers.

## Independent original radial majorant

Use a=1/32 and first subtract the Taylor polynomial of W(lambda)=sqrt(t_+ t_- /t_r) on |lambda|≤R=1/16. There |t_i|<.7+R, Re t_i>.11−R, so |W|<8 and each Taylor coefficient has magnitude <=8 R^−n. Let m=L−2=1 or 3. The finite part of the row on [0,a], including its +a_m log D/2 term, is bounded by

8 a^(−m) sum_{n<m} (a/R)^n/(m−n) + 8R^(−m) |log a + (1/2)log D| + 8R^(−m) sum_{k>=1} (a/R)^k/k.

Here |log a + (log D)/2|<7 from .003<|D|<8 and |arg D|<pi/2. For m=3 the three bounds are respectively <219000, 229376 and 32768; m=1 is smaller. This is far below 750000. For real lambda>=a the unchanged original density satisfies |W|<=4(1−lambda)^−1/2 since |t_±|<=1 and Re t_r>.11(1−lambda). For the worst L=5, split at 1/2 and use respectively (1−lambda)^−1/2<1.5 and lambda^(−4)<=16. The two tail bounds are <65536 and <128, so below 90000 even together. This argument does not involve the rationalized numerator with uncertain t_r^0.

For either L, each sector contributes less than 10^6*.7*(.003)^−5/2. Sum three sectors and absolute coefficients 9 and 1, obtaining |F|<10^14. This revalidates the independent parameter Cauchy interpolation bounds for all faces; fixed-pass scalar node receipts are unchanged. Explicit trig/basic rational checks ran PASS in an independent Node replay below. SHA-256 ece2967104ec147fc057e62e8ed0cbcbd1e65000679fbd9a528797a2417736f1.

```javascript
const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const pI=(a,n)=>{let v=F(1);while(n--)v=mul(v,a);return v;};
function tc(a,sine){let z=F(0),k=sine?1:0;for(let j=0;j<=8;j++){let n=2*j+k,f=1n;for(let m=2n;m<=n;m++)f*=m;z=add(z,mul(F(j%2?-1:1,f),pI(a,n)));}
 let n=18+k,f=1n;for(let m=2n;m<=n;m++)f*=m;let E=div(pI(a,n),F(f))[1];return [z[0]-E,z[1]+E];}
const low=(x,y)=>{if(x[0]<=y[1])throw "low";},high=(x,y)=>low(y,x);
low(tc(F(1384,1000),false),F(1851,10000));high(tc(F(1385,1000),false),F(185,1000));
low(tc(F(1176,1000),false),F(38,100));high(tc(F(1168,1000),false),F(4,10));
low(tc(F(1168,1000),true),F(91,100));high(tc(F(1176,1000),true),F(94,100));
low(tc(F(124,100),true),F(9,10));
high(div(mul(F(3277,10000),F(695,10000)),F(4955,10000)),F(461,10000));
high(div(add(mul(F(461,10000),F(94,100)),mul(F(3738,10000),F(695,10000))),F(982,1000)),F(71,1000));
high(div(add(mul(F(2,100),F(4,10)),mul(F(1851,10000),F(174,10000))),mul(F(565,1000),F(5276,10000))),F(38,1000));
let dq=add(div(F(174,10000),F(978,1000)),div(mul(F(94,100),F(42,10000)),mul(F(978,1000),F(982,1000))));high(dq,F(22,1000));
high(add(div(mul(F(38,1000),F(94,100)),F(982,1000)),mul(F(3657,10000),F(22,1000))),F(45,1000));
low(sub(pI(F(709,10000),2),pI(F(351,10000),2)),F(3,1000));
low(div(sub(sub(F(1),F(3277,10000)),div(mul(F(3277,10000),F(94,100)),F(982,1000))),F(2)),F(179,1000));
text("PASS exact trigonometric, origin and shortest-edge margins");

```
