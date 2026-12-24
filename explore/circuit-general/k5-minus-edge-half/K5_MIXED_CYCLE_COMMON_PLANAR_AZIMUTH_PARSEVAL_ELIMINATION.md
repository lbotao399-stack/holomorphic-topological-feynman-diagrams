# Eliminate the full common planar azimuth by positive Parseval

This removes one **planar** variable from the actual mixed spherical norm after the full transverse/half-power elliptic reduction. The analytical primitive is a genus-three hyperelliptic circle period generically, but an explicitly positive Parseval series avoids integrating that differential directly and provides a uniform directed tail on the retained planar radii.

## Exact uncoupling from the transverse elliptic factor

Write the three planar vectors \(p_i=r_i(\cos(\phi+\delta_i),\sin(\phi+\delta_i))\), with \(\delta_1=0\). The planar dot products and the residual radii \(R_i=\sqrt{1-r_i^2}\) determine the full transverse+beta elliptic factor. They are invariant under the common azimuth \(\phi\), so the only \(\phi\)-dependence is in the **fixed physical anchor factors**. The exact circle average of their product can therefore be separated with no approximation to the chord, the elliptic kernel, or an anchor.

Set \(u_i=r_i/(1+R_i)\) and \(C_i=(1+R_i)/2\). For the anchor direction \(\vartheta\in\{\pi,0,\pi/2\}\), use
\[
 1-r_i\cos(\phi+\delta_i-\vartheta)
 =C_i|1-u_i e^{i(\delta_i-\vartheta)}e^{i\phi}|^2.
\]
The three corresponding site exponents are \(\alpha_{i,\pi}=p_i^{\rm exp}/2,\alpha_{i,0}=q_i^{\rm exp}/2,\alpha_{i,\pi/2}=1\), where the three pairs \((p_i^{\rm exp},q_i^{\rm exp})\) are \((3,1),(3,2),(1,4)\). Let \(\gamma_i=\sum_\vartheta\alpha_{i,\vartheta}\); in particular \(\sum_i\gamma_i=10\). Define the holomorphic disk function
\[
 G(z)=\prod_{i,\vartheta}(1-\zeta_{i,\vartheta}z)^{-\alpha_{i,\vartheta}},
 \qquad \zeta_{i,\vartheta}=u_i e^{i(\delta_i-\vartheta)},
 \qquad G(z)=\sum_{n\ge0}a_n z^n .
\]
All fractional powers use their unique analytic branch equal to one at zero. The original common-azimuth weight is exactly \((\prod_i C_i^{-\gamma_i})|G(e^{i\phi})|^2\). Parseval hence gives the positive elimination
\[
 \boxed{\quad {\cal W}_{\rm common}=
   \left(\prod_i C_i^{-\gamma_i}\right)\sum_{n\ge0}|a_n|^2 .\quad}
\]
No Fourier signed cancellation is needed in the final sum. The coefficients are computed by a short triangular recurrence from logarithmic differentiation,
\[
 a_0=1,\qquad n a_n=\sum_{k=1}^n a_{n-k}
       \left(\sum_{i,\vartheta}\alpha_{i,\vartheta}\zeta_{i,\vartheta}^k\right).
\]
Thus at fixed radial/relative-angle data the common azimuth is removed without a coupled angular grid. The original integral is now over **five planar shape variables** (three radii and two relative angles) with the classical elliptic angular kernel and this separated positive factor. The original \(r_iR_i^2\) radial measure constants are unaffected.

## Positive uniform tail on a retained radius range

For any test radius \(R_c>1\) with \(R_c\max_i u_i<1\), Parseval on the test circle gives
\[
 0\le\sum_{n>N}|a_n|^2
 \le R_c^{-2N-2}\sum_{n\ge0}|a_n|^2R_c^{2n}
 \le R_c^{-2N-2}\prod_i(1-R_cu_i)^{-2\gamma_i}.
\]
This bound is uniform in both relative angles, including when the separate transverse elliptic factor reaches its collision limit. Since \(a_0=1\), the same bound gives a relative error for this normalized angular factor and hence for positive integration over the retained region. For example, if every \(r_i\le3/4\), choose \(R_c=3/2\), use \(1-R_cu_i>8/25\), and \(N=40\); the relative tail is at most \((2/3)^{82}(25/8)^{20}<0.000029\). At the boundary \(r_i\uparrow1\) the analytic radius approaches one; a fixed mode cutoff is not uniformly precise there. The existing positive planar rim control or a separate suitable full-norm rim estimate remains necessary. No claim is made that a tail bound for a one-high stratum also controls the entire norm rim.

The standalone checker below replays a real physical angular configuration with all three \(r_i=3/5\), phases \((0,\pi/2,-\pi/2)\). Here \(u_i=1/3,C_i=9/10\), and the nine analytic factors combine into four at \(\zeta=(1,i,-1,-i)/3\) with exponents \((3,3,5,9)/2\), respectively. With 28 exact complex-rational coefficients and \(R_c=2\), the full common azimuth is in
\[
 [7.658474988658748668332971818823,\ 7.658475023353218187869113707063].
\]
The directed tail allowance is \(3.4694469519536141888239\cdot10^{-8}\). A direct floating circle diagnostic gives \(7.65847498865876\); it is not used in the certificate. This checker uses only rational arithmetic for the proof output and runs in milliseconds.

## Generic algebraic type and limitation

Under a tangent half-angle parametrization of the common azimuth, each anchor factor has a positive quadratic numerator divided by \(1+x^2\). The total denominator exponent is the integer ten, so no extra square root of \(1+x^2\) survives. Exactly four quadratic factors occur with odd half-integer exponent: both horizontal anchors at the \((3,1)\) site, and the \(p\) anchor at each of the other two sites. The rational differential therefore lives on \(Y^2=Q_1Q_2Q_3Q_4\), a degree-eight hyperelliptic curve generically of genus three. The exact check above has four distinct radical directions \(1,i,-1,-i\) and two distinct finite radial reciprocal branch points for each direction, proving that the branch polynomial is generically nonsingular. Genus alone is **not** a proof of nonelementary period arithmetic or a transcendence statement. The Parseval representation circumvents the need for a genus-three special-function evaluation and retains a useful positive tail.

No full numerical bracket is changed. The result is an end-to-end analytic removal of the last common rotation on the real physical norm, separate from the pointwise transverse and beta elliptic reductions.

## Exact Parseval replay

```javascript
'use strict';
// Exact Parseval core for physical common azimuth at r_i=3/5 and phases 0,+pi/2,-pi/2.
function gcd(a,b){if(a<0n)a=-a;if(b<0n)b=-b;while(b){const t=a%b;a=b;b=t;}return a;}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");const g=gcd(n,d)*(d<0n?-1n:1n);return[n/g,d/g];}
const A=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),S=(x,y)=>A(x,[-y[0],y[1]]);
const C=(x,y=0)=>[Q(x),Q(y)],a=(x,y)=>[A(x[0],y[0]),A(x[1],y[1])],m=(x,y)=>[S(M(x[0],y[0]),M(x[1],y[1])),A(M(x[0],y[1]),M(x[1],y[0]))],scale=(x,y)=>[M(x[0],y),M(x[1],y)];
const phases=[C(1),C(0,1),C(-1),C(0,-1)], powers=[3,3,5,9],N=28;
let logs=[C(0)],coeff=[C(1)],norm=Q(1);
for(let k=1;k<=N;k++){let z=C(0);for(let j=0;j<4;j++)z=a(z,scale(phases[(j*k)%4],Q(powers[j],2n*3n**BigInt(k))));logs.push(z);}
for(let k=1;k<=N;k++){
 let z=C(0);for(let l=1;l<=k;l++)z=a(z,m(logs[l],coeff[k-l]));
 z=scale(z,Q(1,k));coeff.push(z);
 norm=A(norm,A(M(z[0],z[0]),M(z[1],z[1])));
}
const Csite=Q(10n**10n,9n**10n),tail=Q(3n**20n,2n**BigInt(2*N+2));
const lo=M(norm,Csite),hi=M(A(norm,tail),Csite);
const D=10n**30n;
function show(n,upper){const v=(n[0]*D+(upper?n[1]-1n:0n))/n[1],s=v.toString().padStart(31,"0");return s.slice(0,-30)+"."+s.slice(-30);}
let diagnostic=0;
for(let i=0;i<8192;i++){
 const phi=2*Math.PI*i/8192,rad=.6;
 diagnostic+=1/[[3,1,0],[3,2,Math.PI/2],[1,4,-Math.PI/2]].reduce((w,[p,q,t])=>w*(1+rad*Math.cos(phi+t))**(p/2)*(1-rad*Math.cos(phi+t))**(q/2)*(1-rad*Math.sin(phi+t)),1)/8192;
}
console.log(JSON.stringify({N,tail:show(M(tail,Csite),true),commonAzimuth:[show(lo),show(hi,true)],diagnostic}));
```
