# Star–mesh solves all current-fraction periods of the non-ear diamond family

This is the shortest primary proof of the rational values \(K=1/24\), \(J_A=1/72\) and all higher moments for the relevant pure-holomorphic diamond. It supersedes their separate elementary-primitive calculations as a presentation, but those remain independent exact validation. The orientation and Gaussian-first normalizations of the original position graph are as specified below.

## Measure normalized at the effective terminal conductance

The inner diamond has terminal vertices \(x,y\), internal vertices \(A,B\), and conductances
\[
x-A:a_1,\quad A-y:b_1,\quad x-B:a_2,\quad B-y:b_2,\quad A-B:c .
\]
Let \(f_i\) be the internal harmonic voltages for \(x=1,y=0\), \(D_D\) its grounded determinant, and \(S_D=b_1 f_1+b_2 f_2\) the effective conductance. The fixed-leading-source angular factor and Gaussian expose the strictly positive width measure
\[
d\mathscr M=
\frac{a_1b_1a_2^2b_2^2c}{D_D^{\,4}}\,
 da_1\,db_1\,da_2\,db_2\,dc.
\]
This is the measure for a transverse source at \(A\) squared (the other high vertex has zero source). Its homogeneous factorization is \(d\mathscr M=S_D^3 dS_D\,d\mu\). For direct comparison with the projective scale coordinates used earlier: write \(a_1+b_1=\rho\omega\), \(a_2+b_2=\rho(1-\omega)\), \(s_i=a_i/(a_i+b_i)\), \(c=\rho\omega(1-\omega)h/(1-h)\). The width Jacobian is \(\rho^4\omega^2(1-\omega)^2/(1-h)^2\), the determinant is \(\rho^2\omega(1-\omega)/(1-h)\), and \(S_D=\rho Q_0\). The projective measure \(d\mu\) is precisely the previously defined positive four-cube measure with mass \(K\), without any extra numerical factor. The current fraction in that measure is \(v=b_1 f_1/S_D\). Thus we can compute its pushforward by taking the scale coordinate \(S_D=1\) in \(S_D^3dS_D\,d\mu\). This is an ordinary normalized projective restriction, not a physical scale delta insertion.

## Exact positive change of variables

1. **Star–mesh at \(A\).** Let \(\tau=a_1+b_1+c\), and name the three new triangle conductances
\[
x_d=a_1c/\tau,\quad y_d=b_1c/\tau,\quad z_d=a_1b_1/\tau .
\]
They connect respectively \(x-B,\ y-B,\ x-y\). With \(Q_d=x_d y_d+x_d z_d+y_d z_d\), the inverse formulas are \(a_1=Q_d/y_d,\ b_1=Q_d/x_d,\ c=Q_d/z_d\), and \(\tau=Q_d^2/(x_d y_d z_d)\). This bijects positive octants. The absolute Jacobian is
\[
\left|\frac{\partial(a_1,b_1,c)}{\partial(x_d,y_d,z_d)}\right|
=\frac{Q_d^3}{(x_d y_d z_d)^2},
\]
found by differentiating the three inverse formulas. Put \(P=a_2+x_d,\ Q=b_2+y_d\), so these translations have Jacobian 1 and \(0<x_d<P,\ 0<y_d<Q\). The star elimination gives
\[
D_D=\tau(P+Q),\quad f_2=P/(P+Q),\quad
S_D=z_d+PQ/(P+Q).
\]
In particular \(b_2 f_2=(Q-y_d)P/(P+Q)\), so \(1-v=b_2f_2/S_D\). Combining the positive Jacobian with the powers in \(d\mathscr M\) gives exactly
\[
d\mathscr M=
\frac{x_d y_d z_d}{Q_d^2}\,\frac{(P-x_d)^2(Q-y_d)^2}{(P+Q)^4}\,
dx_d\,dy_d\,dz_d\,dP\,dQ .
\]

2. **Separate the total conductance.** At fixed \(P,Q\), use \(S_D=z_d+PQ/(P+Q)\) and \(dz_d=dS_D\); the change is triangular of Jacobian 1. On \(S_D=1\), set \(t=PQ/(P+Q)\) so \(0<t<1,\ z_d=1-t\). Write \(\theta=P/(P+Q)\), \(V=P+Q=t/[\theta(1-\theta)]\); the positive measure is
\[
dP\,dQ=V\,dV\,d\theta=\frac{t}{\theta^2(1-\theta)^2}\,dt\,d\theta .
\]
For \(X=x_d/P,\ Y=y_d/Q\), the triangular width-normalization Jacobian at fixed outer widths is \(dx_d\,dy_d=PQ\,dX\,dY=tV\,dX\,dY\). Here \(0<\theta,X,Y<1\), and all four coordinates \(t,\theta,X,Y\) vary independently in the unit interval. Substitution gives the positive measure
\[
d\mu=\frac{t^3(1-t)\,XY(1-X)^2(1-Y)^2}
 {[tXY+(1-t)(\theta X+(1-\theta)Y)]^2}\,dt\,d\theta\,dX\,dY,
\qquad 1-v=t(1-Y).
\]
Since the bracket is affine in \(\theta\), the integral of its inverse square is the inverse product of its endpoint values, including the coincident-endpoint case by continuity. Those endpoints are \(Y(tX+1-t)\) and \(X(tY+1-t)\), canceling the \(XY\) numerator. Thus the measure after integrating \(\theta\) is
\[
\frac{t^3(1-t)(1-X)^2(1-Y)^2}
     {(1-t+tX)(1-t+tY)}\,dt\,dX\,dY.
\]

3. **Marginalize the current fraction.** Set \(u=t(1-Y)=1-v\) and \(w=t(1-X)\). The positive Jacobian is \(dX\,dY=t^{-2}du\,dw\), with \(0<u,w<t<1\). Hence
\[
d\mu=\frac{u^2 w^2}{(1-u)(1-w)}\frac{1-t}{t^3}\,du\,dw\,dt.
\]
The \(t\) integral from \(q=\max(u,w)\) to 1 is \((1-q)^2/(2q^2)\). On \(u\ge w\) the resulting density simplifies to \((1-u)w^2/[2(1-w)]\), and on \(w\ge u\) to \((1-w)u^2/[2(1-u)]\). Integrating \(w\) first gives
\[
\rho(u)=\frac{1-u}{2}\left(-\log(1-u)-u-\frac{u^2}2\right)+\frac{u^2(1-u)}4
       =\frac{1-u}{2}\big(-\log(1-u)-u\big).
\]
Therefore the exact current-fraction pushforward is
\[
\boxed{\displaystyle d\mu(v)=\tfrac12\,v(-\log v-1+v)\,dv,\qquad0<v<1.}
\]
All integrations and changes above are on positive measures. Endpoint null sets have measure zero and the now explicit density also proves finiteness of every current moment used below.

## Fixed graph orientation and all coefficients

The base graph edges are ordered \((x,A),(A,y),(x,B),(B,y),(A,B),(y,r)\). Append \(a\) oriented path blocks \(A\to w_j\to y\) and then \(b\) oriented path blocks \(B\to w_j\to y\), all in this order. Group the two complex-component fibre lists with internal order \(A,B,y,w_1,\ldots,w_{a+b}\). The external terminal separation is a holomorphic vector \(z\), with \(D_0=[\bar z,\nu]\), \(R^2=z\cdot\bar z>0,\ z\cdot\nu=0\). Take \(\lambda_y=\alpha\nu,\lambda_A=\beta\nu,\lambda_B=0,\lambda_{w_j}=\varepsilon_j\nu\). Let \(C_{a,b}=[\alpha\beta^2\prod_j\varepsilon_j]\mathcal A\). The base orientation is negative, a single internally integrated path block has positive \([\Delta,\lambda]\) convention in this type, and regrouping across the three old pairs and among the new pairs gives \((-1)^{3k+\binom{k}2}\), \(k=a+b\). Thus \(\epsilon_k=(-1)^{1+3k+\binom{k}2}\). Collapsed width shapes and the radial Gamma factor give
\[
C_{a,b}=\epsilon_k\frac{(k+2)!}{(a+1)!(b+1)!}\frac{D_0^{k+3}}{R^{2k+6}}
\int_0^1 v^a(1-v)^b\,d\mu(v).
\]
The omitted path conditional angular shift, bare-side Gamma combination and canceling harmonic Schur powers are derived in [the companion family note](DIAMOND_PARALLEL_FAMILY.md); no orientation of the star–mesh coordinates feeds back into the positive width measure.

Integrating the measured density by the elementary Beta logarithmic derivative yields
\[
\boxed{\displaystyle
 C_{a,b}=\epsilon_k\frac{D_0^{k+3}}{2R^{2k+6}}
 \left[\frac{H_{k+2}-H_{a+1}}{b+1}-\frac1{k+3}\right] }
\]
where \(H_n=\sum_{j=1}^n1/j\). In particular \(\int d\mu=1/24,\int v\,d\mu=1/72,\int v^2d\mu=1/160\). Every coefficient in this family is rational after the stated factor is removed, and strictly nonzero since \(v(-\log v-1+v)>0\) inside the interval. The normalized coefficients in ascending \(a\) at \(k=0,1,2\) are respectively
\[
(-1/12),\quad (1/12,1/24),\quad (29/360,11/240,1/40).
\]
Using \(1-v\) and the binomial theorem, the sum with weights \((a+1)(b+1)/[(k+1)(k+2)]\) is the normalized \(\epsilon_k/24\), in particular \(-1/24,+1/24,+1/24\) at those first three orders.

## Independent checks

Earlier elementary-antiderivative proofs of \(K\) and the first current moment, with independent SymPy and positive folded-cube controls, are in [the independent exact-diamond note](DIAMOND_MOMENT_REPLAY.md); the [separate four-loop note](DIAMOND_PARALLEL_FAMILY.md) contains the same independent second-moment proof. Those proofs did not use the star–mesh transformation, so they independently confirm all three low moments. Direct old-angle orientation checks and exact rational weighted sums in the standalone replay below cover \(k=0,\dots,6\): 448 nonzero fixtures, no discrepancy. The dense 766/45 graph separately uses \(K\) and yields its exact normalized quartic \(-1/48\); it is not claimed itself to be in this parallel-arm family.

```javascript

function determinant(A){
 let sign=1n, previous=1n; A=A.map(row=>row.slice());
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];sign=-sign;}
  for(let k=j+1;k<A.length;k++)for(let l=j+1;l<A.length;l++){
   let b=A[j][j]*A[k][l]-A[k][j]*A[j][l];
   if(b%previous!==0n)throw Error("nonexact Bareiss division");
   A[k][l]=b/previous;
  }
  previous=A[j][j];
 }
 return sign*A[A.length-1][A.length-1];
}
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];

function ang(X,E,I){
 const M=E.map(([a,b])=>{
  const w=sub(X[a],X[b]),h=I.map(j=>BigInt(+(j===a)- +(j===b)));
  return [...h.map(v=>v*w[1]),...h.map(v=>-v*w[0])];
 });
 return (-1n)**BigInt(E.length*(E.length-1)/2)*determinant(M);
}
let checks=[];
for(let k=0;k<=6;k++){
 let n=0, nonzero=0;const m=k+3, root=m+1;
 for(let a=0;a<=k;a++)for(let j=1;j<=16;j++){
  const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,root]],I=[1,2,3];
  const X=Array.from({length:m+2},(_,i)=>[BigInt(((i+2)**3+j*(i+5)**2)%157),BigInt(((i+2)**4+j*(i+2)**4)%199)]);
  const bare=ang(X,E,I);let expected=bare*(-1n)**BigInt(3*k+k*(k-1)/2);
  for(let w=0;w<k;w++){
   let A=w<a?1:2,v=w+4;
   E.push([A,v],[v,3]);I.push(v);
   expected*=det2(sub(X[A],X[3]),sub(X[v],X[3]));
  }
  const actual=ang(X,E,I);
  if(actual!==expected)throw Error("family angle orientation mismatch");
  n++;if(actual)nonzero++;
 }
 checks.push([k,n,nonzero]);
}
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const rat=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d];};
const plus=(a,b)=>rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const times=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
const H=n=>Array.from({length:n},(_,j)=>rat(1,j+1)).reduce(plus,rat(0));
for(let k=0;k<=6;k++){
 let eps=(-1)**(1+3*k+k*(k-1)/2),cs=[];
 for(let a=0;a<=k;a++){
  let b=k-a,h0=plus(H(k+2),times(H(a+1),rat(-1)));
  cs.push(times(rat(eps,2),plus(times(h0,rat(1,b+1)),rat(-1,k+3))));
 }
 let sum=cs.reduce((v,c,a)=>plus(v,times(c,rat((a+1)*(k-a+1),(k+1)*(k+2)))),rat(0));
 if(sum[0]!==BigInt(eps)||sum[1]!==24n)throw Error("exact weighted sum mismatch");
 console.log(JSON.stringify({k,checks:checks[k][1],nonzero:checks[k][2],C:cs.map(r=>r.join("/")),sum:sum.join("/")}));
}

```

## Joint current law: attaching new paths to any of the six old edges

The computation before marginalizing \(w\) gives more than one current. Keep \(u,w\) as above, so the normalized oriented diamond currents on the four side edges and the bridge, in the base edge order \((x,A),(A,y),(x,B),(B,y),(A,B)\), are exactly
\[
(1-w,\ 1-u,\ w,\ u,\ u-w).
\]
Indeed \(u=b_2f_2/S_D\), \(w=a_2(1-f_2)/S_D\), and the two side-complement currents follow from conservation at the low terminals. At the star center \(A\), the difference between incoming \(x-A\) current and outgoing \(A-y\) current is \(u-w\), in the \(A\to B\) orientation. The additional base pendant edge \(y\to r\) carries all of the effective current, i.e. normalized current 1. Precisely, its extra harmonic factor multiplied by pendant conductance \(b_6\) is \(b_6 p_y = s S_D\), with \(s=b_6/(S_D+b_6)\), the same common scale factor as for the five inner diamond edges.

The joint positive measure is
\[
d\mu(u,w)
=\frac12(1-\max(u,w))\frac{\min(u,w)^2}{1-\min(u,w)}
\,du\,dw\quad (0<u,w<1).
\]
In fact **every polynomial current moment is rational**. To make this computationally explicit, for nonnegative \(i,j\) define
\[
M_{ij}=\int u^i w^j\,d\mu
=\frac12\sum_{\ell=0}^i \binom i\ell
  \frac{B(i+j+3-\ell,\ell+2)}{(\ell+1)(\ell+2)}
+\frac12\sum_{\ell=0}^j \binom j\ell
  \frac{B(i+j+3-\ell,\ell+2)}{(\ell+1)(\ell+2)}.
\]
On \(u\ge w\), the substitution \(u=w+(1-w)t\) cancels the measure's remaining \(1/(1-w)\): the resulting product density is \(\frac12w^2(1-w)(1-t)\,dw\,dt\). Expanding \(u^i\) gives the first beta sum, and symmetry gives the second. This is a finite positive rational evaluation, including the polynomial products with signed bridge factors after linear combination.

In the parallel-path leading-source construction, now append \(k_e\) new length-two blocks to **any** of the six ordered base edges, each in the same orientation as that base edge. Use that base order, then place the new path blocks grouped by the index of their base edge, then group the fibre coordinates as before. For \(k=\sum_e k_e\), the leading coefficient is
\[
\epsilon_k\,\frac{(k+2)!}{\prod_e(k_e+1)!}\,
 \frac{D_0^{k+3}}{R^{2k+6}}
 \int (1-w)^{k_{xA}}(1-u)^{k_{Ay}}w^{k_{xB}}u^{k_{By}}
              (u-w)^{k_{AB}}\,d\mu.
\]
The pendant exponent affects the factorial and total \(k\), but not the integrand since its normalized current is 1. This uses the identical Schwinger and fibre regrouping proof. Thus it is an exact rational formula for all these leading amplitudes; when the bridge exponent is odd the answer can cancel.

For only bridge insertions of order \(k\), the moment is zero when \(k\) is odd by symmetry. For even \(k\) it equals
\[
\int (u-w)^k\,d\mu
=\frac{2}{(k+1)(k+2)^2(k+3)(k+4)}.
\]
To check this expression, restrict to \(u\ge w\), double, integrate \(u\) first, and use \(\int_w^1(u-w)^k(1-u)du=(1-w)^{k+2}/[(k+1)(k+2)]\). In particular the two-bridge-path four-loop normalized coefficient is \(1/180\). This does not say every source tensor on the one-bridge-path orbit vanishes; it only diagnoses the specified \(\alpha\beta^2\varepsilon\) monomial.

### Additional non-ear three-loop orbits obtained

Add a single path \(x\to w'\to A\), or to the alternative \(x\to w'\to B\). Both give the same unordered terminal orbit **1781/25**, with the labels/source placement as specified above. Their normalized coefficients in the two oriented presentations are respectively \(+1/24\) and \(+1/12\), from \(\int (1-w)d\mu=1/72\), \(\int w\,d\mu=1/36\) and prefactor 3. Appending one path \(y\to w'\to r\) gives orbit **5911/14** and normalized coefficient \(+1/8\), from the pendant unit current and \(K=1/24\). These are actual integrated pure-holomorphic witnesses at two additional distinct non-ear terminal strata, not claims about all source monomials there.

The bridge insertion gives orbit **955/34** and zero for this selected coefficient; an [independent longitudinal coefficient](THREE_LOOP_NONEAR_955.md) instead proves that this orbit has a nonzero integrated amplitude.

Independent fixed-angle orientation control for every base edge placement (including the bridge and pendant): directly compare the full (8	imes8) angle to the grouped core times the path bracket at 32 deterministic integer fixtures per edge. All 192 fixtures match and are nonzero. This tests orientation, not integrated survival. Standalone Node replay:

```javascript

function determinant(A){
 let sign=1n, previous=1n; A=A.map(row=>row.slice());
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];sign=-sign;}
  for(let k=j+1;k<A.length;k++)for(let l=j+1;l<A.length;l++){
   let b=A[j][j]*A[k][l]-A[k][j]*A[j][l];
   if(b%previous!==0n)throw Error("nonexact Bareiss division");
   A[k][l]=b/previous;
  }
  previous=A[j][j];
 }
 return sign*A[A.length-1][A.length-1];
}
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];

function ang(X,E,I){
 const M=E.map(([a,b])=>{
  const w=sub(X[a],X[b]),h=I.map(j=>BigInt(+(j===a)- +(j===b)));
  return [...h.map(v=>v*w[1]),...h.map(v=>-v*w[0])];
 });
 return (-1n)**BigInt(E.length*(E.length-1)/2)*determinant(M);
}

let counts=Array(6).fill(0);
for(let edge=0;edge<6;edge++)for(let k=1;k<=32;k++){
 const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5]],I=[1,2,3],w=4;
 const X=Array.from({length:6},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);
 let [a,b]=E[edge], primitive=ang(X,E,I),biv=det2(sub(X[a],X[b]),sub(X[w],X[b]));
 let v=ang(X,[...E,[a,w],[w,b]],[...I,w]);
 if(v!==-primitive*biv)throw Error("arm orientation mismatch");
 if(v)counts[edge]++;
}
console.log(JSON.stringify({placements:6,checks:192,nonzero:counts}));

```
