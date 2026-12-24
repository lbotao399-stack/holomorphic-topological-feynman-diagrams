# Mixed three-terminal fan: exact all-loop and all-Taylor coefficients at opposite holomorphic pins

Work in the bare scalar sector \((H,T)=(1,1)\), \(D=2\), with convention-rescaled angular coordinates \((\bar z,u/2)\) and the normalized mixed position Gaussian. Put all three fixed terminals at the same real coordinate, translated to \(u=0\). Their holomorphic coordinates \(x,y,r=0\) are distinct. The graph has direct edges \(x\to A,y\to A\) and \(n\ge1\) paths \(A\to B_j\to r\); their interiors, together with \(A\), remain connected after the terminals are deleted. The number of loops is \(n-1\). Canonical edge order is the two direct edges followed by each path in travel order; fibre component blocks order \(A,B_1,\dots,B_n\) in each coordinate. Write \(\lambda_A,\lambda_j\) for the holomorphic sources.

This graph has full generic-internal angular rank for these pinned tuples, for every \(n\), including even \(n\). Nevertheless **for even \(n\) its integrated scalar amplitude is identically zero at all holomorphic sources at these geometries**. For odd \(n\) there is an exact nonzero leading coefficient, and at the opposite holomorphic pins \(x=L,y=-L\), \(L>0\), every finite source coefficient is given below in closed rational form times powers of \(\pi\) and \(L\). These statements are about this graph and geometry, not a universal mixed nonvanishing or parity theorem, nor a statement about non-scalar form components.

## Conditional reduction and orientation

The time-first angle row is \([\bar z_e,u_e/2;\,d\bar z_e,du_e]\), namely \(\bar z_e\,du_e-(u_e/2)d\bar z_e\). Equivalently, in the rescaled angular position vector \(Z=(\bar z,u/2)\), its fibre row is \((-Z_{e,2},Z_{e,1})\) on the original ordered fibre coordinates \((d\bar z,du)\). For fixed \(A\), the two path edges must provide the two \(B_j\) fibre coordinates; after taking this block in the determinant, the \(A\) coordinates only come from the two direct rows. The overall angular polynomial in this edge/fibre order is
\[
\epsilon_n[X-A,Y-A]\prod_j[A,B_j],\qquad
\epsilon_n=(-1)^{1+\binom{n+1}{2}},
\]
where all vectors in these brackets are rescaled, and \(X=(\bar x,0),Y=(\bar y,0)\). To see the sign, the product's conversion to time-first contributes \((-1)^{E(E-1)/2}=(-1)^{n+1}\), \(E=2n+2\). In paired-by-vertex coordinates the direct block sign is positive, and each path block is \(-[A,B_j]\), giving \((-1)^n\). Changing from paired to component-grouped fibre components supplies \((-1)^{\binom{n+1}{2}}\). Thus the displayed sign is exact. It is also verified below by an independent determinant replay. To give a concrete full-rank witness for opposite pins, set the rescaled angular coordinates \(A=(0,1)\), \(B_j=(j,2)\). Then both the direct bracket and every path bracket are nonzero; all positions remain distinct. Generic fixed-terminal rank for other distinct same-real-coordinate pins also follows directly from this block formula by choosing \(A\) off their terminal line and then choosing each \(B_j\) off the line \(0A\).

For each path write \(c_1,c_2\) for its inverse widths and put \(\tau=c_1+c_2\), \(v=c_1/\tau\), \(g=c_1c_2/\tau\). The conditional antiholomorphic mean of \(B_j\) is \(v\bar A+\lambda_j/\tau\), the real mean is \(v u_A\), and the conditional centered real variance is \(1/(2\tau)\); there is no anti-anti Wick contraction. Since \([A,B_j]\) is linear in the coordinates of \(B_j\), its conditional mean is exactly \(-u_A\lambda_j/(2\tau)\). The Gaussian normalization is \(\tau^{-3/2}\). The heat measure over these two edges is \(c_1^{1/2}c_2^{1/2}dc_1dc_2\). Using \(c_1=g/(1-v),c_2=g/v\), the absolute Jacobian \(g/[v^2(1-v)^2]\), and the \(1/\tau\) angular factor shows
\[
c_1^{1/2}c_2^{1/2}\tau^{-5/2}dc_1dc_2=g^{-1/2}dg\,dv.
\]
The effective source at \(A\) is \(C_A=\lambda_A+\sum_j v_j\lambda_j\), with no extra fixed phase because \(r=0\), and the effective energy term of each path is \(g(|z_A|^2+u_A^2)\). The source response shifts only the antiholomorphic coordinate.

Let \(c_x,c_y\) be the inverse widths from the two direct edges and \(c_r=\sum g_j\), and set \(\rho=c_x+c_y+c_r\), \(p=c_x/\rho,q=c_y/\rho,s=c_r/\rho\). Positive beta grouping of the \(g_j\) gives \(c_r^{n/2-1}dc_r\,\Gamma(1/2)^n/\Gamma(n/2)\). Completing the final central Gaussian gives \(\rho^{-3/2}\), real variance \(1/(2\rho)\), and source phase \(\exp((px+qy)C_A)\). Its real mean is zero because all three fixed real coordinates are zero; the holomorphic source cannot shift it. The direct bracket is **exactly** \(-(\bar x-\bar y)u_A/2\) and does not depend on the central holomorphic mean. The entire real dependence before that Gaussian is therefore \(u_A^{n+1}\), with prefactor \(\epsilon_n(-1)^{n+1}(\bar x-\bar y)\prod\lambda_j/2^{n+1}\). This proves the asserted exact all-source odd-moment cancellation for even \(n\). It is a parity statement in this conditional fan, not a combinatorial vanishing of the angular determinant. A graph with arbitrary mixed propagators and geometry need not exhibit the same parity.

For odd \(n\) the moment is \(n!!/(2\rho)^{(n+1)/2}\), and the radial measure has exactly power zero because the three grouped shapes sum to \(3+n/2\). The remaining exponential rate is
\[
Q=pq|x-y|^2+ps|x|^2+qs|y|^2.
\]
Thus radial integration is \(\Gamma(1)/Q\). Simplifying \(n!!\,\Gamma(1/2)^n/\Gamma(n/2)=n\,2^{(n-1)/2}\pi^{(n-1)/2}\), the exact full amplitude at odd \(n\) is
\[
\mathcal A=
 \frac{\epsilon_n n\pi^{(n-1)/2}(\bar x-\bar y)\prod_j\lambda_j}{2^{n+2}}
 \int_{(0,1)^n} d\mathbf v
 \int_\triangle
 \frac{\sqrt{pq}\,s^{n/2-1}\exp[(px+qy)C_A]}{Q}\,dp\,dq.
\]
For positive \(p,q,s\), \(Q>0\). Near the simplex corner \(p+q=0\), \(Q\) is bounded below by a positive constant times \(p+q\), while \(\sqrt{pq}\le(p+q)/2\). Near either remaining corner \(Q\) is bounded below by a positive constant times the sum of its two small ratios; the numerator powers give an integrable radial factor even at \(n=1\). On the side \(s=0\) away from corners, the worst factor is \(s^{-1/2}\), which is integrable. The exponential is uniformly bounded on compact source sets. This proves convergence and justifies termwise Taylor expansion here independent of the general compact-convergence theorem.

## Opposite pins and exact moments

Take \(x=L\), \(y=-L\), \(L>0\), and \(r=0\). With \(p=(1-s)t,q=(1-s)(1-t)\), \(R=1-s\), \(y'=2t-1\), the phase is \(LRy'C_A\), the measure in \(t,s\) is
\[
\frac{R\,s^{n/2-1}\sqrt{t(1-t)}}{L^2[1-R(2t-1)^2]}\,dt\,ds .
\]
Thus no odd extra phase degrees contribute. The moment multiplying \(L^{2k}C_A^{2k}/(2k)!\) is
\[
J_{n,k}=\frac1{2L^2}\int_0^1 ds\,s^{n/2-1}R^{2k+1}F_k(R),\qquad
F_k(R)=\int_0^1\frac{u^{2k}\sqrt{1-u^2}}{1-Ru^2}\,du.
\]
Here are the exact recurrence and its seed:
\[
F_0(R)=\frac{\pi}{2R}(1-\sqrt{1-R}),\qquad
F_k(R)=\frac{F_{k-1}(R)-M_{k-1}}{R},\qquad
M_j=\frac{\pi\,\mathrm{Cat}_j}{4^{j+1}}.
\]
They hold for \(0<R<1\), and the seemingly singular recurrence at \(R=0\) is resolved by taking the integral's continuous limit. The seed follows by \(u=\sin\theta\) and the elementary integral \(\int_0^{\pi/2}d\theta/(1-R\sin^2\theta)=\pi/(2\sqrt{1-R})\) obtained by tangent substitution. The recurrence follows by partial division of \(u^{2k}\), and \(M_j=\int_0^1 u^{2j}\sqrt{1-u^2}du\) follows by beta integration. Substitution gives
\[
J_{n,k}=\frac{\pi}{4L^2}
\left[
\operatorname{B}(n/2,k+1)-\operatorname{B}((n+1)/2,k+1)
-\frac12\sum_{j=0}^{k-1}\frac{\mathrm{Cat}_j}{4^j}\operatorname{B}(n/2,k+j+2)
\right].
\]
The integral formula shows \(J_{n,k}>0\), including when the rational formula involves cancellations. All beta values here are rational due to the positive integral second argument. Splitting ratio Taylor moments are elementary:
\[
\frac{1}{m!}\int_{(0,1)^n}\left(\lambda_A+\sum v_j\lambda_j\right)^m\,d\mathbf v
=\sum_{r_A+\sum r_j=m}
\frac{\lambda_A^{r_A}}{r_A!}
\prod_j\frac{\lambda_j^{r_j}}{r_j!(r_j+1)}.
\]
Combining this identity with \(L^{2k} J_{n,k}\) and the displayed amplitude prefactor gives every Taylor coefficient. For \(k=0\), \(J_{n,0}=\pi/[2L^2 n(n+1)]\), so at odd \(n\)
\[
[\lambda_1\cdots\lambda_n]\mathcal A
=\frac{\epsilon_n\,\pi^{(n+1)/2}}{2^{n+2}(n+1)L}.
\]
At \(n=1\) this is \(\pi/(16L)\); at \(n=3\) it is \(-\pi^2/(128L)\); at \(n=5\) it is \(+\pi^3/(768L)\). The normalized moments \(L^2 J_{n,k}/\pi\) for \(k=0,1,2\) are, respectively, \(1/4,3/40,11/252\) for \(n=1\), \(1/24,1/168,25/11088\) for \(n=3\), and \(1/60,1/720,19/51480\) for \(n=5\).

## Standalone replays

Exact orientation check from the full original angular matrix; expected \(\texttt{\{ verified: 48, nonzero: 48 \}}\).

```javascript
function det(A) {
  let q=1n,sign=1n; A=A.map(r=>r.slice());
  for(let k=0;k<A.length-1;k++){
    let p=k; while(p<A.length && A[p][k]===0n)p++;
    if(p===A.length)return 0n;
    if(p!==k){[A[k],A[p]]=[A[p],A[k]];sign=-sign;}
    for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){
      let u=A[k][k]*A[i][j]-A[i][k]*A[k][j];
      if(u%q)throw Error("Bareiss division");
      A[i][j]=u/q;
    }
    q=A[k][k];
  }
  return sign*A.at(-1).at(-1);
}
const sub=(x,y)=>x.map((a,i)=>a-y[i]);
const wedge=(x,y)=>x[0]*y[1]-x[1]*y[0];
let verified=0, nonzero=0;
for(let n=1;n<=6;n++){
  let E=[[0,3],[1,3]], I=[3], e=2*n+2;
  for(let j=4;j<4+n;j++){E.push([3,j],[j,2]);I.push(j);}
  for(let k=1;k<=8;k++){
    // Coordinates are already rescaled (anti-holomorphic z, u/2).
    const Z=[[2n,0n],[-2n,0n],[0n,0n],...I.map(j=>[
      BigInt(((4+j)*(4+j)*k+5*j)%47),BigInt(1+((j+1)**3*k+7*j)%53)])];
    const rows=E.map(([a,b])=>{
      const d=sub(Z[a],Z[b]),h=I.map(i=>BigInt(+(a===i)-+(b===i)));
      return [...h.map(f=>-f*d[1]),...h.map(f=>f*d[0])];
    });
    const got=(-1n)**BigInt(e*(e-1)/2)*det(rows);
    let rhs=(-1n)**BigInt(1+n*(n+1)/2)*wedge(sub(Z[0],Z[3]),sub(Z[1],Z[3]));
    for(let j=4;j<4+n;j++)rhs*=wedge(Z[3],Z[j]);
    if(got!==rhs)throw Error("orientation mismatch");
    if(got)nonzero++;
    verified++;
  }
}
console.log({verified,nonzero});
```

Independent positive two-dimensional quadrature of the original \(t,s\) transformed integrand against rational beta moments (not an arithmetic proof but a normalization cross-check); the expected fractions appear above:

```python
from fractions import Fraction as R
from math import comb,factorial,sqrt,pi
from scipy.integrate import quad
def beta(a,b):
 p=R(factorial(b-1))
 for j in range(b): p/=a+j
 return p
def normalized(n,k):
 return (beta(R(n,2),k+1)-beta(R(n+1,2),k+1)-sum((R(comb(2*j,j),(j+1)*4**j*2)*beta(R(n,2),k+j+2) for j in range(k)),R(0)))/4
for n in (1,3,5):
 for k in (0,1,2):
  def inner(s):
   r=1-s
   return quad(lambda t: sqrt(t*(1-t))*(r*(2*t-1))**(2*k)/(s+4*r*t*(1-t)),0,1,epsabs=1e-11,epsrel=1e-11)[0]*r*s**(n/2-1)
  value=quad(inner,0,1,epsabs=2e-10,epsrel=2e-10)[0]
  expected=pi*float(normalized(n,k))
  assert abs(value-expected)<1e-8,(n,k,value,expected)
  print(n,k,normalized(n,k),format(value,'.12g'))
```
