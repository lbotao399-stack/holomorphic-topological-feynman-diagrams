# An all-loop positive integrated three-terminal scalar family

This is a bare pure \((2,0)\) family with three fixed terminals \(x,y,r=0\), not a product along those terminals. There is one common integrated vertex \(A\), direct edges \(x\to A,y\to A\), and \(a,b,c\) distinct length-two paths (one new integrated vertex each) on \(x\to A,\ y\to A,\ A\to r\), respectively, with \(a,b\ge0,c\ge1\). Put \(n=a+b+c\). The fibre/interior remains connected after deleting all terminals. The edge order is first the two direct edges in the order stated, then all paths in order of their arms \(x,y,r\), then the two edges in each path in travel direction. Complex-component fibre grouping uses \(A\) followed by the path interior vertices in that order. It has \(n-1\) loops; \(n=1\) is the already evaluated coupled three-terminal tree and \(n\ge2\) is genuinely beyond the tree.

Write \(X=\bar x,\ Y=\bar y\) for the two antiholomorphic terminal separations, and \([P,Q]=P_1Q_2-P_2Q_1\). Require \([X,Y]\ne0\) for the stated positive witness. Choose a common source direction \(\nu\) with \([X,\nu]=[Y,\nu]=1\), possible since \(X,Y\) are linearly independent. Let \(\alpha_j\nu\) be the source on path interior \(j\) and set \(\lambda_A=0\) for the leading witness. Set \(p,q,s=1-p-q\) and
\[
Q=pq\|x-y\|^2+ps\|x-r\|^2+qs\|y-r\|^2 .
\]
The exact coefficient is
\[
[\alpha_1\cdots\alpha_n]\mathcal A
=\epsilon_n\,[X,Y]\frac{\Gamma(n+2)}{(a+1)!(b+1)!(c-1)!}
\int_{p,q>0,\ p+q<1}
 \frac{p^{a+1}q^{b+1}s^n (p+q)^c}{Q^{n+2}}\,dp\,dq,\qquad
\epsilon_n=(-1)^{1+\binom{n+1}{2}}.
\]
The integral is strictly positive and finite for every such terminal geometry, so this is an **actual** nonzero integrated source coefficient. It is not an assertion of an elementary period value for arbitrary terminal separation or loop count, nor does it assert \([X,Y]\ne0\) is necessary for angular rank or for eventual integrated nonzero.

## Exact all-source reduction

For an \(x\)-arm path ratio \(v_j\), let \(v_j\) weight \(x\) and \(1-v_j\) weight \(A\) in its conditional harmonic mean. Analogously \(v_j\) weights \(y\) on \(y\)-arm paths, and weights \(A\) on \(r\)-arm paths (the other endpoint is \(r=0\)). These ratios are each integrated with \(dv_j\in(0,1)\). Let the unrestricted effective source and fixed phase be
\[
C_A=\lambda_A+\sum_{x,y\text{ arms}}(1-v_j)\lambda_j+\sum_{r\text{ arms}}v_j\lambda_j,
\qquad
\eta=\sum_{x\text{ arms}}v_j x\cdot\lambda_j+\sum_{y\text{ arms}}v_j y\cdot\lambda_j .
\]
Put \(M=pX+qY+\theta C_A\). Define the degree at most \(n+1\) polynomial in \(\theta\)
\[
P(\theta)=[X-M,Y-M]
       \prod_{x\text{ arms}}[X-M,\lambda_j]\,
       \prod_{y\text{ arms}}[Y-M,\lambda_j]\,
       \prod_{r\text{ arms}}[M,\lambda_j],
\qquad P_j=[\theta^j]P.
\]
Then the complete all-source amplitude is exactly
\[
\frac{\epsilon_n}{(a+1)!(b+1)!(c-1)!}
\int_{(0,1)^n}d\mathbf v\int_{\triangle}dp\,dq\
 p^{a+1}q^{b+1}s^{c-1}
 e^{\eta+(px+qy)\cdot C_A}
\sum_{j=0}^{n+1}\frac{\Gamma(n+2-j)P_j}{Q^{n+2-j}} .
\]
This formula remains valid at collinear distinct terminal positions, regardless of the vanishing of the displayed leading coefficient. The compact Gaussian-first integral is absolutely convergent by the general multi-terminal theorem. All-source phases retained here matter for higher coefficients.

Derivation: integrate each degree-two path at held width, producing a shape-1 scalar factor with its bracket and endpoint source interactions. Group the parallel widths on the two direct arms together with their original shape-2 bare widths, producing shapes \(a+2,b+2\); the last arm has shape \(c\). The beta grouping constants are \(1/(a+1)!,1/(b+1)!,1/(c-1)!\); their splitting ratios do not enter the angular brackets or effective sources. The bare two-edge determinant on the central fibre is the negative of \([X-\bar A,Y-\bar A]\) when its two time forms are first. The individual collapsed path signs are positive; the grouped fibre reordering contributes \((-1)^{\binom{n+1}2}\) total. Thus the angle sign is \(\epsilon_n\). The central Gaussian has \(\bar A=pX+qY+C_A/\rho\) with \(\rho\) the sum of the three conductances and uses \(\theta=1/\rho\). The radial measure after the central determinant is \(\rho^{n+1}d\rho\), with exponential \(e^{-\rho Q}\); each \(\theta^j\) gives the displayed Gamma factor. At minimal degree every path bracket already contributes one source, so only \(P_0\) and the constant exponential can occur. At harmonic \(M=pX+qY\) the base determinant is \(s[X,Y]\); the chosen transverse brackets are \(s\) on the \(x,y\) arms and \(p+q\) on the \(r\) arm. This yields the stated positive integral.

## Special full configuration versus a special pin tuple

The smallest case \(a=b=0,c=1\) (five vertices; 3 pins and 2 internal) illustrates the distinction. For the pairwise distinct **collinear pinned tuple** \(x=(1,0), y=(2,0), r=0\), choose internal \(A=(0,1), B=(1,1)\). The angle determinant \([X-\bar A,Y-\bar A][\bar A,\bar B]\) is \(-1\). At the different full configuration \(A=(0,1), B=(0,\frac12)\), with the **same** pins, \(v_A=0\), \(v_B=(0,1)\) is an explicit pinned parallel infinitesimal motion (both \(B\)-incident directions vertical). The angular determinant is zero there. All five positions are pairwise distinct. This is a smallest example with three terminals of a *special full configuration* angular drop: connected scalar graphs in \((2,0)\) satisfy \(2m\ge m+3-1\), hence \(m\ge2\). It is **not** a counterexample involving generic motion at fixed special pin geometry; planar pinned Laman excludes that for pairwise distinct pins.

The same collinear pin tuple makes the tree's degree-one integrated source tensor vanish since \([X,Y]=0\), even though generic angular rank persists. With \(\lambda_A=\gamma(0,1),\lambda_B=\beta(0,1)\), the all-source formula gives the positive mixed source coefficient
\[
[\gamma\beta]\mathcal A=\int_{\triangle}\frac{p q(p+2q)}{Q^2}\,dp\,dq>0
\]
for these pins; the two same-direction sources kill the source-source bracket, while \([Y-X,(0,1)]=1\). This is an exact distinction between angular rank, leading integrated tensor, and integrated survival.

## Independent exact orientation replay

This Node script evaluates the original whole angular matrix in 448 nonzero integer configurations, for all arm allocations with \(c\ge1\) and path counts \(n=1,\ldots,6\). It checks the bare two-edge determinant times all path determinants with the stated grouped sign. The rows of tested/nonzero counts are respectively 8, 24, 48, 80, 120, 168; all pass.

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

let rows=[];
for(let n=1;n<=6;n++){
 let tests=0,good=0;
 for(let a=0;a<n;a++)for(let b=0;b<n-a;b++){
  const c=n-a-b,E=[[0,3],[1,3]], I=[3], paths=[];
  let j=4;
  for(let [u,v,l] of [[0,3,a],[1,3,b],[3,2,c]])for(let h=0;h<l;h++){
   E.push([u,j],[j,v]);I.push(j);paths.push([u,v,j]);j++;
  }
  for(let k=1;k<=8;k++){
   const X=Array.from({length:j},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);X[2]=[0n,0n];
   let exact=(-1n)**BigInt(1+(n+1)*n/2)*det2(sub(X[0],X[3]),sub(X[1],X[3]));
   for(let [u,v,w]of paths)exact*=det2(sub(X[u],X[v]),sub(X[w],X[v]));
   let observed=ang(X,E,I);
   if(exact!==observed)throw Error("three-terminal fan sign identity");
   if(observed)good++;
   tests++;
  }
 }
 rows.push({n,tests,good});
}
console.log(JSON.stringify(rows));

```
## Equilateral specialization: exact cyclotomic dilogarithm in the one-loop graph

Let all three distances equal \(L>0\), take \(a=b=0,\ c=n\), and retain the source direction \([X,\nu]=[Y,\nu]=1\). The normalized coefficient is \(\epsilon_n n(n+1) I_n\) after dividing out \([X,Y]/L^{2n+4}\), where the positive simplex integral reduces to
\[
I_n=\int_0^1\int_0^1\frac{w^n(1-w)}{1-w+w\,t(1-t)}\,dw\,dt.
\]
Indeed use relative ratios \(p=(1-s)t,\ q=(1-s)(1-t)\), then \(w=s/[s+(1-s)t(1-t)]\); the Jacobians cancel the other numerator/denominator powers. For \(n=2\) (one loop) we obtain exactly
\[
\boxed{\displaystyle
[\alpha_1\alpha_2]\mathcal A=
\frac{[X,Y]}{L^8}\left(
\frac{20}{9}-\frac{16}{9\sqrt3}\operatorname{Cl}_2(\pi/3)\right)
=\frac{[X,Y]}{L^8}\left(\frac{20}{9}-\frac43 L(2,\chi_{-3})\right).}
\]
The two expressions use only the standard \(\operatorname{Cl}_2(\theta)=\operatorname{Im}\operatorname{Li}_2(e^{i\theta})\), the series relation \(\operatorname{Cl}_2(\pi/3)=\tfrac32\operatorname{Cl}_2(2\pi/3)\), and \(\operatorname{Cl}_2(2\pi/3)=\tfrac{\sqrt3}2 L(2,\chi_{-3})\), where \(\chi_{-3}\) has values \(1,-1,0\) on residues \(1,2,0\bmod3\). This is a graph occurrence of a cyclotomic dilogarithm, not an irrationality or linear independence theorem for the constant.

## All-order classical-constant reduction for this subfamily

Set \(r=t^2-t+1,\ T=1-r=t(1-t)\). Integrating \(w\) gives
\[
J_n(r)=\frac{T}{r^{n+2}}\left(\log T+\sum_{j=1}^n\frac{r^j}{j}\right)
        +\frac1{(n+1)r},\qquad I_n=\int_0^1 J_n(r(t))dt.
\]
Locally at the roots of \(r\), \(J_n(r)\) is analytic using the branch \(\log(1-r)=0\) at \(r=0\). This also follows immediately from its original \(w\)-integral. To reduce all \(n\), put \(x_0=t-\frac12\), so \(r=x_0^2+\frac34\), and use
\[
r^{-m-1}=
\frac{d(x_0r^{-m})/dt+(2m-1)r^{-m}}{(3/2)m}.
\]
It gives rational \(A_n(t)\) and \(c_n\in\mathbb Q\) such that \((1-r)r^{-n-2}=A_n'+c_n/r\). Write \(J_n=(A_n\log T)'+c_n\log T/r+G_n\) with \(G_n\) rational. At the two roots of \(r\), the first term is the derivative of a meromorphic function (hence has vanishing residue), the second is analytic, and the whole \(J_n\) is analytic. Therefore \(G_n\) has no simple residue at either nonreal root: there is no independent arctangent constant from integrating it. At \(t=0,1\) the only possible poles of \(G_n\) are simple from \((\log T)'\); their cutoff logs cancel the explicit endpoint term \(A_n\log T\), with zero residual log constants because \(T\sim t\) or \(1-t\). Removing these two simple poles leaves a rational function with zero residues at all finite poles and hence a rational primitive with rational endpoint values. Thus the only nonelementary constant is
\[
\int_0^1\frac{\log T}{r}\,dt=-\frac{4}{\sqrt3}\operatorname{Cl}_2(\pi/3),
\]
which follows by symmetric splitting of \(\log T\), partial fractions at the sixth roots of unity and termwise integration of the dilogarithm series (or dominated Abel limit). This proves \(I_n\in\mathbb Q+\mathbb Q\,\operatorname{Cl}_2(\pi/3)/\sqrt3\) for this equilateral leading subfamily only. The rational residual coefficient is explicit: if \(b_m=(4/3)^{m-1}(2m-3)!!/(2m-2)!!\) is the coefficient of \(r^{-1}\) in the Hermite reduction of \(r^{-m}\), \(c_n=b_{n+2}-b_{n+1}=b_{n+1}(n-1)/(3(n+1))\). For all \(n\ge2\) this multiplicative Clausen coefficient is nonzero (not a claim of rational independence).

For \(n=2\) the derivative term is explicit:
\[
A_2(t)=\frac{(2t-1)(2t^4-4t^3+7t^2-5t+9)}{54r^3},\qquad c_2=2/27.
\]
The rational remainder after removing the endpoint poles \(1/(6t)+1/(6(1-t))\) is
\[
-\frac{4}{27r}-\frac4{9r^2}+\frac2{3r^3},
\]
whose integral is \(10/27\) by the same recurrence (all arc terms cancel). Therefore \(I_2=10/27-(8/27\sqrt3)\operatorname{Cl}_2(\pi/3)\), proving the one-loop coefficient. An independent positive two-dimensional 50-digit mpmath quadrature gives \(I_2=0.19674761194892897106655094156501651340034051780475\), matching the closed constant to the displayed precision; the normalized loop coefficient is \(1.18048567169357382639930564939\ldots\).

Exact Hermite-reduction replay (SymPy), printing the rational, spurious arc coefficient, and true Clausen coefficient for \(n=1,\ldots,8\); the no-residue argument establishes the formula for arbitrary \(n\), not the finite replay:

```python

import sympy as s
r=s.symbols('r');a=s.Rational(3,4)
V=[None,(0,s.Integer(1))]
# primitive x*A_m(r)+c_m * integral r^-1; upper-lower endpoint x difference =1 and r=1
for m in range(1,11):
 A,c=V[m]
 V.append((1/r**m/(2*m*a)+(2*m-1)*A/(2*m*a),(2*m-1)*c/(2*m*a)))
for n in range(1,9):
 A=V[n+2][0]-V[n+1][0];c=V[n+2][1]-V[n+1][1]
 G=s.apart(2*(r-a)*A/(1-r)+(1-r)*sum(1/(j*r**(n+2-j)) for j in range(1,n+1))+1/((n+1)*r),r)
 ep=s.limit((1-r)*G,r,1)
 R=s.apart(G-ep/(1-r),r)
 ar=s.simplify(sum(s.expand(R).coeff(r,-j)*V[j][1] for j in range(1,n+3)))
 rat=s.simplify(sum(s.expand(R).coeff(r,-j)*V[j][0].subs(r,1) if hasattr(V[j][0],'subs') else 0 for j in range(1,n+3)))
 print(n, 'R',R,'rat',rat,'arc',ar,'Cl2/√3',-4*c,'l',ep)

```
## Short exact recurrence for every equilateral coefficient

Write \(L_*=L(2,\chi_{-3})\) and \(I_n=A_n+B_n L_*\); the normalized graph coefficient is \(\epsilon_n n(n+1)I_n\) for \(n\ge1\). An explicit constant-order recurrence computes the rational coefficient without symbolic Hermite reduction. With \(A_0=0,A_1=1/3\), \(B_0=1,B_1=0\), it is
\[
\begin{aligned}
(3n+9)A_{n+2}&=(7n+13)A_{n+1}-(4n+2)A_n-\frac{2}{(n+1)(n+2)},\\
(3n+9)B_{n+2}&=(7n+13)B_{n+1}-(4n+2)B_n,\qquad n\ge0.
\end{aligned}
\]
Equivalently the homogeneous coefficient has the closed form
\[
B_n=\frac{1-n}{3^n(n+1)}\binom{2n}{n}.
\]
It follows either by substitution in the recurrence or by converting the Hermite coefficient \(-4c_n/\sqrt3\) of \(\operatorname{Cl}_2(\pi/3)\) to \(-3c_n L_*\).

To derive the recurrence, put
\[
F(w)=\int_{-1/2}^{1/2}\frac{dx}{1-w(3/4+x^2)},\qquad G(w)=(1-w)F(w).
\]
Then \(I_n=\int_0^1 w^nG(w)dw\). Integrating \(\partial_x[x/(1-w(3/4+x^2))]\) first for \(0<w<1\) gives
\[
(1-3w/2)F+2w(1-3w/4)F'=\frac1{1-w},\qquad
2w(1-3w/4)(1-w)G'+(1-w/2)G=1-w.
\]
Multiply the second equation by \(w^n\) and integrate by parts. Since \(0<G(w)\le1\), the boundary product \(2w^{n+1}(1-3w/4)(1-w)G\) tends to zero at both ends. Integrating its first derivative by parts produces precisely the stated inhomogeneous moment recurrence. The first physical moment is \(I_1=1/3\): the Hermite primitive for \(T/r^3\) is \((t-1/2)/(3r^2)\), and the rational remainder after removing the canceling endpoint poles is \(1/(2r^2)-1/(3r)\); its integral is \(1/3\) from the derivative identity already displayed. The previously evaluated \(I_2=10/27-(2/9)L_*\) then implies \(I_0=L_*\) by the moment recurrence at \(n=0\). This auxiliary moment need not correspond to a graph.

For the graph normalization (including the orientation sign), the first values by loop order \(n-1\) are
\[
\begin{array}{c|r|r}
\text{loops}&\text{rational term}&\text{coefficient of }L_*\\\hline
0&2/3&0\\
1&20/9&-4/3\\
2&-137/27&40/9\\
3&-815/81&280/27\\
4&2993/162&-560/27\\
5&78379/2430&-3080/81
\end{array}
\]
Here the coefficient still multiplies \([X,Y]/L^{2n+4}\), with \(L\) the equilateral side length, distinct from \(L_*\).

### Stable integral representation and large-loop behavior

Evaluation by subtracting \(A_n\) and \(-B_nL_*\) becomes ill-conditioned at large \(n\), though the recurrence remains exact over the rationals. The direct positive integral can instead use
\[
G(w)=\frac{2(1-w)}{\sqrt{w(1-3w/4)}}
\operatorname{artanh}\!\left(\frac12\sqrt{\frac{w}{1-3w/4}}\right),\quad 0<w<1.
\]
Writing \(s=1-w\) shows \(G(1-s)=2s\log(1/s)+O(s^2\log(1/s))\): the artanh argument is \(1-2s+O(s^2)\) and the prefactor is \(4s+O(s^2)\). An error bound on \(w\ge1/2\) follows by Taylor bounds near 1 and boundedness on the remaining compact interval; \(w\le1/2\) contributes exponentially in \(n\). The beta integral differentiated in its second parameter gives
\[
I_n=\frac{2(H_{n+2}-1)}{(n+1)(n+2)}
   +O\!\left(\frac{\log n}{n^3}\right),\qquad
n(n+1)I_n=2\log n+2\gamma-2+O\!\left(\frac{\log n}{n}\right).
\]
Thus the sign-stripped, dimensionless graph coefficient grows logarithmically rather than exponentially. For \(n\ge2\), the cruder bound \(0<I_n<1/(n+1)\) gives the certified rational enclosure
\[
\frac{A_n-1/(n+1)}{|B_n|}< L_* < \frac{A_n}{|B_n|}.
\]
This is an approximation, not an irrationality result.

### Independent replay

The first loop rows above follow by exact rational arithmetic in this complete script. The numerical test integrates the distinct one-dimensional elementary representation of \(G\), without using the moment ODE or Hermite reduction in the quadrature:

```python
from fractions import Fraction as Q
from math import comb
A = [Q(0), Q(1,3)]
B = [Q(1), Q(0)]
for n in range(7):
    A.append(((7*n+13)*A[-1]-(4*n+2)*A[-2]-Q(2,(n+1)*(n+2)))/(3*n+9))
    B.append(((7*n+13)*B[-1]-(4*n+2)*B[-2])/(3*n+9))
for n, (a, b) in enumerate(zip(A, B)):
    assert b == Q((1-n)*comb(2*n,n), (n+1)*3**n)
    if n:
        sign = (-1)**(1+n*(n+1)//2)
        print(n-1, sign*n*(n+1)*a, sign*n*(n+1)*b)
import mpmath as mp
mp.mp.dps = 35
Lstar = 2*mp.im(mp.polylog(2, mp.exp(2j*mp.pi/3)))/mp.sqrt(3)
def mpq(q):
    return mp.mpf(q.numerator)/q.denominator
def G(w):
    if not w:
        return mp.mpf(1)
    if w == 1:
        return mp.mpf(0)
    d = 1-3*w/4
    return 2*(1-w)*mp.atanh(mp.sqrt(w/d)/2)/mp.sqrt(w*d)
for n in [0,1,2,3,5,8]:
    checked = mp.quad(lambda w: w**n*G(w), [0,mp.mpf('.5'),1])
    assert abs(mpq(A[n])+mpq(B[n])*Lstar-checked) < mp.mpf('1e-32')
    print(n, mp.nstr(checked,30))
```

## Isosceles extension: two different cyclotomic constants at 90 and 120 degrees

Take \(a=b=0,c=n\) in the graph and set \(B=\|x-r\|^2=\|y-r\|^2>0\), \(h=\|x-y\|^2/B\). Write \(d=1-h/4\), distinct from the path count \(a\) above. The result applies to \(0<h<4\) and \([X,Y]\ne0\). Its exact coefficient is
\[
[\alpha_1\cdots\alpha_n]\mathcal A
=\frac{\epsilon_n[X,Y]}{B^{n+2}}\frac{n(n+1)}{h}\,I_n(h),
\quad
I_n(h)=\int_0^1dt\int_0^1dw\,\frac{w^n(1-w)}{1-w+w\,h t(1-t)}.
\]
Indeed \(p=(1-s)t,q=(1-s)(1-t)\) has absolute Jacobian \(1-s\); factor \(Q=B(1-s)[s+(1-s)h t(1-t)]\). With \(w=s/[s+(1-s)h t(1-t)]\), put \(T=h t(1-t)\) and \(g=1-w+wT\), so \(s=wT/g\), \(1-s=(1-w)/g\), and \(ds=T\,dw/g^2\). Direct substitution leaves \(B^{-n-2}h^{-1}w^n(1-w)/g\).

Set \(R=1-T=d+h(t-1/2)^2\) and \(C_h=\int_0^1(\log T)/R\,dt\). The rational moment recurrence is
\[
2d(n+3)I_{n+2}(h)
=[2(d+1)(n+2)+1-2d]I_{n+1}(h)-(2n+1)I_n(h)-\frac1{(n+1)(n+2)}.
\]
To derive it, generalize the equilateral \(F\) above to \(\int_{-1/2}^{1/2}dx/[1-w(d+hx^2)]\). The very same integration of \(\partial_x[x/(1-w(d+hx^2))]\) gives \((1-2dw)F+2w(1-dw)F'=1/(1-w)\). Integrate the resulting \(G=(1-w)F\) equation against \(w^n\), with the same zero endpoint products. Initial values are
\[
I_0=\frac{\log h}{2d}+\left(\frac{1}{2d}-1\right)C_h,
\qquad
I_1=\frac{1}{4d}+(P+Q_1)\log h+Q_1 C_h,
\quad P=\frac1{4d},\quad Q_1=\frac{3-4d}{8d^2}.
\]
For direct verification, take \(x=t-1/2\). The derivatives of \(U_0=x/(2dR)\) and \(U_1=x(P/R^2+Q_1/R)\) are the logarithmic prefactors \(T/R^2\) and \(T/R^3\) minus, respectively, \((1/(2d)-1)/R\) and \(Q_1/R\). Expand \(J_n=(U_n\log T)'+c_n\log T/R+G_n\) for these two values only. For \(n=0\), \(G_0=1/[4d\,t(1-t)]\). For \(n=1\), \(G_1=(P+Q_1)/[2t(1-t)]+1/(2R^2)-1/(4dR)\). The endpoint poles cancel the logs in the explicit derivative term, leaving \([U_n(1)-U_n(0)]\log h\), since \(T\sim ht\) and \(h(1-t)\). The remaining rational integral for \(n=1\) is \(1/(4d)\), from \(\partial_t(x/R)=-1/R+2d/R^2\).

For the period, put \(\phi=\arcsin(\sqrt h/2)\in(0,\pi/2)\), and on the positive half of the centered interval use \(t-\frac12=\sqrt{d/h}\tan u\). The range is \(0<u<\phi\). Then \(dt/R=du/\sqrt{dh}\) and
\[
T=\frac{\sin(\phi+u)\sin(\phi-u)}{\cos^2u},\qquad
C_h=\frac2{\sqrt{dh}}\left[\int_0^{2\phi}\log\sin v\,dv-2\int_0^\phi\log\cos v\,dv\right].
\]
Both logarithms are ordinary real logs on the open intervals because \(0<2\phi<\pi\); endpoints have only integrable logarithms. The Clausen derivative \(d\operatorname{Cl}_2(v)/dv=-\log|2\sin(v/2)|\) gives
\[
C_h=-\frac{\operatorname{Cl}_2(4\phi)+2\operatorname{Cl}_2(\pi-2\phi)}{\sqrt{dh}}
=-\frac{2\operatorname{Cl}_2(2\phi)}{\sqrt{dh}},
\]
using \(\operatorname{Cl}_2(\pi-v)=\operatorname{Cl}_2(v)-\tfrac12\operatorname{Cl}_2(2v)\). There is no complex logarithm branch choice. The endpoint \(h=4\) is excluded: \(d=0\), the pinned triangle is diametric and collinear, and \([X,Y]=0\). Neither the displayed recurrence divided by \(d\) nor its initial-value expressions should be evaluated at \(h=4\). The integral for each \(I_n(h)\) itself has a finite limit as \(h\to4^-\), by \(0<(1-w)/(1-w+wT)\le1\); individual constituent expressions with \(1/d\) are ill-conditioned there. The \(h=0\) configuration has coincident terminals and is also excluded.

Examples for one loop, each normalized by \([X,Y]/B^4\):
\[
\begin{array}{c|c|l}
h&\text{angle at }r&\text{coefficient}\\\hline
1&60^\circ&20/9-(4/3)L(2,\chi_{-3})\\
2&90^\circ&5/2+5\log2-6\,\operatorname{Cl}_2(\pi/2)\\
3&120^\circ&20/3+34\log3-56L(2,\chi_{-3})
\end{array}
\]
At \(h=2\), \(\operatorname{Cl}_2(\pi/2)\) is Catalan's constant by its sine series. For each rational \(h\in(0,4)\), all coefficients lie in the rational span of \(1,\log h,C_h\). This is a constructive evaluation of this oriented source coefficient only, not a statement about arithmetic independence.

### Isosceles verification replay

The following reproduces elementary one-dimensional quadratures independently of the moment recurrence at \(h=2/5,1,2,3,18/5\) and \(n=0,1,2,5,8\). It independently checks the \(C_h\) identity by direct quadrature and hard-checks the three exact symbolic one-loop reductions against their independently quadrature-verified recurrence values. Expected normalized values in increasing \(h\) begin \(3.66308971130211566855,\ 1.18048567169357382639,\ 0.46994233773641245675,\ 0.26654935917916354954,\ 0.20512714649898369001\).

```python
import mpmath as m
m.mp.dps = 45
Gcat = m.catalan
Lstar = 2*m.im(m.polylog(2,m.exp(2j*m.pi/3)))/m.sqrt(3)
exact = {1:m.mpf(20)/9-m.mpf(4)/3*Lstar,
         2:m.mpf(5)/2+5*m.log(2)-6*Gcat,
         3:m.mpf(20)/3+34*m.log(3)-56*Lstar}
for h in map(m.mpf, ['0.4','1','2','3','3.6']):
    d = 1-h/4
    C = -2*m.im(m.polylog(2,m.exp(2j*m.asin(m.sqrt(h)/2))))/m.sqrt(d*h)
    assert abs(C-m.quad(lambda t:m.log(h*t*(1-t))/(1-h*t*(1-t)),[0,m.mpf('.5'),1])) < m.mpf('1e-40')
    P, Q1 = 1/(4*d), (3-4*d)/(8*d*d)
    I = [m.log(h)/(2*d)+(1/(2*d)-1)*C, 1/(4*d)+(P+Q1)*m.log(h)+Q1*C]
    for n in range(7):
        I.append(((2*(d+1)*(n+2)+1-2*d)*I[-1]-(2*n+1)*I[-2]-1/(m.mpf(n+1)*(n+2)))/(2*d*(n+3)))
    def G(w):
        if w == 0: return m.mpf(1)
        if w == 1: return m.mpf(0)
        a = 1-d*w
        return 2*(1-w)*m.atanh(m.sqrt(h*w/a)/2)/m.sqrt(h*w*a)
    for n in [0,1,2,5,8]:
        assert abs(m.quad(lambda w:w**n*G(w),[0,m.mpf('.5'),1])-I[n]) < m.mpf('1e-37')
    if h in exact:
        assert abs(6*I[2]/h-exact[h]) < m.mpf('1e-40')
    print(m.nstr(h),m.nstr(6*I[2]/h,33))
```
