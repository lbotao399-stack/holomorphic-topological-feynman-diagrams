# Definite mixed fan: a nonclassical geometric function detected by the positive elliptic cut

## Scope and theorem

Take any leading odd-\(n\) mixed three-terminal fan coefficient in the one-half arm-parity class, with equal fixed real coordinates. Relabel simplex variables so the single half-integral exponent belongs to \(s\), and scale out the nonzero known angular and Gaussian constant and boundary factor. Its ordinary definite geometric function, with \(B_0,B_1>0\) fixed and \(\ell\) variable, is
\[
J(\ell)=\int_\triangle
   \frac{p^m q^k s^{j-1/2}}{\ell pq+B_1ps+B_0qs}\,dp\,dq,
\qquad m,k,j\in\mathbb Z_{\ge0}.
\]
On the physical strict-triangle interval
\[
(\sqrt{B_1}-\sqrt{B_0})^2<\ell<(\sqrt{B_1}+\sqrt{B_0})^2
\]
the original holomorphic pins are noncollinear. The factor removed to get \(J\) is algebraic and nonzero on this interval. Indeed one may realize the pins in the relabeled orientation by setting one pin to 0, another to \(\sqrt{B_1}\), and the third to \(\sqrt{B_0}e^{i\theta}\), with \(\cos\theta=(B_1+B_0-\ell)/(2\sqrt{B_1B_0})\); any removed terminal coordinate difference is a nonzero algebraic function of \(\ell\).

**The definite function \(J(\ell)\), not merely a variable-cutoff primitive, does not belong to the classical class consisting of finite algebraic-coefficient combinations of algebraic functions, logarithms, products of two logarithms, and ordinary \(\operatorname{Li}_2\) of algebraic arguments.** Algebraicity is in \(\ell\) with the fixed geometric constants admitted. This theorem does not classify the arithmetic nature of an individual \(J(\ell_0)\), even for algebraic \(\ell_0\). It is a statement about analytic continuation of the full definite family. There is no separate claim for every coefficient of the unexpanded source-dependent amplitude; the insertion extension below specifies a class that is proved.

## Stieltjes formula: the full cut is a positive complete elliptic period

Put \(p=(1-s)t,q=(1-s)(1-t)\), \(T=t(1-t)\), and \(B=B_0+(B_1-B_0)t>0\) on \([0,1]\). After canceling the simplex Jacobian with the common factor of \(Q\), put \(R=s B/[(1-s)T]\). Then \(s=RT/(B+RT)\), \(1-s=B/(B+RT)\), and \(ds=BT\,dR/(B+RT)^2\). Direct substitution gives the exact Stieltjes representation
\[
J(\ell)=\int_0^\infty\frac{C(R)}{R+\ell}\,dR,\qquad
C(h)=h^{j-1/2}\int_0^1
 \frac{t^m(1-t)^k T^{j-1/2}B^{m+k}}
      {(B+hT)^{m+k+j+1/2}}\,dt>0 \quad (h>0).
\]
Tonelli proves this for \(\ell>0\). The right side gives its holomorphic extension off the negative real axis. For rigor near endpoints, \(C(h)=O(h^{j-1/2})\) as \(h\downarrow0\). At infinity, split the \(t\) interval into two halves and use \(T\asymp t\) on the first half, \(T\asymp1-t\) on the second, with \(B\) bounded above and below by positive constants. Rescaling \(t\mapsto t/h\) gives \(O(h^{-m-1}(1+\log h))\) on the first half and \(O(h^{-k-1}(1+\log h))\) on the second; the log is only needed when the opposite exponent is zero. These suffice for the Stieltjes integral. The density is smooth at every \(h>0\), including through derivatives dominated on compact \(h\) intervals. The elementary Cauchy-transform boundary value formula then gives
\[
\operatorname{Disc}J(-h):=J(-h+i0)-J(-h-i0)=-2\pi i C(h).
\]
One can prove this without a distributional convention by writing the difference as \(-2i\epsilon\int C(R)/[(R-h)^2+\epsilon^2]dR\): near \(R=h\) it is the approximate identity, and the endpoint bounds make the complementary piece tend to zero. The real principal values exist after subtracting \(C(h)\) locally.

For \(h>0\), use the smooth genus-one curve
\[
E_h:\quad Y^2=t(1-t)\,[B(t)+h\,t(1-t)]
\]
with four distinct simple roots. The two moving roots of the last bracket are \(t_-<0<t=0<1<t_+\). Write \(r=m+k+j\). The differential
\[
\omega_h=\frac{t^m(1-t)^k\,T^j B(t)^{m+k}}{[B(t)+hT]^r}\,\frac{dt}{Y}
\]
is of the second kind. At \(t=0,1\), \(dt/Y\) is regular on the curve. At either moving branch root, use the square root of \(t-t_\pm\) as local parameter; the rational multiplier is an even function of that parameter, and \(dt/Y\) is a regular even coefficient times its differential. Thus poles there have no residues. There is no pole at either point at infinity, since the rational multiplier has numerator/denominator degrees at most \(2r\) and \(2r\), and \(dt/Y\) is regular. Its period over the real oval running from \(0\) to \(1\) on the positive sheet and returning on the negative sheet is exactly \(2h^{1/2-j}C(h)>0\). This is a nonzero homology period on a compact elliptic curve of the full definite cut, not a cutoff artifact.

## Why the definite geometry function cannot be classical

The elliptic family above is a non-isotrivial finite algebraic pullback of the Legendre elliptic family. To see this directly and obtain the required monodromy, on a finite algebraic cover label the two moving roots and map three of the four branch points to \(0,1,\infty\) by a Möbius transformation. The fourth is a cross ratio \(\nu(h)\); for instance one cross ratio is \(t_-(t_+-1)/(t_+(t_--1))\). For positive finite \(h\) its value is nonzero, while \(h\to\infty\) sends \(t_-\to0,t_+\to1\) and the cross ratio to zero. Thus it is a nonconstant algebraic map. A further quadratic cover, if needed, removes the multiplicative square twist in the equation. On the smooth compactification of the parameter cover a nonconstant algebraic map is finite. Remove its branch values as well as \(0,1,\infty\) and their inverse images; it is then a finite topological covering. Its monodromy image in the original Legendre base has finite index: the finite-index subgroup on the base with extra punctures maps under the surjection obtained by filling them, and its image still has finite index. The same conclusion holds after any further finite algebraic cover.

The rank-two Legendre period local system has irreducible monodromy even after any such finite cover. One quick proof uses the two independent germs \(K(\nu)\) and \(K(1-\nu)\), where
\[
K(\nu)=\int_0^{\pi/2}(1-\nu\sin^2\theta)^{-1/2}\,d\theta.
\]
They solve \(\nu(1-\nu)F''+(1-2\nu)F'-F/4=0\), which follows by differentiating the binomial/Beta series at zero and analytic continuation. The regular singularities at \(0\) and \(1\) each have one analytic solution and a genuine logarithmic solution. For example, \(K(\nu)\) is analytic nonzero at \(0\) and has a nonzero \(-\frac12\log(1-\nu)\) term at \(1\) from the \(\theta=\pi/2\) endpoint. The roles reverse for \(K(1-\nu)\). Thus the two local monodromies are nontrivial unipotents with distinct unique fixed lines. Any finite-index subgroup contains positive powers of both monodromies and therefore has no invariant line. These germs are periods of the Legendre double cover by the elementary Euler integral for \(K\), so this describes the elliptic homology monodromy as well (dualizing, if necessary, leaves irreducibility unchanged).

Since \(\omega_h\) is algebraic in \(h\) and has no residues, a locally constant compact homology cycle maps linearly to a well-defined germ of its period. The map intertwines analytic continuation; its kernel is a monodromy-invariant linear space. The strictly positive real-oval period shows the map is nonzero and irreducibility forces injectivity. Consequently the branch span of \(C(h)\) contains this irreducible rank-two local system. The prefactor \(h^{j-1/2}/2\) is immaterial after a finite algebraic cover.

By contrast, any function in the stated classical class has a finite-dimensional continuation span with a filtration whose graded pieces are trivial after passing to a finite cover that makes every algebraic coefficient and argument single-valued. For a fixed finite set of such functions, take the span generated by the algebraic coefficient functions (depth 0), their products with the requisite logs (depth 1), and their products with the log products or dilogarithms in the expression (depth 2). Include logs of each dilogarithm argument so this is monodromy-stable. A loop changes a log by a constant, a product of two logs by depth-1 terms, and a dilogarithm by a constant plus a constant times the log of its argument. The last assertion follows by differentiating \(\operatorname{Li}_2(z)\), then observing that the variation of \(\log(1-z)\) is constant. Thus such a span admits a complete invariant flag; it cannot have an irreducible rank-two subquotient. This remains true for the difference of two analytic branches of a classical expression; if an algebraic sheet has permuted, take the compositum of the finite covers for the two branches.

If the Euclidean definite \(J\) agreed with a classical formula on an open interval, analytic continuation would give classical formulas for both boundary branches on an open part of the negative axis. Their difference would make \(C(h)\) classical there, contradicting its irreducible branch span. This proves the definite geometric-function theorem. No limiting formal variable cutoff is used.

## Nonnegative polynomial insertions

The obstruction also holds for \(J\) with any fixed nonzero nonnegative real polynomial \(P(p,q,s)\) on the simplex, independent of \(\ell\). The density acquires the factor \(P(Bt/(B+hT), B(1-t)/(B+hT), hT/(B+hT))\). This is rational with possible poles only at the moving branch roots, and bounded at \(t=\infty\) since all three arguments have finite limits. The differential stays second kind, and its oval period is positive for some \(h>0\): the cut level sets as \(h\) varies sweep the open simplex, and a nonzero nonnegative polynomial is strictly positive on some open subset there. The same irreducibility proof applies. This includes positive coordinate moments and appropriate fixed polynomial combinations; no assertion is made that every arbitrary holomorphic Taylor projection yields a nonnegative insertion independent of the geometry.

## Exact benchmark and independent check

For \(m=k=1,j=0\) and \(B_0=B_1=1\), the cut density becomes
\[
C(h)=\frac1{\sqrt h}\int_0^1\frac{\sqrt{t(1-t)}}{(1+h\,t(1-t))^{5/2}}\,dt
=\frac{(1+\mu)E(\mu)-(1-\mu)K(\mu)}
 {6\sqrt h\,\mu(1-\mu)^2}
=\frac{K(\mu)+2(1+\mu)K'(\mu)}{6\sqrt h(1-\mu)},\quad \mu=-h/4.
\]
For a direct check, substitute \(t=(1-v)/2\), use the symmetry in \(v\), and take \(v=\cos\theta\). This gives \(C=\frac1{2\sqrt h}\int_0^{\pi/2}\sin^2\theta(1-\mu\sin^2\theta)^{-5/2}d\theta\). Differentiate the standard elementary elliptic identity \(\int_0^{\pi/2}(1-\mu\sin^2\theta)^{-3/2}d\theta=E(\mu)/(1-\mu)\); that identity follows by differentiating \(\sin\theta\cos\theta/\sqrt{1-\mu\sin^2\theta}\) and adding the resulting zero boundary integral. The two derivative relations \(E'=(E-K)/(2\mu)\) and \(E=(1-\mu)(K+2\mu K')\) follow likewise by differentiation and the same vanishing boundary integral. At \(h=4\), \(\mu=-1\) and the derivative term drops out:
\[
C(4)=\frac{K(-1)}{24}
=\frac{\operatorname B(1/4,1/2)}{96}
=\frac{\Gamma(1/4)^2}{96\sqrt{2\pi}}>0 .
\]
Here \(K(-1)=\int_0^1(1-v^4)^{-1/2}\,dv\) by \(v=\sin\theta\); its beta integral and Euler reflection give the formula. This is an exact special value of the analytically continued **cut**, not of the Euclidean graph itself. The geometric nonclassical theorem permits special definite values, including special cut values, to have such simpler representations.

The following independent checks compare the direct positive density integral to the elliptic formula and approximate the discontinuity by finite imaginary shifts of the Stieltjes transform. They are normalization checks; the analytic positivity, monodromy and discontinuity results are exact.

```python
import mpmath as m
m.mp.dps=35
def C(q):
    z=-q/4
    return ((1+z)*m.ellipe(z)-(1-z)*m.ellipk(z))/(6*m.sqrt(q)*z*(1-z)**2)
for q in map(m.mpf, ['.25','1','4','9']):
    direct=m.quad(lambda t:m.sqrt(t*(1-t))/(1+q*t*(1-t))**m.mpf('2.5'),[0,m.mpf('.5'),1])/m.sqrt(q)
    assert abs(C(q)-direct)<m.mpf('1e-31')
    print(m.nstr(q,5),m.nstr(C(q),27))
assert abs(C(4)-m.beta(m.mpf('.25'),m.mpf('.5'))/96)<m.mpf('1e-34')
target=m.pi*C(4)
for eta in map(m.mpf,['.1','.01','.001','.0001']):
    v=m.quad(lambda q:eta*C(q)/((q-4)**2+eta**2),[0,1,4-eta,4,4+eta,8,m.inf])
    print(m.nstr(eta),m.nstr(v,20),m.nstr(v-target,8))
assert abs(v-target)<m.mpf('1e-5')
```


## A genuinely source-dependent, physically symmetrized positive cut

The same complete-cycle obstruction occurs in an infinite subsequence of actual source Taylor coefficients. This does not require a privately chosen polynomial numerator. In the relabeled simplex choose the pin corresponding to the half-integral barycentric coordinate as the holomorphic origin, and put the other two holomorphic pins at \(e^{i\theta}\) and \(e^{-i\theta}\); all real coordinates remain zero. This may be a translation of the original root convention, so the actual translated amplitude is used before extracting its source jet. The scalar geometry satisfies \(B_0=B_1=1\) and \(\ell=4\sin^2\theta\). Divide out the same orientation, Gaussian, and nonzero algebraic boundary difference for each mirrored geometry. Consider the coefficient of \(\lambda_A^{2d}\prod_j\lambda_j\), where \(\lambda_A\) is the common central source and the product takes precisely one power of each path source. Every extra path phase term drops out of this coefficient because the angular integrand already includes one factor for each path. The only phase factor at extra source degree \(2d\) is \(M^{2d}/(2d)!\) with
\[
M=(p+q)\cos\theta+i(p-q)\sin\theta.
\]
Average this normalized coefficient with its mirror geometry, which replaces \(M\) by \((p+q)\cos\theta-i(p-q)\sin\theta\). The resulting polynomial insertion is algebraic (in fact polynomial) in \(\ell\), since odd cosine and sine powers do not occur:
\[
\frac1{(2d)!}\sum_{j'=0}^{d}
 \binom{2d}{2j'}(p+q)^{2d-2j'}(p-q)^{2j'}
 (1-\ell/4)^{d-j'}(-\ell/4)^{j'}.
\]
On the Stieltjes cut \(\ell=-h\), every term is nonnegative and the \(j'=0\) term is strictly positive throughout \(0<p,q,s<1\). The cut formula still applies when the insertion is polynomial in \(\ell\): distribute those powers outside the Stieltjes integrals before taking the two boundary values, or apply the approximate-identity argument to each coefficient separately. On each cut the insertion is rational on the same elliptic curve, with poles only at the moving branch roots and regularity at infinity as before. Therefore the exact full cut is a nonzero positive oval period, and the definite geometric function cannot be in the classical class for any \(d\ge0\). This is a mirror-symmetrized central-source coefficient of the fan itself, not an auxiliary cutoff or a function inferred from genus alone.


## Optional broader contrast: any finite dlog-iterated-integral class

The same monodromy argument excludes not just the displayed classical weight-two class but the explicitly defined larger class of finite algebraic-coefficient combinations of finite-length iterated integrals of \(d\log f\) on a finite algebraic parameter cover, where each \(f\) is a nonzero meromorphic function on that cover. Products may be converted by the shuffle identity. Concatenating a fixed based loop with the integration path changes an iterated integral only by constants times shorter iterated integrals, so the finite continuation span again has a filtration with trivial associated graded when algebraic coefficients are fixed. Thus no element in this class can have the above irreducible rank-two branch span. This does not concern classes that already permit integration of non-logarithmic elliptic differentials.


## Cautionary exact cancellation among physical coefficients

The obstruction is certainly not a claim that every combination of these definite values requires an elliptic master. For example, strip the known nonzero graph constants as in the theorem. Adding two paths on each of two distinct arms raises their two projective powers by one and preserves the one-half class. The three normalized physical coefficients therefore satisfy the exact positive identity
\[
\ell J_{m+1,k+1,j}+B_1J_{m+1,k,j+1}+B_0J_{m,k+1,j+1}
=\frac{\Gamma(m+1)\Gamma(k+1)\Gamma(j+1/2)}
       {\Gamma(m+k+j+5/2)}.
\]
Indeed their sum inserts \(Q\) and the resulting simplex integral is the Dirichlet beta integral. Each summand, as its own geometry-dependent function, has a positive elliptic cut, but the factors \(\ell,B_1,B_0\) combine to zero on the analytically continued cut \(Q=0\). This explicitly shows why the positivity statement in the theorem's polynomial-insertion extension assumes a geometry-independent insertion (or a separate positivity check after continuation, as in the phase symmetrization). Similarly the isosceles \((1,1,0)\) scalar integral at \(\ell=4\) has the known classical opposite-pin value \(17/48-G_{\rm Cat}/8\) despite its nonclassical dependence on \(\ell\). These examples sharply separate the function-level theorem from a claim about individual values or arbitrary combinations.

## Explicit two-loop representative and distinction of benchmark labels

The original mixed fan with fixed pins x,y,r and integrated vertices A,Bx,By,Br has edges x–A, y–A, x–Bx, Bx–A, y–By, By–A, A–Br, Br–r. It has E=8,V=7 and two loops. At equal real pin coordinates, one added length-two path on each arm gives effective shapes (2,2,1/2). In the canonical edge convention the leading coefficient of one holomorphic source per path is −3π² times (xbar−ybar) times J divided by 256, where J has numerator p q s^−1/2. The conditional paths carry shape 1/2 and the two original direct edges shape 3/2; the central real fourth Wick moment is nonzero. Thus the preceding complete elliptic cut is already a two-loop example. Within this connected, equal-real, bare scalar mixed-fan family, the zero-loop class is classical (all-three-half) and the one-loop class vanishes by its odd real moment. This is not a global minimum among other HT graphs or components.

For opposite unit-distance pins, the normalized Euclidean value J(4)=17/48−G_Cat/8, also for j=0. This is distinct from the analytic discontinuity at ell=−4. For the genuine m=k=j=1 case, C(4)=K(−1)/30−E(−1)/80 and J(4)=127/1440−G_Cat/16. In the latter case the additional insertion is a factor s in the simplex, and hT/(1+hT) in the cut. The cut identities follow by the substitution t=(1−cos theta)/2 and the zero-boundary derivative recurrence for the integrals of (1+sin² theta)^(-n-1/2); the Euclidean identities follow by s=u² and opposite-pin t splitting. Both j values were independently checked against direct high-precision definite integration. The generic monodromy obstruction is compatible with these simpler special values.
