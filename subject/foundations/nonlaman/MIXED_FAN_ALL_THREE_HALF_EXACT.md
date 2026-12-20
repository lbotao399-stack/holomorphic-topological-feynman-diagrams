# All-three-half mixed fan: positive definite formulas over the side-length field

This gives an exact classical reduction for the parity class \(a,b\) even, \(c\) odd. It concerns normalized scalar simplex moments of the same mixed \((1,1)\) fan with equal real coordinates at the pins; no altered heat kernels or momentum conventions are used. The comparison elliptic cut for the one-half class is in [the definite elliptic-cut note](MIXED_FAN_DEFINITE_ELLIPTIC_MONODROMY.md).

## Main result

Let \(\alpha=\sqrt{B_1}>0,\ \beta=\sqrt{B_0}>0,\ d=\sqrt\ell>0\) be the actual triangle side lengths, \(A=\alpha+\beta\), and let
\[
J_{P,Q,S}=\int_\triangle
\frac{p^P q^Q s^S}{\sqrt{pqs}\,[d^2pq+\alpha^2ps+\beta^2qs]}\,dp\,dq
\]
for integers \(P,Q\ge1,S\ge0\). For a graph with \(a,b\) even and \(c\) odd the leading exponents are \(P=(a+2)/2,Q=(b+2)/2,S=(c-1)/2\), and all finite Taylor coefficients involve only finite linear combinations with these exponents increased by nonnegative integers.

**Every \(J_{P,Q,S}\) has an explicit positive finite sum representation with terms in \(\pi\,\mathbb Q(\alpha,\beta,d)\)**. In particular no logarithms or dilogarithms are necessary even at generic noncollinear geometry. The \(\pi\) from this simplex result is separate from the Gaussian graph factor described below.

## Stieltjes and quadratic antiderivative

Write \(T=t(1-t)\), \(B=\beta^2+(\alpha^2-\beta^2)t\), and \(r=P+Q+S-1\). Changing \(p=(1-s)t,q=(1-s)(1-t)\), then \(h=s B/[(1-s)T]\), gives
\[
J_{P,Q,S}=\int_0^\infty\frac{h^{S-1/2} I(h)}{h+d^2}\,dh,\quad
I(h)=\int_0^1\frac{N(t)}{D(t)^{r+1/2}}\,dt,\quad
D=B+hT,\quad
N=t^{P+S-1}(1-t)^{Q+S-1}B^{P+Q-1}.
\]
This is the same Stieltjes substitution as in the one-half elliptic proof. All integrands used here are nonnegative and the simplex power counting proves finite convergence. The new cut has a conic radical \(\sqrt D\), not the quartic radical \(\sqrt{T D}\) of the one-half class.

The rationality of \(I\) has an especially short exact proof: solve
\[
F'D-(r-\tfrac12)FD'=N,\qquad \deg F\le2r-1.
\]
The linear operator maps the \(2r\)-dimensional space of polynomials of degree at most \(2r-1\) into itself (top-degree terms cancel). Its kernel for quadratic \(D\) with simple roots is zero: a solution of the homogeneous equation would be proportional to \(D^{r-1/2}\), not polynomial. Thus there is a unique polynomial with rational functions of \(h,\alpha,\beta\) as coefficients, and
\[
I(h)=\frac{F(1)}{\alpha^{2r-1}}-\frac{F(0)}{\beta^{2r-1}}.
\]
Although the linear system might have denominators at \(h=0\) and \(h=-(\alpha\pm\beta)^2\), only \(h=-A^2\) is a true possible pole: \(D\) loses degree at \(h=0\) and has repeated roots only at the other two values. The defining \(t\) integral is analytic for \(h\notin(-\infty,-A^2]\) because \(\min_{0<t<1} B/T=A^2\). This proves removability of \(h=0\) and \(h=-(\alpha-\beta)^2\), including \(\alpha=\beta\) where both are zero.

## A coefficientwise-positive explicit solution

An alternative to the linear system is the change of variable
\[
z=\sqrt{t/(1-t)},\quad U=\alpha z-\beta/z,\quad x=\alpha z,\quad y=\beta/z,\quad c_0=\alpha\beta,\quad H=h+A^2.
\]
Here \(xy=c_0,\ x-y=U\), and \(D=T(H+U^2)\). The whole open interval maps monotonically onto \(U\in\mathbb R\) because \(dU/dz=\alpha+\beta/z^2>0\). Direct substitution yields
\[
I(h)=2\alpha^{2Q-1}\int_{\mathbb R}
 \frac{x^{1-2Q}(x^2+\beta^2)^L}
 {(x+y)(H+U^2)^{r+1/2}}\,dU,\qquad L=P+Q-1.
\]
For instance, immediately before changing \(z\) to \(U\), the numerator and measure simplify to \(2z^{-2Q}(\alpha^2z^2+\beta^2)^L\,dz\); this supplies a Jacobian check. Reflection \(U\mapsto-U\) interchanges \(x,y\) and permits replacing \(x^k\) with \((x^k+y^k)/2\) in the binomial expansion, where \(k=2j+1-2Q\), \(j=0,\ldots,L\). The \(1/2\) cancels the leading factor 2 in the last integral. Let
\[
\mathcal P_e(X)=\frac{x^{2e+1}+y^{2e+1}}{x+y},\qquad X=(x-y)^2.
\]
This depends polynomially on \(X,c_0\); \(\mathcal P_0=1,\mathcal P_1=X+c_0\), and
\[
\mathcal P_{e+1}=(X+2c_0)\mathcal P_e-c_0^2\mathcal P_{e-1}.
\]
All its coefficients are positive on \(0\le i\le e\) for \(c_0>0\): the difference \(D_e=\mathcal P_e-c_0\mathcal P_{e-1}\) has nonnegative coefficients starting with \(D_1=X\), and satisfies \(D_{e+1}=X\mathcal P_e+c_0D_e\). For negative \(k\), multiply \(\mathcal P_{(|k|-1)/2}\) by \(c_0^k\) since \(x^k+y^k=c_0^k(x^{|k|}+y^{|k|})\). Thus an exact formula is
\[
I(h)=\alpha^{2Q-1}
\sum_{j=0}^L \binom Lj \beta^{2(L-j)} c_0^{\min(k,0)}
 \sum_{i=0}^{(|k|-1)/2}
 [X^i]\mathcal P_{(|k|-1)/2}(X)\,
 \operatorname B(i+\tfrac12,r-i)\,(h+A^2)^{i-r}.
\]
This follows from \(\int_{\mathbb R} U^{2i}(H+U^2)^{-r-1/2}dU=H^{i-r}\operatorname B(i+\tfrac12,r-i)\). All beta factors here are positive rationals. The upper index \(i\) is at most \(\max(P,Q)-1\), so every denominator power \(l=r-i\) is at least \(S+\min(P,Q)\ge S+1\). This proves coefficientwise positivity on the full range \(S+\min(P,Q)\le l\le r\), including exact pole order \(r\) at the single threshold \(-A^2\). It independently proves there are no additional poles. The extreme threshold coefficient can also be checked by \(D=(At-\beta)^2+(h+A^2)T\): local rescaling about \(t_*=\beta/A\) gives coefficient \(N(t_*)\operatorname B(1/2,r)/(A T(t_*)^r)>0\).

For each obtained term, the last Stieltjes step is the positive quantity
\[
\mathcal K_{S,l}(A,d)=2\int_0^\infty
 \frac{w^{2S}}{(w^2+A^2)^l(w^2+d^2)}\,dw,\qquad h=w^2.
\]
The integrand is even, has no real poles (including \(w=0\)), and decays at least as \(w^{-4}\). Therefore this is \(2\pi i\) times the sum of residues in the upper half plane, at \(w=iA,id\) only. These residues are rational in \(A,d,i\), and the integral is real, giving \(\pi\,\mathbb Q(A,d)\). For \(d=A\) the two roots must be counted as a **single repeated pole**; alternatively use exactly
\[
\mathcal K_{S,l}(A,A)=A^{2S-2l-1}\operatorname B(S+\tfrac12,l-S+\tfrac12).
\]
The limiting residue sum is regular there although a split-residue expression can contain apparent poles in \(A-d\). Equal radial lengths \(\alpha=\beta\) are regular throughout: \(c_0>0\) in the positive formula and the endpoint \(h=0\) remains removable in the rational cut. We do not assert regularity at \(d=0\), where the pins collide and the physical premise changes.

## Generic and coalescent benchmarks, and graph normalization

Direct exact integration gives
\[
\begin{array}{c|c|c}
(P,Q,S)& I(h)& J_{P,Q,S}/\pi\\\hline
(1,1,0)&2A/(h+A^2)&2/[d(A+d)]\\
(1,1,1)&4A/[3(h+A^2)^2]&2/[3(A+d)^2]\\
(2,1,0)&\frac23[\alpha/(h+A^2)+2\beta A^2/(h+A^2)^2]&
 \frac{2}{3d(A+d)}\big[1+\beta/(A+d)\big]
\end{array}
\]
These follow from the displayed antiderivative, positive recurrence or simple residues. At \(x=1,y=2i\), \((\alpha,\beta,d)=(1,2,\sqrt5)\). The simplex values in row order are \(0.53664809251732\), \(0.076392031833864\), \(0.24720980795371\). Independent 2D integrations of the positive Euclidean measure agree to the displayed numerical accuracy.

For clarity about amplitudes: in canonical orientation the graph factor multiplying the simplex moment for odd \(n=a+b+c\) is
\[
\mathcal N_{a,b,c}=
\frac{\epsilon_n(-1)^{c+1}(\bar x-\bar y)n!!\,\Gamma(3/2)^2\pi^{n/2}}
 {2^{3(n+1)/2}\Gamma((a+3)/2)\Gamma((b+3)/2)\Gamma(c/2)},\qquad
\epsilon_n=(-1)^{1+\binom{n+1}{2}} .
\]
For the leading coefficient \([\prod_j\lambda_j]\mathcal A\) this multiplies \(J_{P,Q,S}\) exactly; no other \(\pi\) factors belong to the simplex value. For general Taylor monomials take the finite coefficients of the phase \(\exp(\eta+(px+qy)C_A)\) and integrate its splitting-ratio polynomials with \(dv_j\), as in the [mixed-fan Taylor convention](MIXED_THREE_TERMINAL_FAN_TAYLOR.md), before applying the formula to each \(p^Pq^Qs^S\) term. For all-three-half allocations the numerical part of the displayed prefactor, including \(\pi^{n/2}\) but excluding the pin difference, lies in \(\pi^{(n-1)/2}\mathbb Q\), so each full Taylor coefficient is \(\pi^{(n+1)/2}\) times an element of the field generated by the side lengths and the relevant complex pin-source coefficients.

The three rows correspond to \((a,b,c)=(0,0,1),(0,0,3),(2,0,1)\), whose respective factors are \((\bar x-\bar y)/8,\ -3\pi(\bar x-\bar y)/32,\ -\pi(\bar x-\bar y)/32\). In particular, the first actually oriented coefficient at \(x=1,y=2i\) is \(\pi(1+2i)/[4\sqrt5(3+\sqrt5)]\).

## Exact replay with independent numerical check

This checks the polynomial antiderivative identity symbolically in \(\alpha,\beta,h\), computes exact residues at both unequal and equal radial lengths and at coincident nonreal poles \(d=A\), and compares the general result with direct positive noncollinear simplex quadrature.

```python
import sympy as s
from scipy.integrate import quad
from math import sqrt, pi
t,h,w=s.symbols('t h w')
a,b,d=s.symbols('a b d',positive=True)
A=a+b
def cut(P,Q,S,a,b):
    r=P+Q+S-1
    T=t*(1-t); B=b*b+(a*a-b*b)*t; D=B+h*T
    N=t**(P+S-1)*(1-t)**(Q+S-1)*B**(P+Q-1)
    coef=s.symbols('f:'+str(2*r)); F=sum(coef[i]*t**i for i in range(2*r))
    eq=s.Poly(s.diff(F,t)*D-s.Rational(2*r-1,2)*F*s.diff(D,t)-N,t)
    sol=s.solve(eq.all_coeffs(),coef,simplify=False)
    F=F.subs(sol)
    assert s.cancel(s.diff(F,t)*D-s.Rational(2*r-1,2)*F*s.diff(D,t)-N)==0
    return s.factor(F.subs(t,1)/a**(2*r-1)-F.subs(t,0)/b**(2*r-1))
fixtures=[
 ((1,1,0),2*A/(h+A*A),2/(d*(A+d))),
 ((1,1,1),4*A/(3*(h+A*A)**2),2/(3*(A+d)**2)),
 ((2,1,0),s.Rational(2,3)*(a/(h+A*A)+2*b*A*A/(h+A*A)**2),
    2/(3*d*(A+d))*(1+b/(A+d)))
]
for (P,Q,S), known, jnorm in fixtures:
    I=cut(P,Q,S,a,b)
    assert s.cancel(I-known)==0
    for av,bv,dv in [(1,2,s.sqrt(5)),(1,1,s.sqrt(2)),(1,2,s.Integer(3))]:
        R=s.cancel(w**(2*S)*I.subs({a:av,b:bv,h:w*w})/(w*w+dv*dv))
        poles={s.I*(av+bv),s.I*dv}
        actual=s.simplify(2*s.I*sum(s.residue(R,w,p) for p in poles))
        expected=s.simplify(jnorm.subs({a:av,b:bv,d:dv}))
        assert s.simplify(actual-expected)==0, (P,Q,S,av,bv,dv,actual,expected)
    def outer(sig):
        R=1-sig
        def f(t):
            T=t*(1-t)
            return t**(P-.5)*(1-t)**(Q-.5)/(sig*(4-3*t)+5*R*T)
        return sig**(S-.5)*R**(P+Q-1)*quad(f,0,1,epsabs=2e-11,epsrel=2e-11)[0]
    direct=quad(outer,0,1,epsabs=2e-9,epsrel=2e-9)[0]
    value=float((s.pi*jnorm).subs({a:1,b:2,d:s.sqrt(5)}))
    assert abs(value-direct)<1e-8,(P,Q,S,value,direct)
    print((P,Q,S),s.factor(I),format(value,'.14g'),format(direct,'.14g'))

```
