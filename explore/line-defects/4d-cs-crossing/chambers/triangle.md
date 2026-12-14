# The other triangle in the fourth-order Wilson coefficient

In the $b$ channel of the [smoothed connection](resistance.md),
graph 1 gives
$$
 \boxed{J_1(P_b)=\frac{10\pi^2-129+72\zeta(3)}{276480\pi^2}.}
$$
Here $\zeta(3)=\sum_{n\ge1}n^{-3}$. In particular, including
the [bridge](bridge.md) and the chain, the remaining equation is
$$
 b=\frac1{5760}+\frac{431}{829440\pi^2}
     +\frac{10\pi^2-93+48\zeta(3)}{276480\pi^2}
     +J_3(P_b)+J_5(P_b).
$$
The [second channel](triangle_scalar.md) on graph 1 also has
a closed value. Its [independent integration](../../../../notes/reviews/2026-12-13-wilson-scalar.md)
uses the same signed input and a separate Fourier summation.

## The pair of spokes at vertex 2

Use local letters $a,b,c,d,e,f,g,h$ for the resistances on edges
$02,03,12,14,25,34,35,45$ in that order. Fix $g=1$ as projective
section, keeping $g$ in the homogeneous formulas. Put
$$
 p=\frac{ac}{a+c},\qquad s=a-p,\qquad z=e+p,\qquad X=f+g+h .
$$
With the [cycle determinants](resistance.md#cycle-variables), define
$$
 H_0=(b+z)X+g(f+h),\qquad T=bzX+bh(f+g)+zf(g+h)+fgh .
$$
Then
$$
 H=H_0+sX,\quad Y=(a+c)(T+dH_0),\qquad
 P_b=384 c(a+c)(P_0+dP_1).
$$
The polynomials $P_0,P_1$ depend only on $b,z,f,g,h$. Equivalently
they are the constant and linear coefficients in $d$ of the
integer numerator at $a=0,c=1,e=z$, divided by 384.
The [integer replay](triangle.py) verifies the factorizations
and all polynomial substitutions below.

Here $a=p+s$, $c=p(p+s)/s$. The absolute Jacobian for these two variables
is $(1+p/s)^2$. After taking out $(a+c)^{7/2}$ the weight
$c(a+c)$ with this Jacobian is $p/((s+p)^2\sqrt s)$.
Integrating $p$ from zero to $z$ leaves
$\{\log(1+z/s)-z/(s+z)\}/\sqrt s$.
For $0<r=zX/H_0<1$ write
$$
 \theta=\arccos\sqrt r,\quad L=\frac{\theta}{\sqrt{r(1-r)}},
 \quad M=\frac{\pi^2}4-\theta^2,\qquad J=M-rL .
$$
Then
$$
 \int_0^\infty\!\frac{\log(1+z/s)-z/(s+z)}{\sqrt{s(H_0+sX)}}\,ds
                 =\frac2{\sqrt X}J .
$$
Indeed put $s=H_0\sinh^2 w/X$. The logarithmic integral in
$dw$ vanishes at $r=0$ and is the integral from zero to $r$ of
$\int_0^\infty dw/(r+\sinh^2 w)=L$, by nonnegative interchange
and the substitution $\tanh w$. Its primitive is $M$. The
subtracted integral is $rL$.

Integrating $d$ gives
$$
 \int_0^\infty\frac{P_0+dP_1}{(T+dH_0)^{7/2}}\,dd
      =\frac{2(3H_0P_0+2TP_1)}{15T^{5/2}H_0^2}.
$$
Thus $J_1(P_b)$ equals $384\cdot4/(2359296\cdot15\pi^3)$
times the integral of
$J(3H_0P_0+2TP_1)/(X^{3/2}T^{5/2}H_0^2)$ in $z,b,f,h$.

## Four variables on a cube

At $g=1$ put
$$
 u=1/f,\quad v=1/h,\qquad z=h(fx-1)/X,\quad b=f(hy-1)/X .
$$
Thus $0<u<x$, $0<v<y$, and the Jacobian is $(fh)^4/X^2$.
Write $D=xy+x+y$. Then
$T=f^2h^2D/X,\ H_0=fh(x+y),\ r=(x-u)/(x+y)$, and
$$
 \frac{3H_0P_0+2TP_1}{X(fh)^3}
          =\frac{u\,E}{(u+v+uv)^2},
 \qquad
 \begin{aligned}
 E={}&-u^2(10D+6y^2)\\
     &+u(15x^2y+15x^2+3xy^2+3xy-12y^2)\\
     &+12x^2y^2+21xy(x+y).
 \end{aligned}
$$
Integrating $v$ leaves $y E/(u+y+uy)$. The remaining integral
before the common multiplier has density
$$
 \frac{J\,y E}{(u+y+uy)(x+y)^2D^{5/2}}\;dx\,dy\,du .
$$
Set $x=\ell n,\ y=(1-\ell)n,\ u=(\ell-r)n$ with Jacobian $n^2$,
then
$$
 k=\frac{n\ell(1-\ell)}{1+n\ell(1-\ell)},\qquad
 t=\frac{r(1-\ell)}{\ell(1-r)},\qquad W=r+(1-r)t .
$$
The variables $r,k,t$ vary independently in $(0,1)$.
The inverse uses $\ell=r/W$ and the Jacobian for $n,\ell$
at fixed $r$ is $r(1-r)/(W^2\ell(1-\ell)(1-k)^2)$.
In these coordinates the integral is
$$
 \int_0^1 J\sqrt{r(1-r)}\,dr\int_0^1\frac{dt}{\sqrt t}
 \int_0^1\sqrt k\,dk
 \left\{\frac{A+B t+C t^2/W+F t^2/W^2}{1-kt}
                                  +6+\frac3W\right\},              \tag{1}
$$
where
$$
 A=\frac{2(2r+1)}r,\qquad B=A/r,\qquad
 C=-(1-r)B,\qquad F=-4(1-r)/r .
$$
The polynomial identity for (1) follows by clearing the positive
denominators. Retain each fixed $r$ until the inner integrations
are finished. This avoids separating divergent pieces at $r=0$.

## Two elementary moments and a Fourier integral

Put $t=w^2$. The first inner moment in (1) is
$$
 \int_0^1\frac{\sqrt k\,dk}{1-w^2 k}
            =2\frac{\operatorname{atanh} w-w}{w^3}.
$$
Write $Z=\operatorname{atanh}w-w$ and now $W=r+(1-r)w^2$.
The four respective integrals in $dw$ on $(0,1)$ against
$Z/w^3$ of $1,w^2,w^4/W,w^4/W^2$ are
$$
 \frac12,\quad \frac{\pi^2}8-1,\quad
 \frac{\theta^2/2-1+rL}{1-r},\quad
 \frac L2-\frac{L-r(1+L)/(2r)}{1-r}.
$$
The first two follow by the series of $\operatorname{atanh}$
and the sum over inverse odd squares. For the last two use
$\int_0^1 dw/W=L$ and $\int_0^1dw/W^2=(1+L)/(2r)$.
Integration by parts gives
$$
 \int_0^1\frac{w\operatorname{atanh} w}{W}\,dw
 =-\frac1{2(1-r)}\int_0^1\frac{\log W}{1-w^2}\,dw
 =\frac{\theta^2}{2(1-r)}.
$$
The middle integral has derivative $L$ in $r$ and value zero
at one. For denominator $W^2$ use the primitive
$(1-1/W)/(2(1-r))$ vanishing at one to obtain $L/2$.
All logarithmic endpoint products here vanish. Combining terms,
the two inner integrals in (1) give
$$
 4\left(\frac{(2r+1)J}{r^2}+\frac{(r-1)L}{r}+4-\frac1r\right).
$$

Finally put $p_*=\pi/2$ and use $\theta$ as the variable,
so $M=p_*^2-\theta^2$, $J=M-\theta\cot\theta$.
After dividing (1) by eight the integrand is
$$
 (2r+1)J^2\tan^2\theta
   -J\theta(1-r)\tan\theta + J(1-r)(4r-1).
$$
Integrate the term $M^2\sec^2\theta$ by parts, with zero
boundary. The remaining expression under the integral is
$$
 \begin{aligned}
 &\theta M\tan\theta+\frac52\theta^2
 +(-M^2+M/2+\theta^2/2)\cos 2\theta-\tfrac12 M\cos 4\theta\\
 &\hspace{25mm}-\tfrac12(3\theta M+\theta)\sin 2\theta
                    -\tfrac12\theta\sin 4\theta .
 \end{aligned}
$$
The five terms after the tangent integrate to
$p_*(40p_*^2-129)/48$ by polynomial integration by parts.
For the first term, integrate by parts once more to obtain
$$
 \int_0^{p_*}(p_*^2-3\theta^2)\log\cos\theta\,d\theta
            =\frac{3p_*}2\zeta(3).
$$
Indeed the constant term integrates to zero, and the coefficient
of $\cos(2j\theta)$ in $\log(2\cos\theta)$ is $(-1)^{j+1}/j$.
The corresponding $\theta^2$ moment is $p_*(-1)^j/(2j^2)$.
For a direct justification insert a factor $\rho^j$ with
$1/2<\rho<1$ and sum the real logarithm of the modulus of
$1+\rho e^{2i\theta}$. Its modulus lies between
$\sqrt2\cos\theta$ and two, so dominated convergence applies.
Restoring the factor eight and the common multiplier gives
the displayed coefficient.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B triangle.py | cmp - triangle.json
~~~
