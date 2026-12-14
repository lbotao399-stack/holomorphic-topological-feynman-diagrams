# The remaining triangle coefficient of the Wilson connection

With the signed projective normalization of [graph 1](resistance.md),
$$
 \boxed{J_1(P_d)=\frac{87-22\pi^2-384\zeta(3)}{552960\pi^2}.}
$$
Here $\zeta(3)=\sum_{n\ge1}1/n^3$. Together with the
[other channel](triangle.md) this completes graph 1. The proof
uses a triangle to star substitution and the reflection of an angle
in the midpoint of a variable interval. The resulting two angular
integrals disappear after one integration by parts.

## A triangle with translated ends

Use the resistance order and $X,H_0,T,z,r,\theta,M,J$ of the
[pair of spokes](triangle.md#the-pair-of-spokes-at-vertex-2).
This time the integer numerator is
$$
 P_d=-768c(a+c)(P_0+dP_1).
$$
The polynomials $P_0,P_1$ are the coefficients of $1,d$ on setting
$a=0,c=1,e=z$ in $-P_d/768$. The [exact replay](triangle_scalar.py)
starts with all four signed contributions and verifies this identity.
The very same integrations on the two spokes and $d$ now give
$$
 -11520\pi^3J_1(P_d)=
 \int_{\rm pr}\frac{J F}{X^{3/2}T^{5/2}H_0^2},
 \qquad F=3H_0P_0+2TP_1,
$$
with variables $z,b,f,g,h$ and $g=1$. The original absolute
convergence follows from the face tests in the resistance calculation.

Write $A=fg/X,B=gh/X,C=hf/X$ and $R=AB+AC+BC$.
Then $(f,g,h)=(R/B,R/C,R/A)$ with absolute Jacobian
$R^3/(ABC)^2$. Write $p=z+B,q=b+A$. Direct multiplication gives
$$
 H_0=X(p+q),\qquad T=X(pq+C(p+q)),\qquad r=\frac{p-B}{p+q}.
$$
The full measure is homogeneous with radial factor $d\lambda/\lambda$.
Thus fix $p+q=1$ instead, using the ordinary measure in $p,A,B,C$,
and set
$$
 G=\frac{F R^3}{X^6(ABC)^2}.
$$
The inequalities are $0<A<q,0<B<p,C>0$. Use $0<a,x,r<1,Z>0$
with $a$ now the fraction $A/q$, and set
$$
 U=1+Zx,\qquad q=\frac{1-r}{U},\qquad
 A=qa,\quad B=qZx,\quad C=qZ(1-x)/U.
$$
Indeed $U=(1-r)/q$ and $Z=(B+UC)/q$ recover the inverse. At fixed
$r$ the Jacobian from $x,Z$ to $p,C$ is $q^2 Z/U^2$, with an extra
$q$ from $A$. Since $pq+C=q(r+Z)/U$, the desired expression becomes
$$
 \int_0^1\!\sqrt{1-r}\,J\,dr\int_0^\infty
 \frac{dZ}{(r+Z)^{5/2}}\int_0^1\!dx\int_0^1\!da\; ZG.         \tag{1}
$$

## Two fractions on the unit interval

Put $V=1+Zx^2,L=Zx(1-x)$. The numerator $N(a)=(aV+L)ZG$ has degree
two in $a$. By dividing at $-L/V$, the $a$ integral is
$$
 M_0+D\ell,\quad D=N(-L/V)/V,\qquad \ell=\log(U/L),
 \qquad M_0=\frac{N'(0)+N''(0)(1/2-L/V)/2}{V}.
$$
Here and below, identities of rational functions can be checked by
clearing denominators. Put
$$
 \begin{aligned}
 A_0&=4r^2+2r+9,& B_0&=10r+5,& C_0&=3r(5r+1)/2,& D_0&=12r-3,\\
 \delta&=\frac{3(2r^2 Z+3r^2+5rZ^2+6rZ-r-Z)}{2(1+Z)},
 &\gamma&=\tfrac32(2r^2+5rZ+r+2).
 \end{aligned}
$$
For the two rational primitives use
$$
 \begin{aligned}
 2V^2 P={}&-6r^2-15rZ+3r+6+(9r^2+24rZ-3r)x\\
 &+(-4r^2-10rZ-2r-5Z+9)Zx^2
 +(7r^2+16rZ-r+8Z)Zx^3,\\
 2V Q={}&(1-r)(3+(2r+5Z)x).
 \end{aligned}
$$
Now $W=P-P(0)-\delta x$ vanishes at both endpoints. With primes in $x$,
$$
 \begin{aligned}
 D&=P'+3(1-r)Z/U+
 \{(A_0+B_0 Z-6(1-r))Zx+C_0+D_0 Z\}/V,\\
 M_0-W\ell'&=Q'-\delta+(\gamma-\delta(1+Z)/Z)Z/U .
 \end{aligned}
$$
Integrate $W'\ell$ by parts. Use $\int_0^1\ell\,dx=
(1+Z)\log(1+Z)/Z+1-\log Z$. The surviving logarithmic integrals are
$$
 f_1=\sqrt Z \int_0^1\ell\,dx/V,\qquad
 g_1= \int_0^1 \ell Zx\,dx/V=\tfrac12\int_0^1\ell Z\,dx/U .
$$
For the last equality let $\tau=\arctan\sqrt Z$ and
$\phi=\arctan(x\sqrt Z)$. Then
$\ell=-\log\tan\phi-\log\tan(\tau-\phi)$,
$Zx\,dx/V=\tan\phi\,d\phi$ and
$Z\,dx/U=(\tan\phi+\tan(\tau-\phi))\,d\phi$.
The double unit integral in (1) is therefore
$$
 \frac{(1-r)(r+Z)}{1+Z}+\gamma\log(1+Z)-\delta\log Z
    +(A_0+B_0Z)g_1+\frac{C_0+D_0 Z}{\sqrt Z}f_1 .              \tag{2}
$$
We need just the derivatives
$$
 2g_1'=\frac{\log(1+Z)}Z-\frac{\log Z}{1+Z},\qquad
 2f_1'=-\frac{\log Z}{\sqrt Z(1+Z)} .
$$
The second follows from $f_1=-2\int_0^\tau\log\tan\phi\,d\phi$.
For the first, integrate $2g_1$ using the last representation in $x$.
The terms $-\log x,-\log(1-x)$ give respectively
$\int_0^Z\log(1+s)\,ds/s$ and
$-\int_0^{Z/(1+Z)}\log(1-s)\,ds/s$ by integration by parts.
The other terms give $\log^2(1+Z)/2-\log Z\log(1+Z)$.
Differentiation gives the claim.

## Removing the two angles

Write $H_1=r+Z$. For the last two terms of (2), including the
factor $H_1^{-5/2}$ in (1), take the following primitives of
the coefficients of $g_1,f_1$ in that order,
$$
 -\frac{2((A_0-rB_0)/3+B_0 H_1)}{H_1^{3/2}},
 \qquad
 \frac{2\sqrt Z(C_0 H_1+(D_0 r-C_0)Z/3)}{r^2 H_1^{3/2}} .
$$
Integrate by parts at fixed $0<r<1$. Both functions vanish
at zero and infinity, as follows for $f_1$ by reflection about
$\pi/4$ and for $g_1$ at infinity by changing $Z$ to $1/Z$ in
its derivative. More explicitly $g_1(Z)=g_1(1/Z)$, since their
derivatives agree and they agree at one. Now put
$w=\sqrt{H_1},u=\sqrt r=\cos\theta,v=\sqrt{1-r}=\sin\theta$.
The integral in $dw$ from $u$ to infinity has integrand
$$
 \begin{aligned}
 &\frac2{w^2}-\frac2{w^2+v^2}\\
 &+\left(\frac{9r^2}{w^4}-\frac{19r}{w^2}
        -\frac{8(2r-1)}{w^2+v^2}\right)\log(w^2-u^2)\\
 &+\left(\frac{3v^2(3r+2)}{w^4}
       +\frac{19r^2+2r-6}{rw^2}+\frac{2(8r^2+4r+3)}{r(w^2-u^2)}\right)
        \log(w^2+v^2).
 \end{aligned}
$$
Let $l=\log(2u)$ and $K=2\int_0^\theta \log(2\cos t)\,dt$.
The logarithmic integrals used here are

| Weight | $\log(w^2-u^2)$ | $\log(w^2+v^2)$ |
|---|---|---|
| $w^{-2}$ | $2l/u$ | $2\theta/v$ |
| $w^{-4}$ | $2(l-1)/(3u^3)$ | $2(1/u-\theta/v)/(3v^2)$ |
| $(w^2+v^2)^{-1}$ | $K/v$ | unused |
| $(w^2-u^2)^{-1}$ | unused | $M/u$ |

For the first two rows use $u/w$ in the first column and
integrate by parts in the second. For the third row use $w=v\cot t$.
The numerator after multiplying by $v$ becomes
$\int_0^{2\theta}\log\sin t\,dt-2\int_0^\theta\log\sin t\,dt$,
with derivative $2l$ and zero initial value. For the last row
keep $u$ fixed, replace $v$ by $s$ and subtract $\log(u^2+s^2)$
in the numerator. At $s=0$ the geometric series gives
$2\sum_{j\ge0}(2j+1)^{-2}/u=\pi^2/(4u)$. The derivative in $s$
is $-2\arctan(s/u)/(u^2+s^2)$ by cancellation of $w^2-u^2$.
At $s=v$ this proves the entry.

## Fourier evaluation

Let $p_*=\pi/2$. After collecting the table and using $dr=-2uv\,d\theta$,
**half** of (1) equals the integral from zero to $p_*$ of
$$
 (M-\theta u/v)
 \left\{v^2\left(6-32rl+2(16r-1-6/r)\theta u/v
              +2(8r+4+3/r)M\right)-8(2r-1)uv K\right\},       \tag{3}
$$
where $M=p_*^2-\theta^2$. Subtract the total derivative of
$$
 6M^2\tan\theta+
 K\left[(M/2+3/16)\cos4\theta+\theta^2+\cos2\theta
        +2\theta\sin2\theta+\tfrac34\theta\sin4\theta\right].
$$
The boundary values vanish since $K(0)=K(p_*)=0$ and $M(p_*)=0$.
This removes $K$ entirely. The remaining $6\theta M\tan\theta$
integrates to $9p_*\zeta(3)$ by the
[log-cosine moment](triangle.md#two-elementary-moments-and-a-fourier-integral).
The rest is the sum
$$
 \begin{aligned}
 &6Mv^2-6\theta uv+(16r+8)v^2 M^2-6M^2
       +(16r-10)uv M\theta-2(16r^2-r-6)\theta^2,\\
 &l\left[-4p_*^2+2\theta^2-2\cos2\theta+4\theta\sin2\theta+
 (3M-3/8)\cos4\theta+\tfrac52\theta\sin4\theta\right].
 \end{aligned}
$$
The first line integrates by parts to $7p_*^3/3-11p_*/4$.
For the second line the required integrals against $l\,d\theta$,
divided by $p_*$, are

| $n$ | $\cos(2n\theta)$ | $\theta\sin(2n\theta)$ | $\theta^2\cos(2n\theta)$ |
|---:|---:|---:|---:|
| 0 | 0 | 0 | $-\zeta(3)/2$ |
| 1 | $1/2$ | 0 | $1/4+p_*^2/6$ |
| 2 | $-1/4$ | $1/4$ | $-13/32-p_*^2/12$ |

Indeed for nonintegral $s$ the cosine transform of $l$ is
$$
 \int_0^{p_*} l\cos(2s\theta)\,d\theta
 =\frac{\sin\pi s}{4s}\sum_{j=1}^\infty
    \left(\frac1{j-s}+\frac1{j+s}-\frac2j\right).
$$
Integrate the Abel-damped cosine series of $l$ as in the other
channel. The series on the right converges locally uniformly
away from its poles, including the first two derivatives.
At a positive integer $n$ remove the term $-1/(s-n)$.
The value of the regular part is minus the sum of the harmonic
numbers of orders $n-1,n$ by shifting the denominators. Its
derivative is the sum of the corresponding inverse-square sums.
This gives the table by differentiation through the removable
singularities. The second line consequently integrates to
$-p_*\zeta(3)-p_*^3/2+15p_*/16$.
Doubling the three contributions yields
$$
  -11520\pi^3 J_1(P_d)=16p_*\zeta(3)+11p_*^3/3-29p_*/8.
$$

The [receipt](triangle_scalar.json) lists the coefficients of
$1,\zeta(3),\pi^2$ in $\pi^2 J_1(P_d)$.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B triangle_scalar.py | cmp - triangle_scalar.json
~~~
