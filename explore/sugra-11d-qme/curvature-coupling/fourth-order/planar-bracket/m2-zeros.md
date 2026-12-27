# Which M5 the pair of M2 branes ends on

Take the right collision coefficient $C_0$ of [two parallel M2 endpoints](m2-endpoint.md), with $h=\epsilon_1$, $t=hpq/2$, $g=-\epsilon_2/h$ and $0<g<1$. Permuting the two transverse planes takes $S_{0,0,1}$ to $S_{0,1,0}$ and exchanges $g$ with $1-g$. This leaves both the [rank-one bulk multiplier](triality.md) and the two-body Calogero potential unchanged. It changes the endpoint exponent.

Besides the zero at the origin there is one positive real zero $t_*$, one zero $t_n$ in each strip
$$
 0<\operatorname{Re}t_n<t_*,\qquad n\pi<\operatorname{Im}t_n<(n+1/2)\pi
 \qquad(n\ge1),
$$
and their complex conjugates. These zeros are all simple. They satisfy
$$
 \boxed{\begin{aligned}
 \frac1{t_*}+2\sum_{\substack{n\ge1\\\mathrm{upper\ zeros}}}
           \operatorname{Re}\frac1{t_n}&=g,\\
 \frac1{t_*^2}+2\sum_{\substack{n\ge1\\\mathrm{upper\ zeros}}}
           \operatorname{Re}\frac1{t_n^2}&=g^2-\frac13 .
 \end{aligned}}                                                   \tag{1}
$$
In particular the two first sums for the two choices of M5 add to one. They identify the orientation unless $\epsilon_2=\epsilon_3$. The real zero goes to infinity faster than every inverse power of $g$ at the free end,
$$
 \boxed{\displaystyle\lim_{g\downarrow0} 2^{-1/g}t_*=\frac{e^{-\gamma}}2,}      \tag{2}
$$
where $\gamma$ is Euler's constant. These are zeros of one matrix element. At each of them the nonzero value of [the four-coefficient test](m2-endpoint.md) measures the interaction of the branes.

## Counting the zeros

Write $H_0(t)$ for the even series in (1) of the endpoint calculation and
$$
 D_g(t)=\frac{H_0(t)-\cosh t}{\sinh t}.
$$
Equation (6) there writes $D_g$ as a positive integral of
$(\cosh t-\cosh(vt))/\sinh t$ on $0<v<1$ with density
$$
 \frac{-2\sqrt\pi}{\Gamma(g+1/2)\Gamma(-g)}
             v^{2g}(1-v^2)^{-1-g}.
$$
This density is strictly increasing. The collision zero condition away from $i\pi\mathbb Z$ is $D_g=1$. The [half-plane calculation](m2-endpoint.md#half-plane-of-the-collision-zeros) already gives $\operatorname{Re}t>0$ and the simple positive solution $t_*$. For $t=x+iy$ with $x>0$ one has
$$
                   \operatorname{Re}D_g(x+iy)\ge D_g(x).
$$
Indeed put $a=\tanh((1+v)t/2)$ and $b=\tanh((1-v)t/2)$. The kernel is $2ab/(a+b)$. Its real part is at least $2\operatorname{Re}a\operatorname{Re}b/(\operatorname{Re}a+\operatorname{Re}b)$ by the squared modulus of $(\operatorname{Re}a)b-(\operatorname{Re}b)a$. Use $\operatorname{Re}\tanh z\ge\tanh(\operatorname{Re}z)$ in the right half-plane. The latter inequality is strict for almost every $v$ if $y\ne0$. Thus every nonreal zero has $x<t_*$.

On $y=n\pi>0$ the imaginary part of the kernel is
$$
 \frac{\sinh(vx)}{\sinh x}\sin((1-v)y).
$$
On $y=(n+1/2)\pi>0$ it is $\cosh(vx)\sin((1-v)y)/\cosh x$. Both integrals are strictly positive. After replacing $v$ by $1-v$ the weight is strictly decreasing, and each negative half-wave is dominated by the preceding positive half-wave. The sine cancels the nonintegrable singularity at the initial endpoint. This excludes zeros on every horizontal boundary.

To count in each open half-strip vary $g$ towards one. At one,
$$
 H_0(t)=\cosh t+t\sinh t,\qquad
 h^2C_0(t)/4=e^{-t}(1-t)\sinh t.
$$
The positive real root tends to one by the simple-root theorem and uniqueness. For $n\ge1$ the root at $i\pi n$ moves to
$$
 i\pi n+\frac{c_n}{1-i\pi n}(1-g)\pmod{(1-g)^2},\qquad
 c_n=-\lim_{g\uparrow1}\frac{h^2 C_0(i\pi n)}{4(1-g)}>0
$$
by the simple zero of $1/\Gamma(-g)$ and the strictly positive integral in (4) of the endpoint calculation. Thus for $g$ close to one it lies in the half-strip directly above $i\pi n$. There are no additional zeros in either adjacent half-strip, by compact convergence on bounded rectangles and simplicity of the limiting zeros. The origin is simple for every $g$, and the positive root always remains simple and real. On a closed subinterval of $0<g<1$ the continuous $t_*$ is bounded. No zero can enter from infinity, cross any other boundary or merge with those two real roots. The argument principle gives the stated counts with multiplicity, separately for each strip.

## Reciprocal sums

The entire function
$$
 K(t)=\frac{e^t-H_0(t)}{t}=1-gt+\frac{t^2}{6}\pmod{t^3}
$$
has exponential type by its factorial series. By the strip bounds, the products grouped in conjugate pairs converge locally uniformly, since $\operatorname{Re}(1/t_n)$ and $1/|t_n|^2$ are bounded by $(1+t_*)/(\pi n)^2$. Hadamard factorization gives
$$
 K(t)=e^{ct}(1-t/t_*)\prod_{\substack{n\ge1\\\mathrm{upper\ zeros}}}
           (1-t/t_n)(1-t/\overline{t_n})
$$
with $c$ real. For $x>2t_*$ the absolute logarithm of the ratio of the $n$th paired factor at $x$ to that at $-x$ is at most
$$
 \frac{4xt_*}{(x-t_*)^2+\pi^2 n^2}.
$$
Their sum is bounded as $x$ tends to infinity, by the integral over the positive half-line. On the other hand $K(x)/K(-x)=(1-D_g(x))/(1+D_g(x))$ tends to $-1$. Hence $c=0$. The first two coefficients of $\log K$ give (1).

## The large real zero

For real $x>0$ write $r=1-v$. The kernel of $D_g(x)$ is
$$
 (1-e^{-rx})\,\frac{1-e^{-(2-r)x}}{1-e^{-2x}}.
$$
The density in $r$ is $b_g r^{-1-g}f_g(r)$ with
$$
 b_g=\frac{-2^{-g}\sqrt\pi}{\Gamma(g+1/2)\Gamma(-g)},\qquad
 f_g(r)=(1-r)^{2g}(1-r/2)^{-1-g}.
$$
For $0<g\le1/2$, $b_g$ is bounded by a constant times $g$, and $|f_g(r)-1|\le C r$ uniformly on $0<r<1$. For the latter use a bounded derivative on $[0,1/2]$ and boundedness on the remaining interval. Extend the power density to $r>1$ by taking $f_g=0$ there. Then
$$
 b_g\int_0^\infty r^{-1-g}(f_g(r)-1)\,dr=-1 .
$$
Indeed the integral is $\int_0^1 r^{-1-g}(f_g-1)\,dr-1/g$. This is the continuation of the unsubtracted integral on $[0,1]$ from $-1/2<g<0$, where multiplication by $b_g$ gives minus the beta probability mass.

For $x\ge1$ the pure power integral of $1-e^{-rx}$ is $-\Gamma(-g)x^g$. The missing exponential in the subtracted integral costs at most $C g x^{g-1}$ by the linear bound. The kernel's second factor differs from one by at most $C e^{-x}$. Consequently
$$
 \left|D_g(x)+1-
       \frac{2^{-g}\sqrt\pi}{\Gamma(g+1/2)}x^g\right|
      \le C\left(g x^{g-1}+e^{-x}x^g\right).
$$
To evaluate this inequality at $t_*$ first use $D_g(x)\le b_g\int_0^1 r^{-1-g} f_g(r)(1-e^{-rx})\,dr$, since the second factor is at most one. The preceding estimate without the exponential error applies to this upper bound. The root escapes every compact set since $D_g(x)$ tends to zero at fixed $x$. Thus $\liminf_{g\downarrow0}t_*^g\ge2$, and both errors at the root divided by $g$ tend to zero. Taking logs gives
$$
 \lim_{g\downarrow0}\left(\log t_*-\frac{\log2}{g}\right)
 =\log2+\frac{\Gamma'(1/2)}{\Gamma(1/2)}
 =-\gamma-\log2,
$$
by the gamma duplication formula. This proves (2).

## Large harmonics and the transition at the real zero

The fixed-coupling large-$n$ displacement and the joint small-$g$ limit are
$$
 \begin{aligned}
 \lim_{n\to\infty}(i\pi n)^g
    \left(t_n-i\pi\left(n+\frac{1-g}{2}\right)\right)
       &=\frac{2^g\Gamma(g+1/2)}{\sqrt\pi},\\
 \lim_{\substack{g\downarrow0\\\pi n/t_*\to R}}
 \left(t_n-i\pi n+\frac12\log g\right)
       &=-\frac12\operatorname{Log}(-\log R-i\pi/2)
                     \qquad(0<R<\infty).
 \end{aligned}                                                     \tag{3}
$$
All powers and the complex logarithm here use the principal branch. In particular at $R=1$, $\operatorname{Im}t_n-\pi n$ tends to $\pi/4$. Taking $g\downarrow0$ at fixed $n$ instead gives zero. These two large-harmonic limits use the summed differential action.

For $z=x+i y$ write
$$
 U_g(z)=1+b_g\int_0^1 r^{-1-g}f_g(r)(1-e^{-r z})\,dr,\qquad
 A_g=\frac{2^{-g}\sqrt\pi}{\Gamma(g+1/2)}.
$$
The endpoint integral gives $2H_0(t)=e^t U_g(t)+e^{-t}U_g(-t)$. By the mass subtraction above and the pure power integral continued from positive real part to $iy$,
$$
 U_g(z)=A_g(iy)^g+
 b_g\int_0^\infty r^{-1-g}\big(1-f_g(r)e^{-rx}\big)e^{-iry}\,dr.
$$
For fixed $g$, the integral tends to zero uniformly for $x$ in a bounded interval. Indeed the functions before the oscillating factor vary continuously in the space of integrable functions and range over a compact set. At $t=t_n$ with $y=\operatorname{Im}t_n$, the strip bound and $e^{-t_n}H_0(t_n)=1$ therefore give
$$
 1+e^{-2t_n-i\pi g}=\frac2{A_g(iy)^g}+o(y^{-g}).
$$
Here and below $o(v)$ has ratio to $v$ tending to zero. The strip chooses the branch tending to $i\pi(n+(1-g)/2)$ after subtracting the common $i\pi n$. Expanding the exponential proves the first limit.

For $0<g\le1/2$ and $|y|\ge2$, the absolute error in $U_g(z)-A_g(iy)^g$ is bounded by
$$
 Cg(1+|x|)e^{|x|}|y|^{-1/2}.
$$
On $0<r<1/2$ the factor before $e^{-iry}$ in the integral and its derivative are bounded by $C(1+|x|)e^{|x|}$ times $r^{-g},r^{-1-g}$ respectively. Use the first estimate up to $1/|y|$, then integrate by parts using $r^{-1-g}\le r^{-3/2}$. Above $1/2$, $r^{-1-g}$ decreases to zero and the extended $f_g$ has uniformly bounded variation by its two bounded monotone factors. One more integration by parts gives the bound there.

Take $t=i\pi n-(\log g)/2+z$ with $z$ in a compact set. The estimate at $t,-t$ gives errors $o(g)$ because of (2). The real-root equation gives $A_g t_*^g=2+o(g)$, so $A_g(i\operatorname{Im}t)^g=2(1+g(\log R+i\pi/2))+o(g)$. Thus locally uniformly in $z$,
$$
 \frac{1-e^{-t}H_0(t)}{g}\longrightarrow
           -\log R-i\pi/2-e^{-2z}.
$$
The simple zero of this limit with imaginary part between zero and $\pi/2$ attracts one zero by Rouché's theorem. Uniqueness in the strip identifies $t_n$ and proves (3).
