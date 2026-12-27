# A generating function for the symmetric M2 line

Use the [symmetric length-one projection](comparison.md#which-algebra). For the determinant $z=[p,q]$ write $B_n$ for the coefficient of $\sigma_2^n\sigma_3^2 z^{2n+7}T(p+q)$ in $[T(p),T(q)]$, as in the [endpoint calculation](endpoint.md). Take $B_n=0$ for $n<0$. For a series variable $t$ put
$$
 H(t)=\frac{\operatorname{arctanh}\sqrt t}{\sqrt t}
 =\sum_{\substack{l\ge0\\\mathrm{odd\ reciprocals}}}\frac{t^l}{2l+1}.
$$
Then
$$
 \boxed{\begin{aligned}
 &(1-t)\sum_{\substack{k\ge3\\\mathrm{area\ orders}}}
 4^k(2k+1)!\,B_{k-3}t^k\\
 &\qquad=\frac{t^2}{9(1-t)^2}-\frac{t}{2(1-t)}
 +\frac{1+t}{2}H(t)^2-H(t)+\frac12 .
 \end{aligned}}                                                \tag{1}
$$
In particular $B_n>0$ at every $n\ge0$. The coefficient of $t^k$ on the right for $k\ge1$ is
$$
 \frac{k-1}{9}-\frac12+\frac{h_k}{2k}
 +\frac{h_k-1}{2(k+1)},\qquad
 h_k=\sum_{\substack{1\le l\le k\\\mathrm{odd\ denominators}}}\frac1{2l-1}.
                                                               \tag{2}
$$
It vanishes at $1,2$, gives $2/45,58/525,892/4725$ at $3,4,5$, and is positive for $k\ge6$. Since $h_k\le 1+\log k$, summation gives
$$
 \lim_{k\to\infty}\frac{4^k(2k+1)!B_{k-3}}{k^2}=\frac1{18}.
$$
This derivation uses only the line relations. The [ordered Wilson calculation](large-degree.md) gives the same limit from the heat kernel.

## Two triangles from Jacobi

Use the [triangle formula](comparison.md#exact-first-nonlinear-term) for the quadratic coefficient $Q(p,q)$ at power one in $\sigma_3$. At power two in $\sigma_3$ the length-one part of Jacobi has the linearized Moyal Jacobiator and the cyclic length-one part of $[Q(p,q),T(r)]$ at power one. At zero power adjoint action preserves symmetric length. Thus higher symmetric words cannot return to length one here. When one factor of a symmetric pair produces a second triangle with outputs $X,Y$ and spectator $Z$, the length-one contribution is
$$
 \frac{[X,[Y,Z]]+[Y,[X,Z]]}{12},
$$
using the Moyal multiplier in both commutators.

Take the three areas $([r,p],[p,q],[q,r])=(\tau,1,2\tau)$ and extract degree three in $\tau$. In the hard triangle the two outputs have momenta $up+vq,(1-u)p+(1-v)q$ for $0<u<v<1$. Their areas against $r$ are $\tau(2v-u),\tau(1-2v+u)$. At inner triangle positions $0<i<j<1$, the soft weight is $i(1-j)$. Integration in $j$ and symmetrization in $i,1-i$ give $i(1-i)/4$. The two nested brackets are equal. This gives the first row below with $h=v-u$.

If the first triangle is soft, the two cyclic contributions have relative weights $1,-8$ from the cubed soft area and the reversed hard order. A hard fraction $i=v$ or $1-v$ is struck. Integrating the soft triangle weight $u(1-v)$ over $0<u<v$ and adding both choices gives $i(1-i)/2$. The next triangle contributes the area $i$. Its positions are $u,1-h$. The two nested brackets now give the remaining two rows.

On the common domain $u,h>0$, $u+h<1$, $0<i<1$, the contribution of each row is its weight divided by $24$ times the four Moyal multipliers evaluated at the listed areas, integrated in $u,h,i$.

| Weight | Four areas |
|---|---|
| $i(1-i)(1-3(u+2h)+3(u+2h)^2)$ | $u,\ 1-u-h,\ hi,\ h(1-i)$ |
| $-7i^2(1-i)$ | $ui,\ hi,\ h(1-i),\ 1-u-h+u(1-i)$ |
| $-7i^2(1-i)$ | $ui,\ hi,\ (1-h)(1-i),\ h(1-i)-(1-u-h)i$ |

At order $k$ put $N=2k-2$. For the four areas in a row write
$$
 \sum_{\substack{\epsilon_1=1,\ \epsilon_2,\epsilon_3,\epsilon_4=\pm1\\\mathrm{signs}}}
 \left(\prod_{l=1}^4\epsilon_l\right)
 \left(\sum_{\substack{1\le l\le4\\\mathrm{areas}}}\epsilon_l A_l\right)^N .
$$
Let $A_N$ integrate this expression with the first weight. Let $D_N$ add the integrals for the last two rows after removing $-7$. Expanding the four hyperbolic sines gives $1/(8\cdot4^{k-3}N!)$. The linearized Jacobiator at cubic soft degree acts by the second derivative minus $\sigma_2/4$ on the correction to the multiplier. Moving the two triangles to the other side and multiplying by $4^k(2k-1)!$ gives
$$
 4^k(2k+1)!B_{k-3}-4^{k-1}(2k-1)!B_{k-4}
 =\frac{2k-1}{3}(7D_{2k-2}-A_{2k-2}).                    \tag{3}
$$

## Evaluation

Put $X=(1-t)^{-1}$. The two elementary simplex integrals give
$$
\begin{aligned}
 \sum_{\substack{m\ge0\\\mathrm{even\ moments}}}\frac{(2m+4)!}{(2m)!}A_{2m} t^m
 &=48X^5-92X^4+26X^3+(8X^3+10X^2)H(t),\\
 \sum_{\substack{m\ge0\\\mathrm{even\ moments}}}\frac{(2m+2)!}{(2m)!}D_{2m} t^m
 &=\frac{X^3}3-\frac{11X^2}{12}-\frac{5X}{8}
 +XH(t)+\frac{5(H(t)-1)}{8t}.
\end{aligned}                                                 \tag{4}
$$
Indeed for fixed $i$ write the signed area as a linear form in $u,1-u-h,h$ with coefficients $a,b,c$. A monomial of respective powers $p,q,r$ from the weight gives the even part in $y=\sqrt t$ of
$$
 \frac{p!q!r!}{(1-ay)^{p+1}(1-by)^{q+1}(1-cy)^{r+1}}
$$
after multiplying the moment by $(2m+2+p+q+r)!/(2m)!$. Homogenize the first row to degree two in the simplex variables. Substituting $w=2i-1$, the three pole averages of $(1\pm wy)^{-l}$ on $[-1,1]$ for $l=1,2,3$ are $H,X,X^2$. This gives (4). Extracting $t^{k-1}$ and using (3) gives (2). To sum it, differentiate $\operatorname{arctanh}^2 y$ and $\operatorname{arctanh}^2 y-2y\operatorname{arctanh} y+y^2$ for the two odd-reciprocal terms, respectively. Both have zero constant term. This proves (1).

The [symbolic replay](line_moments.py) checks (4), the coefficient identity, and direct triangle moments through selected degrees up to $k=30$. All seven available coefficients agree with [both ordered commutator recursions](line_six.md). See the [log](line_moments.log).

~~~sh
python3 -IB line_moments.py | cmp - line_moments.log
~~~
