# Independent evaluation of the fourth-order scalar triangle

The [replay](2026-12-13-wilson-scalar.py) starts at the 153-term
signed numerator from the [tree-current check](2026-12-13-resistance.md)
and reproduces
$$
 \pi^2 J_1(P_d)=\frac{29}{184320}
     -\frac{\zeta(3)}{1440}-\frac{11\pi^2}{276480}.
$$
It imports the four-contribution numerator generator, checks the
coefficient digest, and takes the numerical assertion from the
[scalar calculation](../../explore/line-defects/4d-cs-crossing/chambers/triangle_scalar.md)
only after completing all integrations. Its symbols below have
the same meanings as there.

## Two rational reductions

The signs follow from $P_d=-768c(a+c)(P_0+dP_1)$ and the
two beta moments of $d$, giving $-768\cdot4/(2359296\cdot15)
=-1/11520$ before the remaining integral. Use $p+q=1$ in the
star substitution. At fixed $r=p-B$ one has $z=r,\ b=1-r-B-A$.
The change from $B,C$ to $x,Z$ has Jacobian $q^2Z/U^2$ and
$A=qa$ gives one more factor $q$. The remaining denominator factor
$(pq+C)^{5/2}$ therefore leaves just
$\sqrt{1-r}\,Z/(r+Z)^{5/2}$ as stated.

For the fraction integral we divide the substituted rational
function in $a$ directly. The denominator is affine with endpoint
ratio $U/L$, so the integrated expression has the form
$M_0+D\ell$. In $x$ the replay computes the rational primitive and
the simple-pole remainder of $D$ by Hermite reduction. If the
computed primitive is $P$, form $W=P-P(0)-x(P(1)-P(0))$.
A second Hermite reduction on $M_0-W\ell'$ gives the rational
boundary term. The two reductions recover the claimed coefficients
of the two angular integrals and of the elementary logarithms
without supplying either primitive.

The reflection $\phi\mapsto \tau-\phi$ exchanges the two summands
of $Z\,dx/U$ in angular variables, leaving $\ell$ fixed. It thus
produces the factor two in $2g_1$, and the derivatives of both
angles follow by elementary differentiation. For the $g_1$
coefficient set $w^2=r+Z$ before finding the primitive. For $f_1$
set $y^2=Z/(r+Z)$, giving the polynomial
$2((1-y^2)C_0+ry^2D_0)/r^2$. Both angular functions vanish at
zero and infinity. The replay checks the three rational
coefficients in $w$ after integration by parts.

For the $w^{-2},w^{-4}$ moments of $\log(w^2-u^2)$,
substitution $s=u/w$ reduces them to
$u^{-1-2j}\int_0^1 s^{2j}(2\log u+\log(1-s^2)-2\log s)\,ds$
for $j=0,1$, giving $2l/u,2(l-1)/(3u^3)$. In the other column
the lower boundary logarithm vanishes and the same powers integrate
by parts immediately. The mixed denominator of the first column
gives $K/v$ by $w=v\cot t$ and
$\sin(\theta+t)\sin(\theta-t)=v^2-\sin^2t$. In the second
column subtract the logarithm at $w=u$ while varying $v$.
Its derivative integrates to $-2\arctan(v/u)/(u^2+v^2)$,
so the base value $\pi^2/(4u)$ yields $M/u$.

## Direct cosine sums

Put $p=\pi/2$ here and denote $\log(2\cos\theta)$ by $l$.
In the remaining integral remove the pieces
$6M^2\sec^2\theta-18\theta M\tan\theta$ by parts. Their combined
integral is that of $6(p^2-3\theta^2)l$. For the term
$K(\theta)G(\theta)$ compute a primitive of the full trigonometric
polynomial $G$ frequency by frequency. Its integral against $K$
then becomes minus twice the integral of that primitive against $l$.
This is independent of the integration constant since $\int l=0$.
The boundaries at $p$ vanish by the simple zero of $M$ and $K(p)=0$.

For $n\ge1$ let $H_n^{(d)}=\sum_{j=1}^n j^{-d}$, with $H_0^{(d)}=0$
and $H_n=H_n^{(1)}$. Direct product-to-sum gives
$$
\begin{aligned}
 p^{-1}\int_0^p l\cos(2n\theta)\,d\theta&=\frac{(-1)^{n+1}}{2n},\\
 p^{-1}\int_0^p\theta l\sin(2n\theta)\,d\theta
 &=\frac{(-1)^n H_{n-1}}{2n},\\
 p^{-1}\int_0^p\theta^2 l\cos(2n\theta)\,d\theta
 &=(-1)^{n+1}\left(\frac{p^2}{6n}+\frac{H_{n-1}}{2n^2}
     +\frac{H_n^{(2)}+H_{n-1}^{(2)}}{4n}\right).
\end{aligned}
$$
Indeed the ordinary cosine expansion of $l$ has coefficients
$(-1)^{k+1}/k$, justified under the integral by Abel damping.
The sine moment uses
$\sum_{k\ge1}1/(k(k+n))=H_n/n$ and
$\sum_{k\ne n}1/(k(n-k))=(2H_{n-1}-H_n)/n$.
For the quadratic moment isolate the equal frequency, giving
$(-1)^{n+1}p^2/(6n)$. For the rest,
$$
 \sum_{k\ge1}\frac1{k(k+n)^2}+
 \sum_{k\ne n}\frac1{k(k-n)^2}
 =\frac{H_n^{(2)}+H_{n-1}^{(2)}}n+\frac{2H_{n-1}}{n^2}.
$$
This follows by shifting $k>n$ by $n$ in the second sum and
partial fractions on $k<n$. All these sums are absolutely
convergent. The zero frequency quadratic moment divided by $p$
equals $-\zeta(3)/2$.

For half of the transformed integral divided by $p$, the plain
and logarithmic totals are respectively
$7p^2/3-11/4$ and $8\zeta(3)-p^2/2+15/16$. Multiplying their sum
by $-1/11520$ gives the asserted coefficient.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B 2026-12-13-wilson-scalar.py | cmp - 2026-12-13-wilson-scalar.json
~~~
