# Sharp span at each terminal area power

For every even $h\ge4$ consider the three
[fixed-side marked disks](fixed_marked.md) and the six
[turning disks](turn_marked.md), with the original signed marked
measure. On the former take as terminal face the one incident to
the fixed exterior side. On the latter use the face with corners
$U,V$ and the final mark. Give this face's normalized area the
same power $m\ge0$ on every disk.

**Theorem.** At every fixed integer $m$ these nine integrals span
exactly $\mathbb Q+\mathbb Q\pi^2$ over the rationals. In the
positive normalization the coefficient of $\pi^2$ on a turning
disk is strictly positive. In particular it never cancels within
the six choices of that turn. No claim about all the other
marked disks is needed.

For example the single-disk values at $m=2$ in the positive
normalization are

| $h$ | Fixed side | Turn |
|---:|---:|---:|
| 4 | $1/118918800$ | $-1/403603200+\pi^2/2214592512$ |
| 6 | $1/374624490240000$ | $-3379/934613178250752000+\pi^2/2414952736358400$ |

The sign to reinsert is $(-1)^{h/2}$. At four the second-power
moments are individual terms in $D_4(S_2)$.

## Effect of the insertion

Use the notation of [the turn calculation](turn_marked.md), with
$p=h-2$, $a=p/2$. The positive single-disk value will be written
$I_{p,m}$. The area in the full disk is the prefix terminal area
times the area in the last two-vertex continuation. Consequently
the prefix uses $J_p(m+2)$ and the exponent of the positive
part in (2) there increases by $m$.

In the continuation, retain $\xi=Y/(1-X)$ in (3) there, which
has density $2\xi$ independently of the other variables by
the indicated $Y$ integration. The local area equals
$y(1-b)(1-t)$ in the original two-vertex positions. Through
the substitutions of (3) and (4) it becomes
$$
  Y(1-w)(1-t)\frac{P}{1+P}
   = \xi\frac{vl(1-s-v)}{uv+l(u+v)}
   = \xi\frac{(1+x)(1-s-s/y)}{1+x+y+z}.
$$
In the last expression $x,y,z$ are the final variables of (4).
The $\xi$ moment is $2/(m+2)$. For the term of index $j$
in the beta expansion of (5), put $b_*=a+j$. Instead of
$1/(b_*+5/2)$ the last $s$ integration now supplies
$\mathrm B(b_*+5/2,m+1)$. Its gamma denominator cancels the
rising product from expanding the higher power in the prefix.

More explicitly the new integral $F(b_*)$ of (4) has its
$x$ factor raised from $(1+x)^{1/2}$ to $(1+x)^{m+1/2}$ and
its first denominator raised from $(1+x+y+z)^3$ to power $3+m$.
The Laplace integration therefore uses
$$
        G_m(t)=\int_t^\infty x^{m+1/2}e^{-x}\,dx
$$
in place of $G$, with an extra multiplier $2/\Gamma(3+m)$.
The powers of the Laplace variable cancel as before. Together
the moment of $\xi$, $\Gamma(m+1)$ and this multiplier give
$c_m=4/((m+1)(m+2)^2)$. After the same two Gaussian integrals
the prefactor before angular averaging is
$c_m a(a+m+7/2)/\Gamma(p+m+9/2)$. The auxiliary variable $Z$
has both beta parameters $p+m+4$. Under the radial substitution
the factor $q r^2$ becomes $q r^{2m+2}$ and the radial power
increases by $2m$. All expansions preserve nonnegativity.

Thus with $t=p+j$ and $M=t+m+9/2$ the new version of (6) reads
$$
 \begin{aligned}
 \frac{I_{p,m}}{J_p(m+2)}&=
 P\sum_{j\ge0}
    \frac{(p+m+9/2)_j(p+4)_j(p)_j(p+m+4)_j}
         {j!(p+2)_j(p+5/2)_j(2p+2m+8)_j} H_m(p+j),\\
 P&=2a(a+m+7/2)c_m\mathrm B(p+4,p),\\
 H_m(t)&=\int_{0<q<r}
       \frac{q r^{2m+2}\,dq\,dr}{(1+2q+r^2)^M}\\
  &=\frac{\Gamma(m+3/2)\Gamma(t+1)}{8\Gamma(M)}
      -\frac{2(m+2)(2m+2)!(2t+3)}{(2t+2)_{2m+6}} .
 \end{aligned}                                                 \tag{1}
$$
Indeed before simplification the subtracted term is
$$
   \frac{\mathrm B(2m+3,2t+2)/(M-2)+2\mathrm B(2m+4,2t+3)}
        {4(M-1)}
$$
by the same two integrations as before.

Write $u=m+4$, $n=p+m+3$ and $B_t=\mathrm B(t+1,3/2)$.
Cancelling rising products in (1) gives
$$
 \begin{aligned}
 \frac{I_{p,m}}{J_p(m+2)}&=K
     \sum_{t=p}^{\infty}\big(A(t) B_t+C(t)\big),\\
 K&=P\frac{(3/2)_m(n+1)_{n+1}}
 {8(p+2)(p+3)(p-1)!(p+5/2)_{m+2}},\\
 A(t)&=\frac{(t-p+1)_{p-1}(t+2)(t+3)}{(t+u)_{n+1}},\\
 C(t)&=-\frac{(m+2)!(t-p+1)_{p-1}}
              {(t+1)(t+4)_{m+n+1}} .
 \end{aligned}                                                 \tag{2}
$$
Here $(x)_j$ is the rising product with $j$ factors. Only simple
negative integer poles occur. Thus the
[finite summation](turn_marked.md#finite-evaluation) applies and
gives membership in the claimed span.

## Strict sign of the irrational coefficient

Let $A_j$ be the residue of $A(t)$ at $-j$. The coefficient of
$\pi^2$ in $\sum_{t\ge0}B_t/(t+j)$ for integer $j\ge2$ is
$$
           -\frac{1}{2\pi}\int_0^1 x^{j-5/2}\sqrt{1-x}\,dx ,
$$
by the recurrence there, starting at $j=2$. Omitting the first
$p$ terms affects only the rational part. Put
$$
                  f(x)=(x+1)_{p-1}(x-2)(x-3).
$$
For $j=u+k$ one has
$A_j=(-1)^{p-1+k}\binom nk f(j)/n!$. Hence for even $p$ the
desired sign is that of
$$
 \sum_{k=0}^n (-1)^k\binom nk f(u+k)
                  \int_0^1 x^{u+k-5/2}\sqrt{1-x}\,dx .
$$
Expand $\sqrt{1-x}=1-\sum_{r\ge1}b_r x^r$.
The coefficients are positive and decreasing, with
$b_1=1/2,b_2=1/8,b_3=1/16$. The expansion is absolutely
integrable for each $k$. Since $\deg f=p+1<n$, polynomial
division and the beta integral give
$$
 \sum_{k=0}^n(-1)^k\binom nk\frac{f(u+k)}{u+k-c}
       =\frac{n! f(c)}{(u-c)_{n+1}},\qquad c<u.
$$
The constant term $c=3/2$ is positive. Divide by it and put
$z=u-3/2$. The normalized expression becomes
$$
        1-\sum_{r\ge1} b_r
         \frac{(r+1/2)(r+3/2)}{3/4}
         \frac{(5/2-r)_{p-1}}{(5/2)_{p-1}}
         \frac{(z)_r}{(z+n+1)_r}.
$$
For $r\ge p+1$ every factor of $(5/2-r)_{p-1}$ is negative,
so these terms increase the expression. For $r\le p$ the last
ratio is at most $2^{-r}$ because $z+p-1<n+1$.
At $r=1$ the subtracted term is therefore at most
$15/(8p+4)\le3/4$. For $2\le r\le p$ the absolute ratio of
the other rising products is at most
$(3/4)/(p^2-1/4)\le1/5$. Indeed the absolute numerator at
$r=2$ and $r=p+1$ is the same and its successive ratio is
$(r-3/2)/(p+1/2-r)$ between these endpoints, increasing in $r$.
Finally
$$
   \sum_{r\ge2} b_r
         \frac{(r+1/2)(r+3/2)}{3/4}\,2^{-r}
                 \le\frac{59}{64}
$$
by using $1/8$ at two and $1/16$ thereafter and summing the
geometric moments. This leaves at least $1-3/4-59/320=21/320>0$.
The fixed-side value is nonzero rational at the same power by
[the terminal formula](fixed_marked.md#bare-and-terminal-values).
Together with irrationality of $\pi^2$ this proves exact rank two.

## Checks

The [program](turn_terminal.py) tests even sizes four through
twenty-two and powers zero through twenty-four. It compares
eight unsimplified angular coefficients (1) in every case
with (2), checks agreement with the bare calculation at zero,
and verifies the strict sign of the irrational coefficient.
All alternating forward differences of the computed moments
have the signs obtained by inserting powers of one minus the
terminal area. These inequalities use the two successive
alternating arctangent bounds for $\pi$ from the bare replay.
The [receipt](turn_terminal.json) includes 250 pairs of tests
in its digest and displays the first four powers at four and six.

~~~sh
python3 -B turn_terminal.py | cmp - turn_terminal.json
~~~
