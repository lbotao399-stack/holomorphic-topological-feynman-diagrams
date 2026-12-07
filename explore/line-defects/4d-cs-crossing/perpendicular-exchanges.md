# All six cubic exchange integrals at a perpendicular crossing

Keep the original straight Wilson lines, trace pairing, separation $z$, and
the [original exchange propagator](README.md#one-exchange-including-topological-fourier-momentum).
Set $\theta=\pi/2$. Order the three endpoints on the first line as $1,2,3$.
The second-line order labels the six distinct diagrams. Their scalar
coefficients, before color and the common $\hbar^3$, are

| Second-line order | Complete scalar integral |
|---|---|
| $123$ | $\displaystyle \frac1{z^3}\left(\frac1{72}+\frac1{6\pi^2}\right)$ |
| $132$ | $\displaystyle \frac1{z^3}\left(\frac5{144}-\frac1{12\pi^2}\right)$ |
| $213$ | $\displaystyle \frac1{z^3}\left(\frac5{144}-\frac1{12\pi^2}\right)$ |
| $231$ | $\displaystyle \frac1{z^3}\left(\frac5{144}-\frac1{12\pi^2}\right)$ |
| $312$ | $\displaystyle \frac1{z^3}\left(\frac5{144}-\frac1{12\pi^2}\right)$ |
| $321$ | $\displaystyle \frac1{z^3}\left(\frac1{72}+\frac1{6\pi^2}\right)$ |

These values retain the distinctions invisible to the double trace. Their
sum is $1/(6z^3)$, while either parity has total weight $1/(12z^3)$.
The calculation is for the exchange diagrams. Individual interacting bulk
graphs at this order are not evaluated below.

## The original ordered integrals

Multiplying each single-exchange measure by $z$ and scaling its two real
coordinates by $|z|$ gives

$$
\frac{d^2X}{\pi(1+|X|^2)^2}
=\int_0^\infty e^{-t}\frac{t}{\pi}e^{-t|X|^2}\,dt\,d^2X.
$$

The three mixing variables $t_1,t_2,t_3$ are independent with density
$e^{-t_i}dt_i$, as in the [finite-angle calculation](cubic-trace.md#the-six-exchange-orderings).
At a perpendicular crossing the two endpoint coordinates are independent
centered Gaussians conditional on the three mixing variables. Each real
coordinate of point $i$ has variance $1/(2t_i)$.

For either axis the event that point 2 is between points 1 and 3 is an
orthant for their two differences. Its correlation is the negative of

$$
\rho=\sqrt{\frac{t_1t_3}{(t_1+t_2)(t_2+t_3)}}.
$$

Whitening the two differences turns the positive orthant into a plane
wedge of opening $\arccos\rho$. The centered Gaussian angle is uniform.
Thus the probability of the prescribed order $123$, conditional on the
mixing variables, is $\arccos\rho/(2\pi)$. The two independent axes give
the square of this probability. Summing over their six common label
orders, and then using exchangeability of the mixing variables, gives

$$
p_0(\pi/2)=\frac{3}{2\pi^2}\,\mathbb E[(\arccos\rho)^2].
$$

Reversing one endpoint coordinate gives the same probability for order
$321$. Exchanging the axes and reversing either axis put the other four
permutations in a single orbit. Their individual probability is therefore
$(1-2p_0(\pi/2))/4$. Sorting the first-line endpoints contributes the
additional factor $1/3!$ to each original scalar integral.

## Exact correlation integration

The normalized exponential shares have constant density 2 on their unit
simplex. Use the two positive ratios to the middle share and then map
these ratios to $u,v\in(0,1)$. Their joint density and correlation are

$$
\frac{2(1-u)(1-v)}{(1-uv)^3}\,du\,dv,
\qquad \rho^2=uv.
$$

Set $v=\rho^2/u$ and integrate $\rho^2<u<1$. The probability density of
$\rho$ is

$$
\frac{4\rho}{(1-\rho^2)^3}
\left[-(1+\rho^2)\log\rho^2-2(1-\rho^2)\right]d\rho.
$$

Its cumulative distribution is

$$
2-\frac2{1-\rho^2}
-\frac{2\rho^2\log\rho^2}{(1-\rho^2)^2}.
$$

It has endpoint values 0 and 1. Hence, for $0<\phi<\pi/2$,

$$
\Pr(\arccos\rho\le\phi)
=\frac{1+\cos^2\phi}{\sin^2\phi}
 +\frac{4\cos^2\phi\log\cos\phi}{\sin^4\phi}.
$$

An antiderivative, vanishing at the lower endpoint, is

$$
\frac\phi3-\frac23\cot\phi
-\frac43\cot^3\phi\log\cos\phi.
$$

Its upper value is $\pi/6$. Two integrations by parts in the second
moment, followed by $u=\cos^2\phi$, give

$$
\begin{aligned}
\mathbb E[(\arccos\rho)^2]
&=\frac{\pi^2}{6}
-\frac43\int_0^{\pi/2}
 \left(\cot\phi+2\cot^3\phi\log\cos\phi\right)d\phi\\
&=\frac{\pi^2}{6}
-\frac23\int_0^1
 \left(\frac1{1-u}+\frac{u\log u}{(1-u)^2}\right)du.
\end{aligned}
$$

The cancellation at $u=1$ must be retained before integration. Explicitly,

$$
\begin{aligned}
\int_0^1\left(\frac1{1-u}+\frac{u\log u}{(1-u)^2}\right)du
&=\left[\frac{\log u}{1-u}-\log u\right]_0^1
 -\int_0^1\frac{\log u}{1-u}\,du\\
&=-1+\sum_{n=1}^\infty\frac1{n^2}
=\frac{\pi^2}{6}-1.
\end{aligned}
$$

Therefore

$$
\mathbb E[(\arccos\rho)^2]=\frac{\pi^2}{18}+\frac23,
\qquad
p_0(\pi/2)=\frac1{12}+\frac1{\pi^2}.
$$

The same primitive gives $\mathbb E[\arccos\rho]=\pi/3$.

All six entries in the table follow. The original positive product
measure has total mass one. Restricting it to any ordering chamber
preserves absolute convergence, so all mixture and ordering integrations
above are justified by nonnegative integration before the common factor
$z^{-3}$ is restored.

## Complete color operator

Use the defining representation of $\mathfrak{sl}_N$ with its trace
pairing. The [existing notation](fusion.md) is $c=P-I/N$, where $P$
exchanges the two defining factors and $I$ is their identity. The six
ordered color tensors, obtained from three inverse trace pairings, are

| Second-line order | Full color tensor |
|---|---|
| $123$ | $\displaystyle (1+3/N^2)P-(3/N+1/N^3)I$ |
| $132$ | $\displaystyle (-1+3/N^2)P+(N-2/N-1/N^3)I$ |
| $213$ | $\displaystyle (-1+3/N^2)P+(N-2/N-1/N^3)I$ |
| $231$ | $\displaystyle (-1+3/N^2)P-(1/N+1/N^3)I$ |
| $312$ | $\displaystyle (-1+3/N^2)P-(1/N+1/N^3)I$ |
| $321$ | $\displaystyle (N^2-3+3/N^2)P-I/N^3$ |

For the full matrix algebra the same six contractions are, respectively,
$P,NI,NI,P,P,N^2P$. Removing the scalar generator in each of the three
pairings gives the displayed traceless expressions. Replacing one
pairing by its scalar part contributes $-1/N$ times the two-generator
contraction; replacing two contributes $P/N^2$ for each of the three
choices; replacing all three contributes $-I/N^3$. Each inverted pair
in the second-line order has two-generator contraction $NP$, and each
noninverted pair has contraction $I$. This gives every coefficient
in the table at arbitrary rank. The replay also derives them by
contracting symbolic matrix indices, retaining all four external indices
and counting only the internal index loops. A separate integer
matrix calculation keeps every matrix entry of every tensor at ranks
2, 3 and 4.

Let $L$ denote the sum of exchange-only diagrams, as in
[the earlier exchange limits](fusion.md#the-nearly-parallel-exchanges).
Multiplying the six complete scalar integrals by the six complete colors
gives

$$
\boxed{\begin{aligned}
z^3[\hbar^3]L(z,\pi/2)
={}&\left(\frac{N^2}{72}+\frac{N^2}{6\pi^2}
             -\frac16+\frac1{2N^2}\right)P\\
&+\left(\frac{5N}{72}-\frac{N}{6\pi^2}
             -\frac1{4N}-\frac1{6N^3}\right)I.
\end{aligned}}
$$

Taking the double trace gives exactly
$(N^2-1)(N^2-4)/(12N)$, agreeing with the independent traced calculation
whose two-vertex bulk integral satisfies $H(\pi/2)=0$.

For comparison, the established determinant-fusion result fixes the
complete crossing. Its difference from the exchange operator is

$$
z^3[\hbar^3](R-L)(z,\pi/2)
=\left(\frac{7N^2+24}{144}-\frac{N^2}{6\pi^2}\right)c.
$$

This equation is a precise target for the sum of interacting bulk
graphs. It follows by subtracting the directly integrated exchanges
from the previously established complete crossing; it is not a direct
integration of those bulk graphs. In particular, the vanishing bulk
double trace at the perpendicular angle does not imply a vanishing
untraced bulk contribution.

## Independent integral replay

An independent scalar check expands the original two-share density
before integrating. For every positive integer $n$ its two beta
integrals give

$$
\begin{aligned}
\mathbb E[\rho^{2n}]
&=\sum_{j=n+1}^\infty
 \frac{(j-n)(j-n+1)}{j^2(j+1)^2}\\
&=2n^2\left(\frac{\pi^2}{6}-\sum_{j=1}^n\frac1{j^2}\right)-2n+1.
\end{aligned}
$$

Insert these moments in the positive series

$$
\mathbb E[(\arcsin\rho)^2]
=\frac12\sum_{n=1}^\infty
\frac{4^n\mathbb E[\rho^{2n}]}{n^2\binom{2n}{n}}.
$$

The power series follows from
$(1-\rho^2)((\arcsin\rho)^2)''-\rho((\arcsin\rho)^2)'=2$
and the zero initial value and derivative. The coefficient of $\rho^2$
is one; for every $n\ge2$, the coefficient of $\rho^{2n}$ is
$(2n-2)^2/[2n(2n-1)]$ times that of $\rho^{2n-2}$. The displayed
factorial coefficients satisfy this recurrence at symbolic order in the
replay, which also checks both initial conditions. This proves the
complete series; its first nine coefficients are additional controls.

The bound $\mathbb E[\rho^{2n}]\le1/(3n)$ follows by integrating
$t/(e^t-1)\le1-t/2+t^2/12$ against $e^{-nt}dt$. To verify the latter
inequality directly, expand
$e^t(1-t/2+t^2/12)-(1+t/2+t^2/12)$: all coefficients below degree five
vanish, and every coefficient thereafter is
$(j-3)(j-4)/(12j!)>0$. Also
$4^n/\binom{2n}{n}\le2\sqrt n$ follows by induction. Thus after 256
terms the positive tail is at most $1/18432$.

The replay bounds $\pi$ by the alternating arctangent series in
$\pi=16\arctan(1/5)-4\arctan(1/239)$ and uses only rational arithmetic
in this independent integral. Its interval contains
$2/3-\pi^2/36$, the value required by the closed angular integration.
The replay also checks every scalar normalization, every full color
matrix, and the exact double-trace and fusion comparisons.

~~~sh
python3 explore/line-defects/4d-cs-crossing/perpendicular_exchanges.py
~~~
