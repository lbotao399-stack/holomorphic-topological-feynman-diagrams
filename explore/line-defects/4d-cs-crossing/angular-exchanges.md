# All six cubic Wilson exchange integrals at every transverse angle

The lines, spectral separation $z\ne0$, angle $0<\theta<\pi$, trace
pairing, and ordered colors are those of the [original crossing](README.md)
and the [perpendicular calculation](perpendicular-exchanges.md). Keep the
first-line order $123$. The existing notation $p_0(\theta)$ denotes the
probability of no relative inversions after sorting the first-line
endpoints. Its complete value is

$$
\boxed{\begin{aligned}
p_0(\theta)={}&\frac13+\frac1{\pi^2}
+\frac{3\theta^2-6\pi\theta+2\pi^2}{\pi^2\sin^2\theta}
+\frac{3(\pi-\theta)\cos\theta}{\pi^2\sin\theta}\\
&-\frac{\theta(\pi-\theta)(2\pi-\theta)\cos\theta}
 {\pi^2\sin^3\theta}.
\end{aligned}}
$$

The six complete scalar graph integrals, before color and $\hbar^3$, are

| Second-line order | Complete scalar integral |
|---|---|
| $123$ | $p_0(\theta)/(6z^3)$ |
| $132$ | $[2-3\theta/\pi-2p_0(\theta)+p_0(\pi-\theta)]/(12z^3)$ |
| $213$ | $[2-3\theta/\pi-2p_0(\theta)+p_0(\pi-\theta)]/(12z^3)$ |
| $231$ | $[3\theta/\pi-1+p_0(\theta)-2p_0(\pi-\theta)]/(12z^3)$ |
| $312$ | $[3\theta/\pi-1+p_0(\theta)-2p_0(\pi-\theta)]/(12z^3)$ |
| $321$ | $p_0(\pi-\theta)/(6z^3)$ |

Here $p_0$ is the explicit elementary expression above; no scalar integral
or unknown probability remains. This extends all six separate integrations
from $\theta=\pi/2$ to every transverse angle. The derivation below uses
only the three exchange propagators. The determinant-fusion crossing is
not an input.

## 1. The original ordered measure and the conditional angle integral

As in the earlier calculation, the three exchange measures, after their
common factor $z^{-3}$ is removed, are three independent copies of

$$
\frac{d^2X}{\pi(1+|X|^2)^2}
=\int_0^\infty e^{-t}\frac t\pi e^{-t|X|^2}\,dt\,d^2X.
$$

For the angle $\beta$ at any chosen point of the sampled triangle, the
two outgoing difference vectors are centered isotropic Gaussian vectors
conditional on the three exponential parameters. Their positive
component correlation is the existing variable $\rho\in(0,1)$. Its
one-variable density, already derived directly from the two mixing
ratios, is

$$
\frac{4\rho}{(1-\rho^2)^3}
\left[-(1+\rho^2)\log\rho^2-2(1-\rho^2)\right]d\rho.
$$

For clarity, the conditional angle integral is evaluated completely
here. For $|h|<1$, polar coordinates in the positive quadrant give

$$
\begin{aligned}
\int_0^\infty\!\int_0^\infty
 e^{-(r^2+t^2-2hrt)/2}\,dr\,dt
&=\int_0^{\pi/2}\frac{d\phi}{1-h\sin2\phi}
 =\frac{\pi/2+\arcsin h}{\sqrt{1-h^2}},\\
\int_0^\infty\!\int_0^\infty
 rt\,e^{-(r^2+t^2-2hrt)/2}\,dr\,dt
&=\frac1{1-h^2}
 +\frac{h\arccos(-h)}{(1-h^2)^{3/2}}.
\end{aligned}
$$

The first radial derivative supplies the second integral. With
$h=\rho\cos\beta$, the normalized conditional density and its cumulative
distribution are therefore

$$
\begin{aligned}
f_\beta(\beta\mid\rho)
&=\frac{1-\rho^2}{\pi}
 \left[\frac1{1-\rho^2\cos^2\beta}
 +\frac{\rho\cos\beta\arccos(-\rho\cos\beta)}
 {(1-\rho^2\cos^2\beta)^{3/2}}\right],\\
\Pr(\beta\le b\mid\rho)
&=\frac1\pi\left[b+
 \frac{\rho\sin b\arccos(-\rho\cos b)}
 {\sqrt{1-\rho^2\cos^2b}}\right].
\end{aligned}
$$

The cumulative distribution is the derivative of
$[b^2-\arccos(-\rho\cos b)^2]/(2\pi)$. Consequently

$$
\boxed{
\mathbb E[(\beta-\theta)_+\mid\rho]
=\frac{(\pi-\theta)^2+\arccos(\rho)^2
                 -\arccos(-\rho\cos\theta)^2}{2\pi}.}
$$

The three pairwise ties divide the circle of ranking directions modulo
$\pi$ into gaps equal to the triangle's interior angles. An independent
initial direction is uniform. There are no inversions over an angular
interval of length $\theta$ precisely when that interval lies wholly in
one gap. Thus the original angle-gap identity gives

$$
\begin{aligned}
p_0(\theta)
&=\frac3\pi\mathbb E[(\beta-\theta)_+]\\
&=\frac3{2\pi^2}\left[(\pi-\theta)^2
 +\frac{\pi^2}{18}+\frac23-\frac{\pi^2}4
 -\pi\mathbb E[\arcsin(\rho\cos\theta)]
 -\mathbb E[\arcsin(\rho\cos\theta)^2]\right].
\end{aligned}
$$

The value $\mathbb E[(\arccos\rho)^2]=\pi^2/18+2/3$ is the independently integrated second
moment in the perpendicular calculation. The two remaining expectations
are evaluated next.

## 2. Exact summation of both correlation expectations

The two original mixing ratios $u,v\in(0,1)$ have density
$2(1-u)(1-v)/(1-uv)^3$, and $\rho^2=uv$. Expanding its positive denominator
and integrating both beta factors yields, for every positive real $a$,

$$
\mathbb E[\rho^{2a}]
=\sum_{m=0}^\infty
 \frac{(m+1)(m+2)}{(m+a+1)^2(m+a+2)^2}.
$$

The partial fraction identity, with $j=m+a+1$, is

$$
\frac{(j-a)(j-a+1)}{j^2(j+1)^2}
=\frac{a(a+1)}{(j+1)^2}+\frac{a(a-1)}{j^2}
 +(2a^2-1)\left(\frac1{j+1}-\frac1j\right).
$$

Summing gives the complete integer and half-integer moments

$$
\begin{aligned}
\mathbb E[\rho^{2n}]
&=2n^2\left(\frac{\pi^2}6-\sum_{j=1}^{n}\frac1{j^2}\right)-2n+1,
 &&n\ge1,\\
\mathbb E[\rho^{2n+1}]
&=\frac{(2n+1)^2}{2}
 \left(\frac{\pi^2}2-4\sum_{j=0}^{n}\frac1{(2j+1)^2}\right)-2n,
 &&n\ge0.
\end{aligned}
$$

The same partial fractions prove the recurrence

$$
a^2\mathbb E[\rho^{2a+2}]-(a+1)^2\mathbb E[\rho^{2a}]=-1.
$$

For $-\pi/2<\phi<\pi/2$, insert these moments in the absolutely convergent
Taylor series of $\arcsin(\rho\sin\phi)$ and its square. Multiplying the
moment recurrence by the exact Taylor coefficients gives

$$
\begin{aligned}
&\sin\phi\cos\phi\,\frac{d}{d\phi}
 \mathbb E[\arcsin(\rho\sin\phi)]
 -(1+2\sin^2\phi)\mathbb E[\arcsin(\rho\sin\phi)]\\
&\hspace{2em}=-(2\sin^2\phi-1)\phi-\sin\phi\cos\phi,\\[2mm]
&\sin\phi\cos\phi\,\frac{d}{d\phi}
 \mathbb E[\arcsin(\rho\sin\phi)^2]
 -(1+2\sin^2\phi)\mathbb E[\arcsin(\rho\sin\phi)^2]\\
&\hspace{2em}=\left(\frac{\pi^2}3-2\right)\sin^2\phi
 -(2\sin^2\phi-1)\phi^2-2\phi\sin\phi\cos\phi.
\end{aligned}
$$

The first expectation is odd and has derivative $\pi^2/4-2$ at zero.
The second is even and vanishes at zero. These conditions fix the
solutions: the homogeneous solution $\sin\phi/\cos^3\phi$ is odd and has
nonzero derivative at zero. Direct integration, or substitution in the
two differential equations, gives

$$
\boxed{\begin{aligned}
\mathbb E[\arcsin(\rho\sin\phi)]
={}&\left(\frac{\pi^2}4-\phi^2\right)
       \frac{\sin\phi}{\cos^3\phi}
 -\tan\phi-\phi(1+2\tan^2\phi),\\
\mathbb E[\arcsin(\rho\sin\phi)^2]
={}&\frac{\pi^2/6-2\phi^2}{\cos^2\phi}
 +\left(\frac{\pi^2\phi}6-\frac{2\phi^3}3\right)
       \frac{\sin\phi}{\cos^3\phi}
 -\frac{\pi^2}6-2\phi\tan\phi+\phi^2.
\end{aligned}}
$$

Both are continuous at $\phi=\pm\pi/2$ by bounded convergence. Their
positive endpoint values are $\pi/6$ and $2/3-\pi^2/36$, respectively.
Putting $\phi=\pi/2-\theta$ into the original angle-gap integral and
expanding every coefficient gives the boxed $p_0(\theta)$.

## 3. Each ordering, normalization, and the full color operator

Reversing both endpoint coordinates pairs $132$ with $213$ and $231$
with $312$. Reversing the second coordinate gives the $321$ probability
$p_0(\pi-\theta)$. Each of the three pairs of points inverts with
probability $\theta/\pi$. The total mass one and the mean inversion count
$3\theta/\pi$ now determine both remaining pairs, giving the six entries
in the first table. Sorting the first-line endpoints contributes the
factor $1/3!=1/6$; no extra permutation factor is present.

In the existing notation $c=P-I/N$, the complete defining-representation
colors are

| Second-line order | Full color tensor |
|---|---|
| $123$ | $(1+3/N^2)P-(3/N+1/N^3)I$ |
| $132$ | $(-1+3/N^2)P+(N-2/N-1/N^3)I$ |
| $213$ | $(-1+3/N^2)P+(N-2/N-1/N^3)I$ |
| $231$ | $(-1+3/N^2)P-(1/N+1/N^3)I$ |
| $312$ | $(-1+3/N^2)P-(1/N+1/N^3)I$ |
| $321$ | $(N^2-3+3/N^2)P-I/N^3$ |

These are the individually contracted tensors of the perpendicular
calculation; only their scalar weights change with angle. For the
existing exchange-only operator $L$, their full sum is

$$
\boxed{\begin{aligned}
z^3[\hbar^3]L(z,\theta)
={}&\left[
 \frac{p_0(\theta)}3
 +\left(\frac{N^2}6-\frac13\right)p_0(\pi-\theta)
 -\frac16+\frac1{2N^2}\right]P\\
&+\left[-\frac N3p_0(\theta)+\frac N6p_0(\pi-\theta)
 +\frac N3-\frac{N\theta}{2\pi}
 +\frac{\theta}{2\pi N}-\frac1{2N}-\frac1{6N^3}\right]I.
\end{aligned}}
$$

The sum of the six scalar coefficients is $1/(6z^3)$. Their total
odd-permutation probability is the separately derived old result

$$
2-\frac{3\theta}\pi-2[p_0(\theta)-p_0(\pi-\theta)]
=6H(\theta)-1+\frac{3\theta}\pi.
$$

This equality is checked after evaluating the six graphs. The double
trace consequently reproduces the earlier exchange contribution with
its nonzero $H(\theta)$ term.

All six scalar integrals are positive real multiples of $z^{-3}$ because
they integrate the original positive measure on nonempty ordering
chambers. In particular, positivity is established before cancellation
in the elementary expression. Absolute convergence follows from that
measure's total mass one. The endpoints satisfy

$$
\begin{gathered}
p_0(0^+)=1,\qquad p_0'(0^+)=-3/\pi,\qquad
p_0(\pi^-)=0,\qquad p_0'(\pi^-)=0,\\
p_0(\pi/2)=\frac1{12}+\frac1{\pi^2}.
\end{gathered}
$$

Thus at the parallel endpoint only $123$ remains, and at the
antiparallel endpoint only $321$ remains. All six perpendicular scalar
integrals and both coefficients of their complete color sum are recovered.

## 4. Separate exact original-measure checks away from a right angle

For example, the new elementary expression gives

$$
\begin{aligned}
p_0(\pi/3)&=\frac79+\frac1{\pi^2}
 +\frac2{\sqrt3\pi}-\frac{40\pi}{81\sqrt3},\\
p_0(2\pi/3)&=-\frac59+\frac1{\pi^2}
 -\frac1{\sqrt3\pi}+\frac{32\pi}{81\sqrt3},\\
p_0(\pi/4)&=\frac{41}{24}+\frac1{\pi^2}
 +\frac9{4\pi}-\frac{21\pi}{32},\\
p_0(3\pi/4)&=-\frac{31}{24}+\frac1{\pi^2}
 -\frac3{4\pi}+\frac{15\pi}{32}.
\end{aligned}
$$

The replay separately integrates the two expectations by their positive
Taylor series in the original two-share measure, without evaluating the
closed angular formula. With $0<k<1$ it sums

$$
\begin{aligned}
\mathbb E[\arcsin(k\rho)]
 &=\sum_{n=0}^\infty
 \frac{\binom{2n}{n}}{4^n(2n+1)}k^{2n+1}
       \mathbb E[\rho^{2n+1}],\\
\mathbb E[\arcsin(k\rho)^2]
 &=\frac12\sum_{n=1}^\infty
 \frac{4^n}{n^2\binom{2n}{n}}k^{2n}
       \mathbb E[\rho^{2n}].
\end{aligned}
$$

After terms $n=0,\ldots,M-1$ in the first series and $n=1,\ldots,M$
in the second, the respective positive tails are bounded by
$2k^{2M+1}$ and $4k^{2M+2}$. Indeed every moment lies in $[0,1]$, and the
unweighted coefficient sums at $k=1$ are $\pi/2<2$ and $\pi^2/4<4$.
The $k<0$ first expectation follows by oddness; the square is even.

The replay uses $M=96$, $k=1/2$ and $k=1/\sqrt2$. Machin's alternating
arctangent identity bounds $\pi$ with rational endpoints. Integer square
roots bound $\sqrt2$ and $\sqrt3$. Every operation in these four scalar
checks uses rational interval endpoints; the four closed values lie
strictly inside the independent original-measure intervals. The same
intervals certify positivity of every one of the six weights at all
four test angles.

The analytic replay also checks the conditional Gaussian density and
both antiderivatives, the moment partial fractions and recurrences, both
expectation differential equations and their initial conditions, all
six normalization and reflection identities, the full symbolic-rank
color sum, and all six full color matrices at ranks 2, 3, and 4.

~~~sh
python3 explore/line-defects/4d-cs-crossing/angular_exchanges.py
~~~

This result integrates the individual cubic exchange diagrams at
arbitrary transverse angle. Individual interacting bulk diagrams and
exchange graphs with four or more propagators remain outside this result.
