# Four direct exchanges and the order-four quantum-line contribution

Take the [straight-line conventions](../README.md). After extracting
$\hbar^4/z^4$, fix the first order as $1234$. For the perpendicular case
write $g=1/\pi^2$ and $h=\zeta(3)/\pi^2$. The direct scalar coefficients
before color are

| Orders on the second line | Scalar coefficient |
|---|---:|
| 1234, 4321 | $23g/96-7h/64-5/576$ |
| 1243, 1342, 1423, 2134, 2314, 2431, 3124, 3241, 3421, 4132, 4213, 4312 | $19/1152-7g/48$ |
| 1324, 4231 | $-5g/48+7h/32-1/72$ |
| 1432, 2341, 3214, 4123 | $7g/24-1/36$ |
| 2143, 3412 | $11g/32+7h/64-3/64$ |
| 2413, 3142 | $-3g/16-7h/32+3/64$ |

Each is positive and the 24 entries sum to $1/24$. Their full
[defining colors](four_colors.py) give the following direct contribution
in the identity $I$ and exchange $P$ channels:
$$
\begin{aligned}
P\ \bigg[&(N^3-4N)\left(\frac{23g}{96}-\frac{7h}{64}-\frac5{576}\right)
 +\frac1{24N}-\frac1{6N^3}\bigg]\\
+I\ \bigg[&N^2\left(\frac{89g}{96}+\frac{7h}{64}-\frac{59}{576}\right)
 -\frac{5g}{24}-\frac{7h}{16}+\frac5{144}+\frac1{8N^2}+\frac1{24N^4}\bigg].
\end{aligned}
$$

[Exact replay](exchanges.py) · [Scalar and color receipt](exchanges.json)

## Perpendicular signs and absolute ranks

One normalized exchange gives the planar probability density
$1/[\pi(1+x^2+y^2)^2]$ in signed endpoint coordinates divided by $|z|$.
Take four independent copies. Conditional on the absolute values, all eight
coordinate signs are independent fair signs. The sign of a difference
uses only the sign of the larger absolute coordinate.

For the first line let $M_{ijk}$ indicate that label $j$ has the largest
absolute coordinate among the listed three. The probability of the specified
first order given the magnitudes is
$$
 (1-M_{123}-M_{234})/8.
$$
Indeed multiply the three consecutive ordering factors
$(1+\operatorname{sgn}(x_{i+1}-x_i))/2$. Only adjacent pairs sharing
their maximum survive in expectation, each with a minus sign. The result
for the second line uses its own two consecutive triples. Thus multiply
the two conditional probabilities and average. Each single indicator has
mean $1/3$, so the chamber is the sum of four cross expectations minus
$1/3$, all divided by 64.

On identical sets of three labels the joint maximum probability for
the same distinguished label is $-1/9+8g/3$. This follows by the
same sign computation with two consecutive comparisons and the
[three-exchange value for order 123](../perpendicular-exchanges.md).
The probability for two different labels is half the difference
between $1/3$ and this number.

On different sets of three labels there are two common and two unique
labels. Let $A$ denote the joint probability when the two distinguished
labels coincide, $D$ when both are unique. The mixed probability is
$(1/3-D)/2$, by summing over labels for the second maximum. The
probability for distinct common labels is $1/3-A-(1/3-D)/2$.

## Two angular integrals for the different triples

In the positive quadrant the density of the absolute values is
$f(x,y)=4/[\pi(1+x^2+y^2)^2]$. The marginal distribution functions are
$u=x/\sqrt{1+x^2}$ and $v=y/\sqrt{1+y^2}$. Put $L=\pi/2$ and
$$
 a=\arctan(y/\sqrt{1+x^2}),\quad b=\arctan(x/\sqrt{1+y^2}).
$$
The joint distribution function $F=2(ua+vb)/\pi$ has mixed derivative
$f$ and vanishes on both axes. In the coincident case, a common other
label must fall below both thresholds, each unique label below one.
For two unique distinguished labels their thresholds have independent
uniform marginal ranks, with both common points below them. Thus
$$
 A=\int fFuv\,dx\,dy,\qquad D=\int_0^1\int_0^1 F^2\,du\,dv.
$$

In the first expression exchange symmetry gives equal contributions
from $ua,vb$. Substitute $y=t\sqrt{1+x^2}$, so $f\,dx\,dy=4\,du\,dt/
[\pi(1+t^2)^2]$ and $v=t/\sqrt{1+t^2-u^2}$. The elementary integral
$$
 \int_0^1 \frac{u^2\,du}{\sqrt{1+t^2-u^2}}
 =\frac{(1+t^2)\arctan(1/t)-t}{2}
$$
and $a=\arctan t$ give
$$
 A=\frac8{\pi^2}\int_0^L\big[a(L-a)\tan a-a\sin^2a\big]da
   =7h-2g-\frac12 .
$$
Here $\int_0^L a(L-a)\tan a\,da=7\zeta(3)/8$. Integrate by parts
against $-\log\cos a$. The constant part of $\log\cos a$ cancels
against $L-2a$. In the cosine series of $\log(2\cos a)$ the coefficient
of $\cos(2ja)$ is $(-1)^{j+1}/j$ and the integral of
$(L-2a)\cos(2ja)$ is $(1-(-1)^j)/(2j^2)$. This gives the odd terms of
$\zeta(3)$. The series calculation is justified in squared-integrable
functions on the interval, or by radial limits of $\log(1+r e^{2ia})$.

For $D$ the identities $u=\sin b/\cos a,\ v=\sin a/\cos b$ give the
triangle $0<a,b,\ a+b<L$, with absolute Jacobian $1-\tan^2a\tan^2b$.
Hence $D=8(J_1+J_2)/\pi^2$ with
$$
\begin{aligned}
J_1&=\iint a^2u^2(1-u^2v^2)\,da\,db,\\
J_2&=\iint abuv(1-u^2v^2)\,da\,db.
\end{aligned}
$$
Using $\sin^2 b\,\tan^2 b=\tan^2 b-\sin^2 b$ in the first integral,
the $b$ integration gives
$$
 J_1=\int_0^L a^2[(L-a)(3\sec^4a/2-\sec^2 a)-3\tan a\sec^2 a/2]\,da
 =\left[\frac{a^2(L-a)\tan a\sec^2a-L(a\sec^2a-\tan a)}2\right]_0^L
 =\frac12-\frac{L^2}6 .
$$
In the second integral use $uv=\tan a\tan b$ and symmetry, replacing
$uv(1-u^2v^2)$ under the integral by
$\tan a\tan b\sec^2b(2-\sec^2a)$. Since
$\int b\tan b\sec^2b\,db=(b\sec^2b-\tan b)/2$,
$$
 2J_2=\int_0^L[a(L-a)(\tan a+\cot a)-2a
             +a\sec^2a-a(L-a)\tan a\sec^2a]\,da.
$$
The last two terms give
$[L\tan a-a(L-a)\sec^2a]_0^L/2=1/2$. Thus
$J_2=7\zeta(3)/8-L^2/2+1/4$ and
$$
 D=7h+6g-\frac43 .
$$
Substitution in the sign formula gives the table.

## A convergent series for every angle and every exchange order

Let $n$ be the number of direct exchanges. Extract $\hbar^n/z^n$.
For endpoint parameters $s,t$ put
$s\sin\theta/|z|=-\cot\phi$, $t\sin\theta/|z|=-\cot\psi$.
Both parameters increase with their new coordinates in $(0,\pi)$.
With $c=\cos\theta$ and $B=\cos\phi\cos\psi+c\sin\phi\sin\psi$ the
single-exchange density becomes
$$
 \frac{\sin^3\theta}{\pi}
 \frac{\sin^2\phi\sin^2\psi}{(1-B^2)^2}.
$$
The marginal in $\phi$ is $\sin\phi/2$, by integration of the original
propagator. Use the labels $j\ge0$, $0\le k\le2j$ and the function
$f_{jk}(\phi)=\sin^{k+2}\phi\,\cos^{2j-k}\phi$.
Expand $(1-B^2)^{-2}=\sum_{j\ge0}(j+1)B^{2j}$ and then each binomial.
For a word $w$ of labels define $T(w)$ by the elementary recursion below.
The scalar for second-line permutation $\sigma$ is
$$
 \left(\frac{\sin^3\theta}{\pi}\right)^n
 \sum_{w=((j_i,k_i))_{i=1}^n}
 T(w)\,T(w_\sigma)\prod_{i=1}^n (j_i+1)\binom{2j_i}{k_i}c^{k_i}.
$$
Here $w_\sigma$ reads the labels in the second order. This sum is
absolutely convergent. The absolute binomial expansion replaces $B$
by $|\cos\phi\cos\psi|+|c|\sin\phi\sin\psi$. Reflection into the first
quadrant bounds its total integral by four copies of the normalized
density at $\arccos |c|$. Products and chamber restrictions preserve
integrability.

For the recursion start at one. For each successive label multiply by
$f_{jk}$ and take the primitive vanishing at zero. The value at $\pi$
after the last step is $T(w)$, the ordered integral. All operations are
finite polynomial arithmetic. With $v=2i\phi$, the multiplier is
$$
 \frac{i^{-k-2}e^{-(j+1)v}}{4^{j+1}}
 (e^v-1)^{k+2}(e^v+1)^{2j-k}.
$$
Integrate a monomial $v^d e^{mv}$ in $v$ by its power primitive when
$m=0$ and otherwise by the recurrence with first term
$v^d e^{mv}/m$ and next coefficient $-d/m$ on the preceding power's
primitive. Include $1/(2i)$ at every integration. At $2\pi i$ all the
exponentials equal one. The implementation retains rational coefficients
in the variables $c,\pi$, restoring the common outside factor once.

For a truncation $j_i\le K$ let $m_K$ be the mass of one truncated
exchange, computed by the same recursion at $n=1$. These truncations
are positive before the binomial expansion. The scalar error in **any**
one chamber is at most
$$
 \frac{1-m_K^n}{n!}\ \le\
 \frac{4n}{n!(K+1)\sin^2\theta}.
$$
The first bound follows by summing over all second orders and using
exchangeability on the first line. For $r=K+1$ the missing fraction
of the one-point density is $B^{2r}(1+r(1-B^2))$.
This is bounded by $2\exp[-r(1-B^2)/2]$, and by Cauchy–Schwarz
$1-B^2\ge\sin^2\theta\sin^2\phi$. Integrate using the marginal and
$1-x^2\ge1-|x|$ for $x=\cos\phi$. This proves the second bound.

## Quantum line at fourth order

Keep the two **identical** defining lines with zero order-one spectral
translation in the [quantum-line prescription](../quantum-line/README.md).
Let $\gamma=N^2/144+N^2/(48\pi^2)+1/24$ be the derived coefficient
of $\hbar^2\partial_z^2 A$. This derivative acts on one endpoint,
not on the entire two-exchange answer. Each of the four choices
in a two-exchange chamber replaces one propagator density in the
relative plane by
$$
 \partial_z^2\frac{\bar z}{\pi(|X|^2+z\bar z)^2}
 =\frac{6\bar z^3}{\pi(|X|^2+z\bar z)^4}.
$$
This integrates to $2/z^3$ and after normalization is again radial.
The relative displacement of two independent radial samples is radial
even for different laws. The same and opposite ordering fractions
therefore stay $(\pi-\theta)/(2\pi)$ and $\theta/(2\pi)$, respectively.
Differentiation of a same-line bulk attachment acts only on its scalar
denominator, preserving the exterior-square zero. Parallel propagators
and same-line exchanges remain zero as well. These statements hold at
separated spectral parameters with radial heat cutoffs, before their
removal.

In the homogeneous local connection prescription an order-three
linear correction has three holomorphic derivatives, by scaling and
holomorphic rotation. Color equivariance on the defining traceless
representation leaves one adjoint copy. Its actual coefficient is
unneeded since the two identical insertions give
$(\partial_{z_1}^3+\partial_{z_2}^3)/z=0$. No other correction enters at
this order in the specified ordered exponential. Thus the extra term
after extracting $\hbar^4/z^4$ is
$$
 \boxed{8\gamma\left[
 \frac{(1+N^{-2})I-2P/N}{2}
 +\frac{N\theta}{2\pi}\left(P-\frac IN\right)
 \right]} .
$$
This statement concerns the given local line prescription. It does
not determine the two third-derivative couplings separately or impose
a normalization by fusion.

## Checks

Run in this directory with SymPy installed.

~~~sh
python -B exchanges.py | cmp - exchanges.json
~~~

The script checks the distribution function, triangle Jacobian, both
singular endpoint primitives, the six distinct scalar intervals and
the exact matrix contractions. The interval check uses Machin's formula
and integral bounds on the tail of $\sum_{j>50}j^{-3}$.
For the angular series it checks all 24 chambers, their inverses,
the reflected angles and all 16 insertions of a fourth point into
each of the six three-point chambers. The finite polynomial checks use
$K=1$ for general angles and $K=4$ at the perpendicular angle.
The convergence proof applies to every cutoff.
