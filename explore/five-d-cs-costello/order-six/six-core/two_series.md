# A rational series with a uniform error estimate

The 1,478 [two-arm powers](two.md) give absolutely convergent
projective periods at pole $q=13/2$. The following representation
uses rational numbers only. It works directly in the nine edge
indices and requires no choice of special-function constants.

For the sum $U$ of spanning-tree complements let $M$ denote the
largest of its monomials at the current positive resistances.
Write $P=U/M$. There are 81 monomials for $K_{3,3}$ and 75 for
the prism, so $1\le P\le81$. Define the rational moments
$$
 H_j(\alpha)=\int_{T_0=1}
      \frac{\prod T_i^{\alpha_i-1}}{M^q}
      P^j\,\prod_{i=1}^8 dT_i .
$$
In particular $H_0/9^{13}\le I(\alpha)\le H_0$.

## Summation over edge orders

On an ascending order of lengths use ratios of successive
lengths, fixing the largest to one by homogeneity. For a prefix $S$
of the order let $b(S)$ be its cycle rank. A greedy spanning tree
contains a maximal forest on every prefix. Its complement therefore
has exactly $b(S)$ entries on each prefix, the smallest possible
simultaneously. Since the ratios are at most one, its monomial is
$M$. The logarithmic change to ratios has unit absolute determinant
after the scale is removed. The exponent in logarithmic measure at
the ratio after $S$ is
$$
 \omega(S)=\sum_{e\in S}\alpha_e-q b(S).
$$
Every proper nonempty prefix has strictly positive exponent by
the tests in [two.py](two.py), so its integration gives $1/\omega(S)$.
Set $h(\varnothing)=1$. For each proper nonempty subset evaluate
$$
 h(S)=\frac{\sum_{e\in S}h(S\setminus\{e\})}{\omega(S)}.
$$
The last edge contributes no ratio. Summing $h$ on all eight-edge
sets gives $H_0$, accounting for all $9!$ sectors without listing
them. In the [implementation](two_series.py) common denominators
are cleared by subset size. With doubled indices one may use the
least common multiple of $1,\ldots,8q$ once per ratio, then
restore the factor $2^8$.

For $H_j$ expand $U^j$. Each exponent tuple $m$ in this expansion
contributes its positive multinomial coefficient times the same
calculation with $(\alpha,q)$ replaced by $(\alpha+m,q+j)$.
All strict inequalities survive because each complement meets
every subset in at least its cycle rank. Terms related by a graph
automorphism preserving the two marked edges as a set may be added
at every step since multiplication by $U$ commutes with that action.

## Expansion and tail

Define $C_n(x)$ by the Taylor coefficients at zero of
$(1-2xt+t^2)^{-13/2}$. Put $x=(41-P)/40$ and $r=4/5$.
Then $|x|\le1$ and $P=25(1-2xr+r^2)$. The polynomials
$B_n(P)=r^n C_n((41-P)/40)$ have initial values $B_{-1}=0$,
$B_0=1$. Differentiating the generating function gives
$$
 (n+1) B_{n+1} =
 \frac{(2n+13)(41-P)}{50}B_n
 -\frac{16(n+12)}{25}B_{n-1}.
$$
The complete answer in the projective normalization is
$$
 I(\alpha)=5^{-13}\sum_{n=0}^\infty
    \sum_{j=0}^n [P^j] B_n(P)\,H_j(\alpha).
$$
One must collect the inner finite sum before advancing $n$.
For $x=\cos\theta$, factor the generating function into
$(1-e^{i\theta}t)^{-13/2}(1-e^{-i\theta}t)^{-13/2}$.
The triangle inequality on the convolution bounds the absolute
coefficient by its value at $x=1$, namely $\binom{n+12}{12}$.
Uniform absolute convergence after multiplication by $r^n$ now
justifies integration.

For first omitted index $K$ the absolute error is at most $H_0$
times the following rational number:
$$
 5^{-13}\sum_{n=K}^\infty r^n\binom{n+12}{12}
 =\frac{r^K}{5^{12}}
   \sum_{j=0}^{12}\binom{K+12}{12-j}4^j .
$$
Indeed expand $\binom{K+12+m}{12}$ by Vandermonde and sum
$\sum_{m\ge0}\binom mj r^m=r^j/(1-r)^{j+1}$.
At $K=512$ the factor is less than $2^{-113}$. For a signed sum
one uses the sum of the individual $H_0$ weighted by absolute
coefficients. This is an a priori truncation theorem. The
[receipt](two_series.json) records the actual first two moments
for all inputs by digest and lists the first example per family.
It does not purport to have computed 512 terms on those inputs.
For example, on the first power tuple in the archived order at 59,
$$
 H_0=\frac{688814633}{1141071624},\qquad
 H_1=\frac{19682560549554830155}{1496399145984654912}.
$$

Run the read-only check below. The optional call returns a certified
rational interval for a single input, here at degree two. The
[separate review](../../../../notes/reviews/2026-12-13-two-series.md)
recalculates all 1,478 initial moment pairs.

~~~sh
python -B two_series.py
python -B - <<'PY'
from two_series import HERE, interval, moments
import json
row = json.loads((HERE/'two.json').read_text())['59']['rows'][0]
print(interval(moments(59,tuple(row[0]),2)))
PY
~~~
