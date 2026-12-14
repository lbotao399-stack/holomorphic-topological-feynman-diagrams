# First cancellations by interval integration

Use the [diamond currents](../../explore/circuit-general/source-support/diamonds.md)
and read only the second direction in exactly $m$ slots. Within a
branch let $a,b,c$ count readings on the short edge, either edge
of the two-edge path, and the final edge respectively. Put
$r=a+b+c$. The following integral gives an independent test for
the [mixed formula](../../explore/circuit-general/source-support/mixed.md).
With $l$ occupied branches, define $L=a-c$ for $b=0$ and
$L=-r-4$ for $b>0$. The moment vanishes exactly when
$$
   \int_0^1 z^{m-l}(1-z)^{2m}
       \prod_{i=1}^l ((r_i+1)z+L_i)\,dz=0.                 \tag{1}
$$

To see this, each $t_i$ from the density must occur once more in
the slots. A reading either supplies its own $t_i$ locally or uses
the common sum $\sum_j s_jt_j$. With only the latter choice the
branch weight in $p$ is $p^b(1-p)^{a+1}$. Replacing one reading by
its local term and integrating $s$ gives the relative coefficient
$a-b-c$ and, if $b>0$, the correction
$-2b\int_0^1 p^{b-1}(1-p)^{a+2}dp/\int_0^1p^b(1-p)^{a+1}dp=-2a-4$.
This gives $L$. The simplex contributes $(r+1)!$ for a branch
without replacement and $r!$ with one. With $j$ replacements
there are $(m-j)!$ assignments of the remaining variables. The
simplex denominator is $(3m+1-j)!$. Their ratio equals the
integral of $z^{m-j}(1-z)^{2m}/(2m)!$. All remaining factors are
common and nonzero, proving (1).

## Exactly two active branches

An active branch has $L\ne0$. Neutral branches simply contribute
a positive multiple of $z$. With one active branch the only
candidate root is $m/(3m+1)$, whose reduced denominator exceeds
$m+1$. With two active branches each denominator is at most $m$.
Write $\alpha,\beta$ for the two roots $-L/(r+1)$ and take
expectations for the probability density proportional to
$z^{m-2}(1-z)^{2m}$. Its mean $\mu$ and second-moment ratio are
$$
  \mu=\frac{m-1}{3m},\qquad
  \frac{\mathbb E[z^2]}{\mu}=\frac m{3m+1}.
$$
If $\alpha\le0$, cancellation requires
$\beta=(\mathbb E[z^2]-\alpha\mu)/(\mu-\alpha)$ in
$(\mu,m/(3m+1)]$. This is impossible. A fraction below $1/3$
with denominator at most $m$ lies at or below $\mu$.
Thus both roots are positive. The equation
$(\mu-\alpha)(\mu-\beta)=-\operatorname{Var}(z)$ places
them on opposite sides of $\mu$. No root equals $1/3$, since
$r+1+3L$ is odd. Therefore they also straddle $1/3$.

Suppose both **reduced** fractions have denominator differing
from three times numerator by one. Up to interchange write
$\alpha=a/(3a+1)$ and $\beta=c/(3c-1)$ with positive integers
$a,c$, now denoting reduced numerators. Cancellation occurs
**exactly** for
$$
              c=a+1,\qquad m=6a(a+1)+1 .
$$
Indeed clear the two denominators and $3m(3m+1)$ in
$\mathbb E[(z-\alpha)(z-\beta)]$. Its negative is
$$
 (m-1)(m-a+c-6ac)-12ac.
$$
Hence $k=m-a+c-6ac$ must be a positive integer solving
$k^2+(6ac+a-c-1)k-12ac=0$. The values at one and three are
$a-c-6ac<0$ and $6+6ac+3a-3c>0$. Thus $k=2$, giving precisely the
displayed family. Each reduced pair $(-L,r+1)$ may be multiplied
by an arbitrary positive odd integer subject to total occupancy
at most $m$. Such pairs are realized with no two-edge readings
by taking $(r+L)/2$ short and $(r-L)/2$ final readings. Fill unused
slots by neutral branches and direct readings. Even multipliers
are excluded by the same parity test.

## Counts and independent slots

The [program](2026-12-13-mixed-diamonds.py) expands $(1-z)^{2m}$
and integrates by the monomial rule. For fixed occupied slots
in a branch, its label weight is $4^r-2^r$ for $b>0$ and
$\binom ra$ otherwise. For $d$ direct readings, local label
weights $w_i$ and multiplicities $n_j$ of identical branch types,
the labelled ordered count is
$$
     \frac{(m!)^2\prod_i w_i}
       {(m-l)!d!\prod_i r_i!\prod_j n_j!}.
$$
The total is checked against $(4m+1)^m$. No zeros occur through
twelve blocks. Among 110439 patterns for thirteen blocks there are
seven vanishing patterns, all with active pairs $(r,L)$ equal to
$(3,-1),(4,-2)$. They account for exactly
$17982537693120$ of $26036721925606486195973$ labelled words. At fourteen and fifteen blocks the 210348 and
394437 patterns have no zeros. At sixteen, 729275 patterns give
one vanishing class $(1,-1),(6,-2),(9,1)$ with 508540032000
ordered words. This enumeration includes neutral branch types
directly.

A separate slot expansion integrates every $p,s,t$ monomial and
the full simplex directly. For short and final readings denoted
by letters $a,c$, use branches $acc,accc$ and six direct readings.
The terms by replacement count are
$$
   \frac{(-1,2,-1)}{265271443506367493371784740052611891200000}.
$$
Adding $ac$ on a third branch in place of two direct readings gives
$(-1,2,-1,0)/2785350156816858680403739770552424857600000$.
The [receipt](2026-12-13-mixed-diamonds.json) also records two
nonzero neighbouring controls and 9100 scaled-family checks.

~~~sh
python3 -B 2026-12-13-mixed-diamonds.py | cmp - 2026-12-13-mixed-diamonds.json
~~~
