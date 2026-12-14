# Integrating through joint star power 29 on core 28

In the [notation of the maximum faces](extreme.md) the only additional
terms required for $S_5+S_4\ge29$ have star powers $(15,14)$ or $(14,15)$.
Their joint contribution to the [paired detector](periods.md) is
$$
\begin{aligned}
 \Delta c_2&=-\frac{1009596634208009}{202740608070000000}
           +\frac{46043328984161}{91255552819200000}\pi^2,\\
 \Delta c_4&=-\frac{1381278215289793}{28383685129800000000}
           +\frac{116989084227571}{23726443732992000000}\pi^2,\\
 \Delta c_6&=0.
\end{aligned}
$$
Both nonzero increments are positive by the alternating arctangent
test in [the replay](edge_layer.py). With the previous answer this
accounts for **37,913 distinct monomials**, including the initial
fifteen once. The [receipt](edge_layer.json) has the cumulative
answer in the field `with_extreme`. The remainder of this core has
$S_i\le15$ and $S_5+S_4\le28$.

## First-order division

Scale the six lengths on the stars by $z^{-1}$. Keep the section
monomial $T_{14}$ in the denominator and the mark multiplicities
in the numerator as in (2) of [the rational construction](periods.md).
The cotree polynomial starts with $z^{-5}(U_0+zU_1)$ through the
first two coefficients. After collecting all explicit scale powers
one can thus write the position polynomial through order $-23$ as
$$
 z^{-24}\frac{F_0+zF_1}{8d T_{14}(U_0+zU_1)^6},
$$
where $d$ is the moment denominator and the expression in the
fraction is taken modulo $z^2$. To compute $F_0,F_1$, keep the two
lowest possible coefficients in each signed minor and cut sum.
At a product use $(a,b)(c,d)=(ac,ad+bc)$. At each pairing or
partition sum shift by the differences of minimum costs. A term
one step above the common minimum has pair $(0,a)$, a term higher
than that vanishes at this precision. These are rules for the
coefficients at prescribed costs, even when the leading coefficient
cancels. In particular the denominator correction is essential.

With $P_0,P_1$ the resulting coefficients at powers $-24,-23$,
the two exact divisions in the polynomial ring are
$$
 \begin{aligned}
  8d T_{14}U_0^6 P_0 &=F_0,\\
  8d T_{14}U_0^6 P_1 &=F_1-8d T_{14}\,6 U_0^5 U_1 P_0.
 \end{aligned}
$$
All six labels are included. The first result agrees coefficientwise
with the earlier joint maximum. On each of the three active labels
there are 16 partitions at cost $-24$ and 476 more at cost $-23$.
The second coefficient has 436 terms for graph 176 and 980 terms
for each word of graph 178. The other three labels give zero.

## Removing overlap

In the union of the second supports there are 1,348 powers.
The maximum faces already contain 219 with $S_4=16$ and 201 with
$S_5=16$. Exclude these before integrating. The other 457 with
$S_5=15$ and 471 with $S_4=15$ reduce respectively to 62 and 64
networks after the initial beta integral and summation over words.
In both cases put the star of sum 15 first by reflection when
necessary. This removal has a single term. The two remaining
triangle sums are in $\{19/2,21/2\}$ for the first and equal
to 14 for the second. Hence both use $m=0$ in
[the triangle formula](stars.md#4-an-odd-dimensional-two-triangle-integral).
The 94 distinct endpoint integrals all appear in the 460
[reversed-order checks](../../../../notes/reviews/2026-12-14-extreme.md).
The script checks these 94 entries individually against the
existing receipt.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B edge_layer.py | cmp - edge_layer.json
~~~
