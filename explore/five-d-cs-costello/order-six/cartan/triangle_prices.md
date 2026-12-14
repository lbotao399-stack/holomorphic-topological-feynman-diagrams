# Integrated rank dependence on the triangle core

Use all 58 marked placements on [the third core](triangle_merge.md),
in the same edge order as that calculation. For each of the five
distinguished-edge orbits, write the integrated contribution as
$\pi n^2 Q_d(n^2)/10^{12}$, with $n$ the rank and
$$
                     Q_d(s)=q_{d,2}+s q_{d,4}+s^2q_{d,6}.
$$
We keep the convention before the overall positive factor
$1/(6\pi^3)$ of the fold. Every bound below includes the
lower rank powers. In particular two different signed transitions
survive **after all length and position integrations**.

## Signed sums over one orbit

The [driver](triangle_prices.py) uses the
[simultaneous bounds](rank_prices.md) on the 336 cotrees of
this graph. In particular the third-core dual tree list there
is verified before pricing. For $d=9$ use the best of the
electrical proposals and the first successful product proposal
(mode two). For the other orbits use the first successful electrical
proposal (mode zero). Both include the same fallbacks and directed
integer arithmetic. Test each binary hash, denominator and length
against the [merged certificate](triangle_merge.json). Use all signed
integer directions in the [receipt](triangle_prices.json), rounded
outward in the following tables. Adding the unrounded intervals
before rounding the totals avoids further loss.

| $d$ | Entry | Lower | Upper |
|---:|---|---:|---:|
| 9 | $q_{9,2}$ | −29317612 | −4313561 |
| 9 | $q_{9,6}$ | 76717 | 175739 |
| 9 | $Q_9(1)$ | −28605831 | −2834895 |
| 9 | $Q_9(4)$ | −26000079 | 4160158 |
| 9 | $Q_9(16)$ | −10343439 | 72348644 |
| 9 | $Q_9(25)$ | 15345031 | 157258021 |
| 0 | $q_{0,2}$ | 958941203 | 2433865672 |
| 0 | $q_{0,4}$ | −133912520 | −7033957 |
| 0 | $q_{0,6}$ | −4617585 | −1902772 |
| 0 | $Q_0(9)$ | 8981276 | 1587158410 |
| 0 | $Q_0(25)$ | −4273146283 | 67068261 |
| 0 | $Q_0(36)$ | −8679727123 | −1451921534 |
| 2 | $q_{2,2}$ | −352996382 | −100379118 |
| 2 | $q_{2,4}$ | −10014621 | 5313930 |
| 2 | $Q_2(36)$ | −615608274 | −6992112 |

For $d=9$ the constant and quadratic coefficients have opposite
signs, so $Q_9$ has a unique positive zero. It lies in $(2,21)$.
The sign is negative before the zero and positive after it. Indeed
$$
\begin{aligned}
 3 Q_9(2)&\le -2\cdot2834895+4160158-6\cdot76717<0,\\
 9 Q_9(21)&\ge -4\cdot10343439+5\cdot15345031-180\cdot175739>0 .
\end{aligned}
$$
For $d=0$ the sign sequence is reversed. The unique positive
zero lies in $(9,26)$, since
$$
 11 Q_0(26)\le 10\cdot67068261-1451921534+110\cdot4617585<0 .
$$
These interpolations subtract $(s-a)(b-s)q_{d,6}$ from the
chord between $s=a$ and $s=b$. In particular all four placements
in orbit 9 together give a positive value for integer ranks at
least five. All nine placements in orbit 0 together give a negative
value for integer ranks at least six and a positive value at
ranks two and three.

For $d=2,4$ the sixth-power column is identically zero.
Thus $Q_2$ is strictly negative on $[0,37]$, since its constant
is negative and $Q_2(37)\le-6992112+5313930<0$.
In particular the integrated orbit polynomials span at least
two dimensions, since $Q_2\ne0$ and $q_{9,6}\ne0$.


## The full core and the planar sum

The orbit $d=3$ on its own accounts for 27 placements.
The following bounds use all 26,025,729 merged rows across
the five orbits. The last three entries come from the separate
[rank certificate for core one](rank_prices.json).
Write $Q$ for the sum on core three and $P$ for the polynomial
on core one, in identical units.

| Quantity | Lower | Upper |
|---|---:|---:|
| $q_{3,4}$ | −113466829 | −23973634 |
| $q_{3,6}$ | −3958539 | −1429392 |
| $Q_3(4)$ | −1281962586 | −184487371 |
| $[s]Q$ | −263748802 | 17696512 |
| $[s^2]Q$ | −8499406 | −3156426 |
| $Q(16)$ | −5539125771 | 407324134 |
| $Q(25)$ | −10788635565 | −858638961 |
| $[s]P$ | −26037737 | 17411178 |
| $P(16)$ | −878642392 | 147592975 |
| $P(22)$ | −1456873055 | 36016965 |

Thus $Q_3(s)<0$ for every $s\ge4$. To control the whole core,
interpolate as a function of **squared** argument. For a
quadratic $H$ and $a\le s\le b$ with $a>0$ one has
$$
 (b^2-a^2)H(s)=(b^2-s^2)H(a)+(s^2-a^2)H(b)
                   +(b-a)(b-s)(s-a)[s]H .
$$
Every multiplier on the right is nonnegative. Use $(a,b)=(16,25)$
for $Q$ and $(16,22)$ for $P$. The displayed upper endpoints give
$$
\begin{aligned}
 Q(971/50)&\le -3385557647/102500,\\
 (P+Q)(1001/50)&\le -5096082727337/11685000 .
\end{aligned}
$$
For $s\ge19$ both functions in this display are strictly decreasing.
Indeed $Q'(s)\le17696512-38\cdot3156426<0$ and
$P'(s)\le17411178-38\cdot732662<0$. Hence all 58 placements
together are strictly negative for $n^2\ge971/50$, and the full
75-placement planar sum is strictly negative for $n^2\ge1001/50$.
In particular both conclusions hold for all integer ranks at least
five. The bounds on $Q(16)$ leave the core sign at rank four open.

To replay after [creating the five streams](triangle_merge.md),
use their common folder, here denoted by `/tmp/marked`.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B triangle_prices.py /tmp/marked | cmp - triangle_prices.json
~~~
