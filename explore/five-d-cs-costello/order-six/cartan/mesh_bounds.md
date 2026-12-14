# Bounds from both signs and the minimal interval of four phases

Use the [six-vertex normalization](../planar/triangle/README.md)
and [phase convention](mesh_sign.md). For the full sum over 97 supported disks,
$$
\boxed{\begin{aligned}
 -394725144978078 &<10^{20}T_6(1)<-28059883980078,\\
 -11445595382450482 &<10^{20}k_6^{\rm top}<-11384484505617481,\\
 -2623348189506289 &<10^{20}k_7^{\rm top}<-2562237312673289 .
\end{aligned}}
$$
For $b=i/2$, all four phases in the order-seven formula are strictly
between zero and one. The smallest closed interval supporting a positive
phase formula through this order is determined below.

## Two disjoint decompositions of the same integral

All prices use the common factor $1/(512\pi^3)$ of the
[network reduction](mesh_total.md). For the lower bound drop
all positive monomials after orbit collection, except that we keep
[the exact value](disk_map.md) of disk 1385 in its entirety. In
the list of cut networks it occupies network 3 alone. The estimates
on negative magnitudes by the [gamma integral bound](affinity.md) give
$$
 T_6(1)>
 T[1385]-\frac{
 2321799033053951599410004126+2604795954025901774793608246
 }{2^{96}512\pi^3}.
$$
The two integers are the sums from the [52 elementary disks](affinity.json)
and [the other 44 disks](affinity_cuts.json), respectively. Upward
rounding at the elementary integrals remains valid after summation.
The inequality is strict because the elementary sum does have
positive monomials. No sign assumption on the original elementary
densities is required.

For the upper bound use the 52 elementary disks and the following
23 cuts together. They are the negative disks in the
[height list](height.json), distinct from the 12 disks in the
[marked subtotal](holder.md), the eight positive disks in the
[cut upper bound](height_upper.md), and the two disks 1055, 1385.
In the [23-disk collection](mesh_extra.json) the same orbit
reduction leaves 27,467,181 negative terms and zero positive terms.
The [elementary positive price](star_bl.json) is upward in units
$2^{-96}$, while the [elementary negative](beta_merge.json)
and [23 cut negative](beta_extra.json) magnitudes are downward in
units $2^{-112}$ by the [product beta estimates](beta_merge.md).
In the finer units the upper numerator on these 75 disks is
$$
\begin{aligned}
 &2^{16}\cdot123389274568110439555860493\\
 &\quad-7641039984207564042326387597328
       -2638211753675845852166061644704\\
 &=-2192812239787724127759575972784.
\end{aligned}
$$
Keep only the 12 and eight terms of the previous cut upper
bound, then add the [three-cut bound](three_lower.md)
and the exact answer for disk 1385. This gives
$$
 T_6(1)<T[1385]
 -\frac{2192812239787724127759575972784}{2^{112}512\pi^3}
 -\frac{219622050512641742485146905928}{10^{35}\pi^2}
 -\frac{116825872196}{10^{20}}.
$$
The final [integer intervals](mesh_bounds.json) use the rational
bounds for $\pi$ and the two coefficient formulas of
[the first sign estimate](mesh_sign.md). In particular both
inverse powers of $\pi$ in this upper estimate use the **upper**
endpoint for $\pi$.

## Strict support and uniqueness

Let $m_j$ be the centred moments and $u_1<u_2$ the squared
distances in the [four-phase rule](mesh_sign.md#minimal-positive-phase-formula-through-order-seven).
The moments through seven are fixed by the Taylor coefficients of
$F$ through that order. The coefficient of $\pi^2$ in $a_6$
is positive, since
$$
 \frac{101866583257931}{482061079019520000}>
 \frac{130727}{8\cdot92897280}.
$$
Thus for $m_6=-720a_6$ use both upper endpoints of $T_6(1)$
and $\pi$ for its lower bound, and both lower endpoints for its
upper bound. The rational computation gives
$$
\begin{aligned}
 52730447093430260&<10^{20}m_6<96730278413190147,\\
 10^{20}(m_4-m_2^2)&>255092905853641764,\\
 10^{20}(m_2m_6-m_4^2)&>85333919234754,\\
 10^{20}\big((1/4-m_2)(m_4/4-m_6)-(m_2/4-m_4)^2\big)&>359723820948344 .
\end{aligned}
$$
The last expression in parentheses is the value at $u=1/4$ of
$$
 (m_4-m_2^2)u^2-(m_6-m_2m_4)u+(m_2m_6-m_4^2).
$$
Since the value at $m_2=1/20$ is negative and the value at zero
is positive, $0<u_1<1/20<u_2<1/4$. Testing rational endpoints in
the same polynomial and using monotonicity in both variables of
$w_1=(u_2-m_2)/(u_2-u_1)$ gives
$$
 \begin{aligned}
 3200909524&<10^{12}u_1<36809093304,\\
 104508090491&<10^{12}u_2<243385422030,\\
 538047648455&<10^{12}w_1<936145119931 .
 \end{aligned}
$$
The four phases are $1/2\pm\sqrt{u_j}$, each with weight $w_j/2$,
where $w_2=1-w_1$.

In fact **every** positive phase measure reproducing these seven
orders has support reaching at least as far to each side. Write
$x$ for the phase minus $1/2$ and $r=\sqrt{u_2}$. Take the cubic
$p(x)=(x+r)(x^2-u_1)$. In the four-node rule the ratio of the
integrals of $xp(x)^2$ and $p(x)^2$ equals $r$, since only the node
$r$ survives. Both integrals are fixed by the first seven orders,
and the denominator is strictly positive. Hence the right endpoint
of any supporting interval is at least $1/2+r$. Replacing $x$ by
$-x$ gives the left endpoint at most $1/2-r$. Equality of even one
endpoint forces support on the four prescribed nodes, since the
integral of $(r-x)p(x)^2$ or its reflection is then zero with
nonnegative integrand. Their weights are unique by the Vandermonde
equations. This proves sharpness without assuming the competing
measure is symmetric. It makes no assertion beyond order seven.

## Reproduction

After preparing the 97 [atlas](atlas.md) streams and the
[52 elementary networks](mesh_total.md), with the same directories,
run the following in this directory.

~~~sh
python3 -B mesh_total.py /tmp/direct /tmp/separate --cuts | cmp - mesh_cuts.json
python3 -B mesh_extra.py /tmp/direct /tmp/extras | cmp - mesh_extra.json
python3 -B affinity.py /tmp/elementary | cmp - affinity.json
python3 -B affinity.py /tmp/separate --cuts | cmp - affinity_cuts.json
python3 -B star_bl.py /tmp/elementary | cmp - star_bl.json
python3 -B beta_merge.py /tmp/elementary | cmp - beta_merge.json
python3 -B beta_extra.py /tmp/extras | cmp - beta_extra.json
python3 -B mesh_bounds.py | cmp - mesh_bounds.json
~~~

The [last script](mesh_bounds.py) needs only the receipts. It checks
that the two 97-disk decompositions use the stated label sets, matches
digests and signed counts at each price input, combines the integer
estimates, and isolates the roots by rational sign tests.
