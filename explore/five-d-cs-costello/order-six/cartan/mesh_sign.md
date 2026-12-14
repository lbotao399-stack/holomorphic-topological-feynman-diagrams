# Strict sign of the full six-vertex period and four real phases

Here $T_6(1)$ has the normalization in the
[triangle formula](../planar/triangle/README.md).
For the original 97 supported disks, the following bounds hold.
$$
 \boxed{\begin{aligned}
   10^{20} T_6(1)&<-15571523528249,\\
   10^{20} k_6^{\rm top}&<-11382403112208843,\\
   10^{20} k_7^{\rm top}&<-2560155919264650.
 \end{aligned}}
$$
The first strict sign strengthens the
[separate positive-part estimate](riesz.md). It applies to the original
integrated sum even though 23 elementary densities have both signs.

## The six positive parts

Merge the 52 elementary disks as in [the network construction](mesh_total.md).
On every resulting positive term use the
[geometric star bound](star_bl.md), allowing also the
[log-ratio bound](affinity.md) and the original arithmetic-geometric
mean. We may drop the negative coefficients here because their scalar
integrals are positive. Integral convergence follows from the orbit
argument in the network construction.

| Network | Disks | Positive coefficients | Negative coefficients | Upper bound on $10^{14}$ times the positive sum |
|---:|---:|---:|---:|---:|
| 0 |12|905607|5488954|2356174|
| 1 |1|69342|2039461|34844|
| 2 |12|757667|9032963|2354885|
| 3 |6|592696|6599132|1206579|
| 4 |15|1799573|18486735|2634119|
| 5 |6|1119801|6338929|1223635|

The final column sums to $9810236$. For the precise bound, keep
the sum of the original upward-rounded integers in units
$1/(2^{96}512\pi^3)$, as in the
[power and mantissa rule](riesz.md). This gives
$$
 T_6(1)<
 \frac{123389274568110439555860493}{2^{96}512\pi^3}
              -\frac{25381732263765}{10^{20}}.
$$
The subtracted term is the [separate 45-disk bound](height_upper.md).
There is no further subtraction of negative elementary periods.
Use the interval for $\pi$ with lower and upper numerators
$314159265358979323846$ and $314159265358979323847$ over $10^{20}$.
The script verifies it by alternating series for
$16\arctan(1/5)-4\arctan(1/239)$, which is $\pi$ by double-angle
addition and the angles' ranges.

The two coefficient bounds follow by the
[phase relation](../planar/README.md) and the exact formula
$$
 \begin{aligned}
 k_6^{\rm top}&=T_6(1)/6-\frac{3261482016059593}{1482902733312000000}
                 +\frac{101866583257931}{482061079019520000}\pi^2,\\
 k_7^{\rm top}&=k_6^{\rm top}+\frac{50851}{40824000}
                          -\frac{130727}{1114767360}\pi^2.
 \end{aligned}
$$
Both combined coefficients of $\pi^2$ are positive.

## Minimal positive phase formula through order seven

Take the sign $b=i/2$ in the planar phase convention. Write
$A(z)=e^{-iz/2}F(z)$. This has no odd coefficients.
Through order seven it is the characteristic function of a symmetric
positive measure on **four distinct real nodes**, and fewer nodes
cannot work. This is a truncated statement only.

To see it set $m_{2j}=(-1)^j(2j)![z^{2j}]A$ and $m_{2j+1}=0$.
Write $a_{2j}=[z^{2j}]A$. Direct multiplication gives
$$
 m_0=1,\quad a_2=-1/40,\quad
 a_4=k_4^{\rm top}+a_2/8-1/384,\quad
 a_6=k_6^{\rm top}+a_4/8-a_2/384+1/46080,
$$
where $k_4^{\rm top}=4216/212625-130727\pi^2/92897280$.
Now $m_2=1/20$ and the same [rational bounds](mesh_sign.json) give
$$
 10^{20}(m_4-m_2^2)>255092905853641764,\qquad
 10^{20}(m_2m_6-m_4^2)>10403756523779 .
$$
Let $u_1,u_2$ be the roots in increasing order of
$$
 (m_4-m_2^2)u^2-(m_6-m_2m_4)u+(m_2m_6-m_4^2).
$$
Its values at zero and infinity are positive, while at $m_2$
it is $-(m_4-m_2^2)^2$. Thus $0<u_1<m_2<u_2$.
Set $w_1=(u_2-m_2)/(u_2-u_1)$ and $w_2=1-w_1$.
The two-point rule with these weights reproduces $1,m_2,m_4,m_6$
by the quadratic recurrence. Consequently
$$
 F(z)=\sum_{j=1}^2 \frac{w_j}{2}
      \left(e^{i(1/2+\sqrt{u_j})z}+e^{i(1/2-\sqrt{u_j})z}\right)
                                    \pmod {z^8}.
$$
The Hankel matrix $(m_{r+s})_{0\le r,s\le3}$ has the two displayed
positive determinants as its even and odd blocks, and hence rank four.
Each individual phase supplies a rank-one summand after centering,
which proves minimality. For the other sign of $b$ conjugate the
formula.

## Replay

With the [merged inputs](mesh_total.json) already prepared, run

~~~sh
python3 -B star_bl.py /tmp/elementary | cmp - star_bl.json
python3 -B mesh_sign.py | cmp - mesh_sign.json
~~~

The [pricing record](star_bl.json) includes the input digests.
The [summary script](mesh_sign.py) verifies the graph keys, hashes
and positive counts and performs the sign and moment computations.
The old cut estimate is an input theorem. To price selected
networks only append `--only` and their numbers to the first
Python command.
