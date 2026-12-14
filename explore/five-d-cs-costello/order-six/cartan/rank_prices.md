# Simultaneous bounds for the marked polynomial

Use the [integer numerator of the marked cube](cube_rank.md). We work
after all its signed placements are added and retain all three powers
of rank. Integer directions $(l_2,l_4,l_6)$ act on the three numerator
coefficients **before** estimating the integrals. This permits
cancellation between powers even for rows of opposite signs.
The normalization includes the factor $\pi$ from the marked
integration and omits the overall $1/(6\pi^3)$ of the fold.

## Two representations of one positive integral

In the order of [the trial moment calculation](gaussian.md), the
coordinates on the six-vertex dual graph can be read as follows.
Each entry represents one edge with the indicated endpoints.
All twelve positions, including the distinguished edge, stay in
the original order.

| Core | Dual edges in order | Number of spanning trees |
|---|---|---:|
| 1 | 02 01 12 34 14 13 35 25 23 45 05 04 | 384 |
| 3 | 02 01 12 34 14 13 35 25 23 03 05 04 | 336 |

For either row the spanning trees are precisely the five-edge
complements of spanning trees in the original graph. The
[driver](rank_prices.py) verifies the equality of the two sorted
lists by direct enumeration. Thus the cotree sum $U$ is a tree
determinant in exactly the same variables, with no inversion
of any lengths.

Write $d$ for the distinguished edge in this ordering. For a
merged exponent vector $k$ with $|k|=25$, use
$\alpha_i=k_i+1+\mathbf1_{i=d}/2$ and $q=15/2$. Their sums
satisfy $\sum_i\alpha_i=5q$. A single monomial contributes
the positive integral
$$
 F=\int U(T)^{-q}\prod_i T_i^{\alpha_i}\,d\log T ,
$$
where one positive length is fixed and the measure uses the
other eleven logarithms. Changing the fixed edge preserves this
integral by homogeneity. The absolute integrals are finite by
the upper estimate below, which certifies each reduction on
the given rows independently.

### Upper estimate

Apply the upper part of [the mesh bound (3)](riesz_mesh.md)
to the dual network with $h=5$. At each step allow both
[shape estimates](affinity.md) and the full
[geometric estimate](star_bl.md). The computation uses
the same directed tables as there. The proposed conductances
are the trial lengths below multiplied by $256$. For the
fixed-size effective-resistance subroutine only, add a seventh
vertex of degree one joined to vertex zero. The new edge carries
no current between any pair of the other six vertices, and
only the six-vertex graph enters the exponent calculation.
All tests on shortcut sums, strict powers and triangle remainders
use the exponents themselves, independent of the conductance
heuristic.

With $M=65536$ let $z$ be the upper integer for $M\log_2 F$.
Write $z=vM+r$, $0\le r<M$. Taking the tabulated upper
integer for $2^{48+r/M}$, shifting by $112+v-48$ bits and
rounding upward gives an upper bound on $2^{112}F$.

### Lower estimate

We improve the [Gaussian test](gaussian.md#trial-measures)
by the [Hölder cancellation](signed1196.md) in eleven variables.
For positive trial lengths $t$ put $T_i=t_i e^{x_i}$ and fix
$x_{11}=0$. For each cotree $C$ let $u_C$ be the first eleven
components of its indicator minus $\alpha/q$. Use
$$
 Z(x)=\sum_C t^C \exp(u_C^\mathsf T x).
$$
Thus $F=\prod t_i^{\alpha_i}\int Z(x)^{-q}\,dx$. Take a lower
triangular matrix $B$ with positive diagonal and a vector $b$
of length eleven. Set $y=\sqrt q\,B^{-1}(x+b/15)$ and
$G(x)=Z(x)\exp(-\|y\|^2/2)$. Hölder gives
$$
 \int Z^{-q}
 \ \ge\
 \frac{\big(\int e^{-q\|y\|^2/(2(q+1))} dx\big)^{q+1}}
 {(\int G\,dx)^q}.
$$
The numerator integrates a Gaussian of covariance
$(1+1/q)BB^\mathsf T/q$. Completing the square in the denominator
gives
$$
 F \ \ge\
 (2\pi/q)^{11/2}(17/15)^{187/4}
 \det B\ \prod_i t_i^{\alpha_i}
 \left[\sum_C t^C
  \exp\left(\frac{\|B^\mathsf T u_C\|^2-b^\mathsf T u_C}{15}\right)
 \right]^{-q}.
$$
Relative to the entropy bound the gain at every fixed trial is
$((17/15)^{17/2}/e)^{11/2}>1.42$.
For example this follows by squaring twice and using
$e<271829/100000$ from its factorial series.

Use the existing integer verifier with its $d$ set to $b$.
In squared units $2^{224}$ its prefactor for a unit coefficient is
$$
 2^{224+24\cdot15-12\cdot22}
 (4\pi/15)^{11} (17/15)^{187/2}.
$$
Round the last factor down on the $2^{-128}$ lattice by integer
square root and bound $\pi$ below by the same alternating sums as
in the Gaussian calculation. The scale absorbs the $2^{24}$
exponential table and the $2^{12}$ denominator of each diagonal
entry. All the original verifier limits on $2\alpha_i$, the
trial matrix, shifts and lengths are unchanged.

### Assembly

For each signed integer coefficient in a tested direction, the
[accumulator](rank_prices.cpp) records its magnitude times the
two integer bounds, separately for positive and negative signs.
The inner products use a signed 128-bit accumulator, sufficient
for three products of signed 32-bit and 64-bit integers. The
weighted bounds and final sums use unrestricted integers.
If these four totals in record order are $A,B,C,D$, the signed
answer in units of $\pi/(14370048000\cdot2^{112})$ is between
$A-D$ and $C-B$.


## Which reductions enter

No search decision changes either inequality. For each record the
[integer routine](rank_prices.cpp) uses the first successful
deletion order proposed by the Riesz engine in its quick mode.
For the cube we spend additional effort on the rows that
contribute positively at rank five. On such a row, recognized
by $v_{k,2}+25v_{k,4}+625v_{k,6}>0$, take the smallest of
all successful proposals from the electrical choice of splits
and the first successful proposal from the product choice.
In every case a failure of the initial proposal permits fallback
to a product split with cut repair. An unresolved upper estimate
aborts the calculation. The full row counts and SHA-256 hashes
are tested against the input records.


## Strict sign of the full cube on a half-line

Write the integrated polynomial as $\pi n^2 Q(n^2)/10^{12}$,
where $n$ is the rank and $Q(s)=q_2+s q_4+s^2 q_6$.
This rescaling gives the following integer enclosures for
**all seventeen placements together**. The [exact output](rank_prices.json)
uses every one of the 8,217,018 rows, with no failed trial.
The entries in the last two columns are rounded outward.

| Quantity | Tested direction | Lower | Upper |
|---|---|---:|---:|
| $q_2$ | $(1,0,0)$ | −201091403 | 324470936 |
| $q_4$ | $(0,1,0)$ | −26037737 | 17411178 |
| $q_6$ | $(0,0,1)$ | −2065791 | −732662 |
| $Q(23)$ | $(1,23,529)$ | −1568043488 | 12630448 |
| $Q(24)$ | $(1,24,576)$ | −1683856104 | −11710794 |
| $Q(25)$ | $(1,25,625)$ | −1803709940 | −37607721 |
| $Q'(25)$ | $(0,1,50)$ | −124734458 | −23814759 |

In particular every integer rank $n\ge5$ gives a strictly
negative value. For $u=n^2-25\ge0$ we have the quantitative bound
$$
 Q(25+u)\le -37607721-23814759 u-732662 u^2.
$$
The sign holds already for $n^2\ge1177/50$. Indeed
$$
 \begin{aligned}
 2500 Q(1177/50)
 &=50(23Q(23)+27Q(24))-23\cdot27q_6\\
 &\le 50(23\cdot12630448-27\cdot11710794)+23\cdot27\cdot2065791\\
 &=-1700489,\\
 25 Q'(1177/50)&\le -25\cdot23814759+73\cdot2065791<0 .
 \end{aligned}
$$
These intervals leave the individual signs of $q_2,q_4$ open.
They refer only to the cube contribution. Restoring the
positive factor $1/(6\pi^3)$ preserves all strict signs.

Generate the merged stream by the [cube command](cube_rank.md#orbit-sum)
and run from this directory.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B rank_prices.py /tmp/cube.zst | cmp - rank_prices.json
~~~
