# A second moment calculation for the nine-form graph

I checked the [second transverse test](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/theta.md)
at both planar momenta $(2,3)$ and $(2,4)$. I used the original
local Wick tensors and antisymmetric path multiplication. The
integration below uses ordered interior times and homogeneous
conductance polynomials. The determinant, odd-derivative and
scalar checks are separate from the path multiplication.

## Signs and support

There are $2\cdot 7=14$ odd vector slots at the seven vertices
with a single one-form letter. Thirteen differentiate along edges.
The remaining vector has polarization $-e_1$. Its placement does
not require any permutation among external odd letters. For each
graph, enumerate the $2^{13}$ orientations and retain those giving
two or zero outgoing vector slots at each endpoint and exactly
one interior vertex with a single outgoing slot. Each of the ten
possible interior choices gives four flows. For each flow and
all $2^7$ choices of local vector ordering, physically remove
the odd letters by left derivatives in descending edge order.
The product of the local signs and the signature of the vertex
list of tails agrees in all $5\cdot10\cdot4\cdot128=25600$
cases. Each cubic one-form endpoint or interior vertex retains
its factor $1/6$ before collecting its ordered words.

In the ten-column determinant the two copies of each transverse
wave must be on distinct paths. The row permutation
$(0,1,5,6,2,7,3,8,4,9)$ has nine inversions.
After sorting columns stably by label, the three transverse
diagonal blocks have determinant $+1$ on distinct paths.
The corrected third planar form momentum changes only entries
below the planar diagonal block. This gives precisely the minus
of the sorted four-row minor times the column permutation sign.

I also applied full integer elimination with the conserving
correction for all $10!/8$ words on every graph in each frame,
using the full determinant utility of the original pointwise
control. All $4536000$ determinants agree with the block rule.
The counts below are per frame. Grouping holds the four planar
labels in place, then sums over the six transverse labels. The
counts in the last column are also the counts of nonzero
polynomial transfers.

| Shape | Nonzero determinants | Groups supporting a nonzero determinant |
|---|---:|---:|
| 166 | 86400 | 2400 |
| 256 | 86400 | 2400 |
| 346 | 86400 | 2400 |
| 355 | 138240 | 3552 |
| 445 | 155520 | 3888 |

The volume count is exact. The ten determinant momenta,
seven single derivatives and ten cubic derivative slots give
$27$ momentum powers. There are also nine potentials and one
contravariant vector. Thus $(27+9-1)/5=7$ volume factors require
$21$ transverse covectors. The nine transverse potentials and
six transverse momenta doubled by the determinant and
[local longitudinal identity](../../explore/sugra-11d-qme/collaboration/gamma_ward.md)
already supply $21$. This justifies omitting the transverse
initial currents in the local polynomial after retaining the
individual first power at each transverse insertion.

## Ordered-time moments

Use the [same current orientations and measure](../../explore/sugra-11d-qme/collaboration/endpoint_moment.md).
On a path of length $d+1$, take the $d$ interior momenta in
order. The path mean is their weighted sum with coefficients
$1>t_1>\cdots>t_d>0$, the ordered tail sums of the resistance
fractions. These have constant density $d!$. Conditional on
$t_1$, the remaining times divided by $t_1$ have the law for
$d-1$ points. Also $\mathbb E(t_1^h)=d/(d+h)$.

For the path mean $(m_x,m_y)$ write
$F_d(x,y)=(d+1)_{x+y}\mathbb E(m_x^x m_y^y)$, where
$(a)_b=a(a+1)\cdots(a+b-1)$ and $(a)_0=1$. For the first
momentum $(u,v)$ the conditional law gives
$$
F_d(x,y)=
\sum_{i=0}^{x}\sum_{j=0}^{y}
\binom xi\binom yj u^{x-i}v^{y-j}
(d+i+j)_{x+y-i-j} F_{d-1}(i,j).
$$
Here the entry on the right uses the remaining momenta. At
$d=0$ only $F_0(0,0)=1$ is nonzero. A transverse label gives
$(u,v)=(0,0)$ and leaves the scaled entries unchanged while
raising $d$ by one.

For each path $P$ write its initial current as
$$
\ell_P=\sum_{R\ne P}(w_P m_R-w_R m_P).
$$
This makes degree $h$ exactly homogeneous in both the path
means and all three conductance fractions. For a monomial with
conductance powers $a_P$ and $\sum a_P=h$, the multiplier is
$$
\frac{\prod_P\prod_{j=0}^{a_P-1}(13-2n_P+2j)}
     {\prod_{j=0}^{h-1}(13+2j)} .
$$
Here $n_P$ is the path length. Multiply the means from the three
ordered-time recurrences, and restore the $2^3$ independent
labels on equal transverse pairs. The local longitudinal identity
leaves at most $7+10-9=8$ current powers. The fixed-width
arithmetic through that order runs with signed overflow traps.
The final sums use arbitrary precision.

## Absolute normalization

The scalar mass divided by $\pi$ is
$$
\frac{1}{2\pi\Gamma(13/2)}
 \prod_P\frac{\Gamma(13/2-n_P)}{(n_P-1)!}.
$$
The $1/2$ comes from the scalar kernel. The three factorials
are resistance simplex volumes. The symmetry order is twice
the product of factorials of repeated length multiplicities.
In increasing shape order the scalar denominators are
$158400,285120,332640,798336,997920$ and the symmetry orders
are $4,2,2,4,4$. All ten rational means and all ten weighted
values in the [receipt](2026-12-13-planar-nine-theta.json)
match. After symmetry and before heat the sums are
$$
 \frac{1292\pi}{6435},\qquad \frac{19057\pi}{19305}.
$$
The transverse matrix has three cyclic entries, each the sum
of two independent labels. The cubic trace squared thus gives
$3^2(2!)^3=72$. The planar factors are $2880,14160$.
Removing these factors, restoring the
[unrooted heat factor](../../explore/sugra-11d-qme/collaboration/five_theta/README.md#scope-of-the-coefficient)
and using the unit potential determinant gives in both frames
$$
 -\frac{323g^5\hbar^2}{1366386278400\,\pi^{10}} .
$$
Together with the [first test](2026-12-13-planar-nine.md)
this distinguishes two strict representatives. Both restrictions
admit boundaries on this family, so their independent values
cannot establish a nonzero obstruction class.

## Replay

Run from this directory with a C++17 compiler and GMP.

~~~sh
g++ -std=c++17 -O3 -ftrapv 2026-12-13-planar-nine-theta.cpp -lgmpxx -lgmp -o /tmp/n9alt
python3 -B 2026-12-13-planar-nine-theta.py /tmp/n9alt | cmp - 2026-12-13-planar-nine-theta.json
~~~
