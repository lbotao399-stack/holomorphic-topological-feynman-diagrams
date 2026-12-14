# Separating the signs of the twelve marked disks

All twelve marked [disk values](disk_map.md) have strict
**individual** signs. The signs of the two singletons are
$T[1150]<0$ and $T[873]>0$. For every pair $(i,j)$ below let
$R$ denote the last column. Then
$$
 \boxed{\displaystyle
  \frac{1-R}{2}<\frac{T[i]}{T[i]+T[j]}<\frac{1+R}{2}.}
$$
The same inequality holds for $T[j]$. In particular the five
pair enclosures in [the table of whole periods](disk_map.md)
give separate enclosures by these two factors. The inequalities
hold even at fixed positive core lengths after the triangle and
mark positions are integrated.

| Trivalent index | $i$ | $j$ | Both signs | Nonzero difference coefficients | $R$ |
|---:|---:|---:|:---:|---:|---:|
|97|1000|1782|−|1,379,265|$37/279$|
|204|592|1468|−|1,610,091|$37/279$|
|286|590|1466|−|1,443,470|$37/279$|
|292|1147|1384|−|1,210,597|$7/66$|
|295|549|2002|+|291,244|$37/279$|

## The missing odd moment

Use the [actual one-corner velocities](disk_map.md#matching-forms-with-their-signs).
For the three cyclic edges of the triangle take each velocity's
bracket against the unique interior mark momentum. Normalize by
the nonzero bracket of the first edge in the pair sum. In every
pair the sum has entries $(1,1,0)$ and the two disks have
$(1,0,0),(0,1,0)$ in one order or the other. These are the
[exact tests](disk_split.json) in the original directed labels.
No assumption of equality of the two values is needed.

Use the [three sector formula](star.md#terms-with-three-flags)
with the third flag absent. The two sectors divided by $\pi\sqrt T$
are $m(x)=\sqrt x-x$ and $m(1-x)$, with $T$ the distinguished
total length. In (3) there $A=B$ and $Q-P$ is minus the mark
momentum. Consequently the two disk multipliers before the
common factor are $2m(x)+m(1-x)$ and $m(x)+2m(1-x)$.
Thus to form the difference in the
[marked position calculation](fractions5.md#the-149-marked-triangles)
leave the entire signed constant unchanged and replace the weight
$m(x)+m(1-x)$ by
$$
                         \frac{m(x)-m(1-x)}{3},
$$
up to a sign. Reversing the distinguished path also interchanges
the two weights and only affects that sign.

The first five moments, starting at degree zero, are
$$
                 0,\quad -1/90,\quad -1/90,\quad
                     -37/3780,\quad -8/945 .
$$
For example integrate $x^{k+1/2}$ and $x^k(1-x)^{1/2}$ using
$2/(2k+3)$ and $(2/3)\prod_{r=1}^k2r/(2r+3)$ respectively.
With $b^2=11/84$, the two nodes $1/2-b,1/2+b$ with weights
$1/(180b),-1/(180b)$ give exactly these moments. This suffices
since the position degree is at most four.

## Integer proof

Use the [cube reconstruction](cube_sign.md#exhaustive-interpolation-and-uniqueness)
and the [triangle core](triangle_sign.md) in their own edge
orders. Neither the pole argument nor the length and position
degree estimates uses symmetry of the distinguished weight.
After removing the three marked lengths, the difference numerator
has degree 22, individual degrees at most four, and integer
coefficients upon multiplication by
$D_-=32\cdot60^2\cdot3780$. For the sum the multiplier is
$D_+=32\cdot60^2\cdot13860$. The absolute weight integral used
for the grid bound is below one by $m\ge0$.

Run all $5^{11}$ length samples for each of
$$
 281474976710563,\quad281474976710399,\quad281474976710107.
$$
The [replay](disk_split.py) checks primality and all position
moments in each field. It reuses the symbolic determinant,
replacing just the distinguished node weights and skipping its
zero-weight midpoint. Each interpolated residue table gives the
same signed integer candidate with magnitudes below $2^{47}$.
On the full grid the true cleared values have magnitude at most
$$
        D_-\,\frac{3}{16}\,512\cdot3\,(384\cdot5^5)^5,
$$
by the original determinant and current bounds. Adding the
candidate bound $2^{47}5^{33}$ stays below the product of the
three primes. This proves exact equality throughout the grid and
then of the polynomials.

Compare the cleared difference coefficients $u$ against the
[already signed sums](holder.md#support-and-sign) with cleared
coefficients $v$. The difference support lies inside the sum
support. The largest ratio $11|u|/(3|v|)$, restoring the two
denominators, is exactly the listed $R$ in each row. The sum
support is strictly larger in every case. Thus the triangle
inequality on positive lengths gives strict domination by $R$
times the magnitude of the sum. Integration preserves strictness,
proving the result.

## Replay

Use the [trivalent](soft.md#explicit-six-loop-formula) and
[folded](fold.md) streams with the coefficient caches generated
in [cube](cube_sign.md#replay) and [triangle](triangle_sign.md#replay)
order. A second run may add the option **--cached** to check the
saved difference streams against their hashes.

~~~sh
OMP_NUM_THREADS=1 python3 -B disk_split.py /tmp/cartan-six.jsonl /tmp/fold.jsonl /tmp/cube /tmp/triangle /tmp/split | cmp - disk_split.json
~~~
