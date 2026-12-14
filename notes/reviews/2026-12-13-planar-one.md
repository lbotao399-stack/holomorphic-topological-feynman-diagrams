# A second sewing of the one-form axis test

[One-form comparison](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/one.md) ·
[Check](2026-12-13-planar-one.py) ·
[Receipt](2026-12-13-planar-one.json)

I repeated the one-form mixed bracket on the ten coordinate waves.
The inputs are the [strict primitive coefficients](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/ward.json),
the previously integrated five shape coefficients and the separate
[cycle values](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/detectors.json).
The script uses the same serial numbering and seed for the orbit
list. It reproduces the integer draws with NumPy, assigns the
momentum lists directly, and evaluates the ordered determinants
without the production atom tables.

For the four-vector subsets I evaluated the determinant current
against all five coordinate covectors. For the six-vector subsets
I instead evaluated the first argument of the outer current on the
five coordinate vectors. These two operations give the insertions
into the primitive. Among $126+84=210$ possible subsets, only
three give nonzero insertions. For each I evaluated all
$67\cdot 6!$ signed products in the chosen column list.
Each sign is the parity of permuting six vectors. The two minors
are taken in permuted order, including the potential after the
momenta. I computed the shuffle signs separately by inversion
count in the concatenated list of subset and complement.

| Vector positions, from zero | Shuffle | Serial numbers with nonzero value | Values |
|---|---:|---|---|
| 0, 1, 2, 3 | $+1$ | none | |
| 0, 1, 4, 6 | $-1$ | 10, 21, 37, 56 | $1,-1,1,-1$ |
| 0, 3, 4, 5, 6, 7 | $+1$ | 10, 21, 37, 56 | $-1,1,-1,1$ |

With the strict coefficients the two rows give
$\pm(-2-27+6+23)/60=0$ separately. The graph value from the
[five integrals](../../explore/sugra-11d-qme/collaboration/five_theta/README.md)
after the unrooted heat convention is $73/35424829440$.
The determinant with the cycle restriction is therefore
$$
 \frac{73}{35424829440}\,3483648=\frac{657}{91520}.
$$

## Check of the intermediate form counts

I also checked the signs of the [minor transfer](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/minors.md).
Use its ordering of the planar labels before the six transverse
ones. At the $k$th step the changed planar form has $k$ preceding
odd arguments. The $t$th selected transverse vector has $k+t-1$.
The vector variation at the latter gives
$$
 q_s\wedge(-\iota_{v_s}\iota_{b_k}\omega)
 =q_s\wedge\iota_{b_k}(q_s\wedge c_s)=q_s(b_k)q_s\wedge c_s .
$$
Consequently, after moving the planar term across the equality,
the transverse coefficients have signs $(-1)^t$.
Expanding the minor in its last column contributes $(-1)^k$
relative to that sum. Multiplication over the steps gives
$(-1)^{k(k+1)/2}$. The transverse shift in a planar momentum
cannot contribute since it would require four transverse directions.

For the first separating input the transverse matrix has second trace
$-2(s_1+s_3+s_4)(s_2+s_5+s_6)$ and zero third trace. Its cube gives
$-8(3!)^2=-288$. The second input gives $3^2(2!)^3=72$ from
the square of the third trace and zero second trace. The initial
minors all equal one. This checks the signs and separation of
the three intermediate counts. Along with the [nine-form replay](2026-12-13-planar-nine-theta.md),
the two representatives are distinguished on each separate form
count. The coordinate waves have nonzero chain boundary, so this
test does not distinguish classes in cohomology.

~~~sh
python3 -B 2026-12-13-planar-one.py | cmp - 2026-12-13-planar-one.json
~~~
