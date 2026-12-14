# The three rank powers of the marked cube on one positive cone

Use the [marked five-loop integral](fold.md#five-loops-with-a-distinguished-square-root)
on core one with its 17 placements. The edge order is
$05,06,07,14,16,17,24,25,27,34,35,36$ starting at zero.
Write $U$ for the cotree sum of this graph. Keep the factor $\pi$
from integration of the marked position and leave the common
$1/(6\pi^3)$ outside. The three integrated rank coefficients on
this core are integrals of
$$
 \frac{\pi\sqrt{T_{11}}}{14370048000\,U(T)^{15/2}}
        \sum_k T^k (v_{k,2},v_{k,4},v_{k,6})
$$
with the original projective measure. This statement permutes
integration variables separately for each monomial. The merged
density is one representative of the integrals.

## One extraction per placement

For each placement let $M$ be the three marked indices and $d$
the distinguished one. In the notation of [the folded rule](fold.md)
set
$$
 w_j=288\frac{[3w_{a,j}+w_{c,j},p]}{16\,\text{signed denominator}}
 \quad(j=2,4,6).
$$
The three numbers are integers. Remove $\pi\sqrt{T_d}\prod_{i\in M}T_i$
and take the common, signed position numerator with the above
bracket divided by sixteen times the signed denominator set to
one. Multiply this numerator by $D=60^2\cdot13860=49896000$.
Call the resulting polynomial $Q$. Thus before permutations
the three numerator polynomials are
$(w_2,w_4,w_6)Q\prod_{i\in M}T_i$, with common denominator $288D$.
In particular the sign from the cycle and position conventions is
in $Q$. The [reference generator](cube_sign.py) uses a normalization
option to replace its old scalar by $1/32$ while retaining its
denominator $32D$.

The [degree and denominator proof](cube_sign.md#two-integer-polynomials)
holds without change. In particular $Q$ has integral coefficients,
total degree 22 and degree at most four in each length. The same
three nodes per position integrate exactly through the required
powers. The [script](cube_rank.py) also checks all three signed
coefficients at unit lengths by [direct polynomial integration](fold.py),
and compares their residues modulo $1000000007$ at
$T_i=(i+1)^2$ before changing variables.

## A coefficient bound from the complex unit torus

Two primes suffice to recover all these integer coefficients.
The following gives a dimension-independent way of avoiding the
large growth of the degree-22 polynomial on a positive grid.

Let $C$ be the five-row cycle matrix. Put
$H=(CC^{\mathsf T})^{-1/2}C$, so $HH^{\mathsf T}=1$.
For complex lengths of absolute value one, let
$B=H\operatorname{diag}(T)H^{\mathsf T}$. Then
$U=U(1)\det B$ with $U(1)=384$. At nonsingular points write
$B=V\operatorname{diag}(s_i)V^{\mathsf T}$ with $V$ unitary
and $0<s_i\le1$. Indeed $B$ is a contraction. To see the
factorization, the real-linear operator $x\mapsto B\bar x$
is self-adjoint for the real part of the Hermitian product and
anticommutes with multiplication by $i$. Its positive eigenspace
has a real orthonormal basis which is also complex orthonormal,
since multiplication by $i$ sends it to the negative eigenspace.
These basis vectors are the columns of $V$.

In the determinant expansion of $Q$ the length dependence after
factoring out $U^5/T_{\rm section}$ enters through
$$
 K=H^{\mathsf T}B^{-1}H,\qquad
 I=(1-K\operatorname{diag}(T))F.
$$
Here $F$ is the length-averaged routing before the cycle correction,
at fixed positions. Keep all original cycle minors and the displayed
lengths fixed. In $B^{-1}$ alone replace the five inverse singular
values by $z_i^{-1}$. Multiply this expression by
$(\det V)^{10}\prod_i z_i^5$, replacing the factor $(\det B)^5$.

**Polynomiality in each $z_i$.** With the other variables fixed,
varying one inverse singular value amounts to adding a multiple
of $cc^{\mathsf T}$ to the original inverse metric. For
$G=C\operatorname{diag}(T)C^{\mathsf T}$ set $q=dG\,c$.
The differentials here are formal length arguments, held unchanged
as $z_i$ varies. Each such rank-one term in a holomorphic differential
uses one of the five entries of $q$, by the formula
$dF_{\rm cycle}+dG\,Y$ after clearing the two metric factors.
Each rank-one term in a curvature entry uses two entries of $q$.
The three position columns and the inserted flag are independent of
the inverse metric. Thus no exterior product can have degree more
than five in that inverse singular value. This argument uses the
[exterior expansion](poles.md) before collecting its determinants.
It needs no inverse relation with the modified variables. Integration
of the positions preserves polynomiality.

By the maximum modulus principle it now suffices to bound the
expression for $|z_i|=1$ before evaluating it at $z_i=s_i$.
Then the changed inverse is unitary and $K$ is a contraction.
Every pairing has magnitude at most one. For either momentum
coordinate the script checks the routing is bounded by one entrywise
and by two in Euclidean norm, using endpoint maxima on each
marked edge. Thus each current entry is bounded by three.
The determinant expansion has at most 824 signed summands,
each using seven currents and three products of two pairings.
The nonnegative position weights have total mass at most one.
Consequently, first on nonsingular points and then by continuity,
$$
     |Q|\le D\cdot384^5\cdot824\cdot3\cdot3^7.
$$
The same bound holds for each coefficient by integrating on the
unit torus. Twice this bound is less than the product of
$281474976710597$ and $281474976710591$. All interpolation
pivots at positive grid lengths from one to five are nonzero
modulo these primes, as in [the cube computation](cube_sign.md).
The two streams of balanced signed integer coefficients agree.
Their difference from the true coefficients is therefore zero
by the product bound.

## Restricting the interpolation grid

For any nonempty subset $S$ write $r(S)$ for the rank of its
cycle columns, equal to $|S|+1$ minus the number of components
after deletion. Set
$$
 b(S)=\min\big(4|S|,5r(S)-1-\lceil k/2\rceil\big),\qquad
 k=\max\big(5-r(S^c)-{\bf1}_{d\in S},\,
          |S|-1+|M\cap S|-2r(S)\big).
$$
The degree of $Q$ in $S$ is at most $b(S)$.
Indeed omit a differential in $S$ for the radial section and
scale all its lengths together. The four curvature columns with
the flag column $C_d$ must be a basis, giving the first lower
bound on their count in $S$. For the second, all remaining
length columns from $S$ and its marked position columns in the
holomorphic determinant lie in a space of dimension $2r(S)$.
Each pairing touching $S$ gains one inverse scaling power by
the [block inverse estimate](edge_poles.md). This proves the bound
using $U^5$ and the section divisor.

In particular each extracted monomial is separately integrable.
For every proper nonempty subset $S$ on each placement the
replay verifies
$$
 15r(S)-2\big(\min(22,b(S))+|S|+|M\cap S|\big)
            -{\bf1}_{d\in S}\ge1.
$$
These are precisely lower bounds on twice the positive
[sector gaps](cube_sector.md), after restoring the three marked
lengths and the distinguished square root.

Swap the selected section with edge 11 and set its length to
one. Impose these bounds on subsets of the first eleven variables.
They may also be tightened by inclusion or by the individual
bound four. Dropping any constraints simply enlarges the allowed
grid. The code keeps a subset of the resulting inequalities.
The resulting exponent set is closed under decreasing any index.
Take one grid evaluation for each allowed exponent $b$, setting
the lengths to $1+b_i$. The [interpolator](cube_sparse.cpp)
first takes forward differences of order $b_i$ divided by
$b_i!$ on each axis. This determines the coefficients in the
basis $\prod_i\prod_{j=1}^{b_i}(T_i-j)$ by the triangular
difference identities. The exponent set is closed under the
indices needed at every step. A second pass on all axes expands
these products into monomials. Homogeneity restores the section
exponent as 22 minus the other eleven. A full tensor grid yields
the same coefficients, since it contains the reduced grid.
The first placement was initially obtained with that larger rule.

## Orbit sum

Restore the three marked powers and swap the section back.
There are 48 vertex automorphisms, four carrying $d$ to edge
11. For each monomial choose the image exponent vector $k$
minimizing $\sum_i 16^i k_i$ among those four. This changes
neither $U$ nor the positive projective measure. The
[merger](cube_rank.cpp) adds the signed coefficients at identical
keys, without any orbit multiplier. The key is an unsigned
64-bit integer followed by three signed 64-bit coefficients
in rank order, all little-endian and sorted by key.
Each of the at most $17\cdot5^{11}$ incoming integers has magnitude
below $2^{47}$ by direct check. All weights are below $2^{16}$
in magnitude. Signed 128-bit arithmetic therefore suffices for
each sum. Conversion to 64 bits is checked individually.

~~~sh
OMP_NUM_THREADS=2 python3 -B cube_rank.py /tmp/fold.jsonl /tmp/marked --out /tmp/cube.zst | cmp - cube_rank.json
~~~

The input is the [folded stream](fold.md). With the seventeen
verified compressed placement streams already present, append
`--cached` for a short replay of their checks, hashes and merge.

## Verified counts

The [record](cube_rank.json) has 41,834,952 nonzero terms before
the orbit sum and 8,217,018 keys afterwards. The least doubled
sector gap is one. At all lengths one the three sums of integer
coefficients are
$$
 (-1774524285535518720,\ 77140963441704960,\ -2785751238574080).
$$

| Power | Negative coefficients | Positive coefficients |
|---:|---:|---:|
| 2 | 4,298,411 | 3,918,552 |
| 4 | 4,596,295 | 3,620,674 |
| 6 | 1,724,104 | 0 |

These are polynomial data. Both signs occur among the coefficients
of each of the two lower powers. The strict sign of the sixth-power
term agrees with the [separate computation](cube_sign.md).
