# The planar calculation at the fifth order

Use the [planar Hamiltonians](../rigidity.md#the-two-low-weights)
in the further twist. Each monomial $p^{h-i}q^i$ in the two plane
coordinates represents a vector field of Taylor order $h-1$.
Omit constants and give the monomial weight $h-2$.
Write $r$ for the sum of these weights. The planar cohomology is
absolute unless the linear vector fields $\mathfrak{sl}_2$ are
explicitly removed. Translations are retained throughout.

## Exterior chains

Use the relative complex. Omit the quadratic Hamiltonians, take
exterior products and divide by the linear Lie algebra action.
In each degree list the sorted words in $(h,i)$ of weight $r$.
At most two translations occur, so $h\le r+4$. For the diagonal
action a letter has weight $h-2i$. By complete reducibility the
coinvariants are the diagonal-weight-zero words modulo the image
of $q\partial_p$ from diagonal weight two. This map is injective.

Bracket two letters in positions $j<k$ starting at zero, with
sign $(-1)^{j+k}$, and move the bracket from the front into
sorted order with the exterior sign. The bracket is
$$
 \{p^{h-i}q^i,p^{l-u}q^u\}
   =(hu-li)p^{h+l-i-u-1}q^{i+u-1}.
$$
Drop constant and quadratic results. This computes the chain map
dual to the relative differential, up to its overall sign.

| $r$ | Relative chains | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | Dimension | 0 | 1 | 4 | 19 | 50 | 59 | 35 | 15 | 5 | 0 | 0 |
| 10 | Outgoing rank | 0 | 0 | 1 | 3 | 16 | 34 | 25 | 10 | 5 | 0 | 0 |
| 14 | Dimension | 0 | 1 | 7 | 48 | 172 | 307 | 322 | 232 | 113 | 25 | 0 |
| 14 | Outgoing rank | 0 | 0 | 1 | 6 | 42 | 130 | 177 | 145 | 87 | 25 | 0 |

The [elimination](planar.py) checks full column rank of every
lowering map modulo 1009. Its pivot minors are units in the
rationals with denominators prime to 1009. Hence the quotient
bases reduce correctly, and the boundary ranks are lower bounds
in characteristic zero. The adjacent ranks exhaust all dimensions
except $113-87-25=1$. The Euler characteristic at fourteen is
$-1$, forcing equality. The [opposite raising calculation](verify/check_relative.py)
obtains the same bounds with two primes.

For the absolute calculation filter by the number of slots outside
the linear algebra. The linear differential on each finite module
leaves its invariants times scalar $\mathfrak{sl}_2$ cohomology in
degrees zero and three. The induced differential is the relative
one since the bracket projected onto the linear algebra changes
the filtration by two. At $r=14$ only relative degree nine survives,
so no further differential is possible. Thus
$$
 H^n(\mathfrak{ham}_2)_{10}=0,\qquad
 \dim H^n(\mathfrak{ham}_2)_{14}
 =\begin{cases}1& n=9,12,\\0&\text{otherwise}.\end{cases}
$$
Here $\mathfrak{ham}_2$ is the Lie algebra of formal Hamiltonian
fields on the plane. At weight eighteen we need only $n\ge16$.
After removing the three linear fields the last two relative
dimensions in degrees twelve and thirteen are $9,1$ with boundary
of rank one. No higher degree occurs. This excludes every absolute
degree $n\ge16$.

There is also a direct test of the last absolute chain. At degree
sixteen take every Hamiltonian of degrees one through four and
two quintics. The top exterior factors are trivial representations.
The unique invariant pair of quintics, ordered by increasing
power of $p$, is
$$
 \sum_{\substack{0\le i\le2\\\mathrm{complementary\ quintic\ pairs}}}
 (-1)^i\binom5i p^i q^{5-i}\wedge p^{5-i}q^i .
$$
Only the pair $q^5,p^5$ can leave $p^5$ and the lower wedge with
$p^4$ missing while producing $p^3q^4$. The bracket
$\{p^4,q^5\}=20p^3q^4$ gives
[sorted coefficient $-20$](verify/check_orbit.log).
Linear insertion kills the linear action on homology. Thus no
top class survives.

## A representative with one list of polynomial degrees

The weight-fourteen relative class is the Metoki class
([Mikami](https://arxiv.org/abs/1407.4646)). For the
[frame test](cohomology.md#the-frame-test) the following representative
uses only degrees
$$
 (1,1,3,3,4,4,5,5,6).
$$
On slots of these degrees in this order denote the two linear
Hamiltonians by $L_1,L_2$, the cubics by $C_1,C_2$, the quartics
by $D_1,D_2$, the quintics by $E_1,E_2$ and the sextic by $S$.
Use the differential expression
$$
 T_j(A,B)=\sum_{\substack{0\le i\le j\\\mathrm{derivative\ distributions}}}
 (-1)^i\binom ji
 (\partial_p^{j-i}\partial_q^i A)(\partial_p^i\partial_q^{j-i}B).
$$
For every tuple $(i,j,k,h,m,n,c)$ of [`TERMS`](planar.py)
add
$$
 c\{L_1,L_2\}\,
 T_n\!\left(
  T_m\!\left(T_h(T_i(C_1,C_2),T_k(E_1,E_2)),S\right),
  T_j(D_1,D_2)\right).
$$
Each of $i,j,k$ is odd. Extend by alternation between the different
degrees and set every other profile to zero. The contractions use
only the planar Poisson tensor. On the ordered inputs
$$
 (p,q,p^3,p^2q,p^4,p^3q,p^3q^2,q^5,q^6)
$$
the value is $-5016895069519872000000$.
Of the 2987 weight-zero words, 666 give nonzero coefficients.
The [integer tests](planar.log) annihilate all 2874 lowering images
and the boundaries of all 542 diagonal-weight-zero ten-letter words.
Other weights vanish by invariance. Appending this row to the
degree-nine boundary increases rank from 87 to 88 modulo 1009.
Since the original rank is exactly 87 in characteristic zero, the
closed functional represents the nonzero class.

Run with Python and assertions enabled.

~~~sh
python3 -B planar.py | cmp - planar.log
for test in check_ham check_relative check_orbit
do
    python3 -B "verify/$test.py" | cmp - "verify/$test.log"
done
~~~

[Absolute check](verify/check_ham.log) ·
[relative check](verify/check_relative.log) ·
[base and last wedge](verify/check_orbit.log).
The checks in `verify/` are an independent AI calculation.
