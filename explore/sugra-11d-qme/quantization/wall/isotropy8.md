# Seven currents at determinant order eight

Use the [integrated vector complex](isotropy.md) with seven symmetric closed two-form arguments, positive scalar and vector jets, and $40+j$ holomorphic derivatives at vector degree $j$, including two per form. Its cohomology vanishes through degree two for four scalar arguments and through degree one for six scalar arguments. This holds before projecting the labelled scalars to any permutation symmetry.

In fact the [frame and support calculation](isotropy.md#the-stabilizer-of-a-constant-form) with determinant exponent $n$ and $w$ forms has
$$
 P=10n-5w,\qquad P+5w=10n,\qquad P+w=10n-4w.
$$
After integrating by parts off one scalar, take $h$ horizontal and $r$ vertical stabilizer ghosts. The surviving vertical derivative count on the other scalar slots is $n+r$. Hence the horizontal degree in Hamiltonian functions and all other scalar arguments is
$$
 (5n-2w+h+r)-(n+r)+h=2(2n-w+h).
$$
Only $2n-w$ enters the horizontal complexes. One splits the scalar functions by vertical order and then by zero or positive horizontal order. The number of copies depends on the vertical orders. Each individual complex is the same one used in the [additional scalar calculation](isotropy7.md).

For $n=8,w=7$ the edge count is $9+h$, exactly as at $n=7,w=5$. Thus the [six-scalar calculation](isotropy5.log) gives the required result through degree one. For the four-scalar calculation run [isotropy.cpp](isotropy.cpp) with argument `eight`. The [ranks modulo 1009](isotropy8.log) give the following lower bounds on rational ranks.

| $h$ | $r$ | Source | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 0 | 0 | 55 | 0 | 55 |
| 1 | 0 | 2502 | 55 | 2447 |
| 2 | 0 | 50185 | 2447 | 47738 |
| 0 | 1 | 1947 | 0 | 1947 |
| 1 | 1 | 65995 | 1947 | 64048 |
| 0 | 2 | 44671 | 0 | 44671 |

In every row the two ranks exhaust the source by the square-zero identity. The [positive scalar comparison](isotropy.md#restoring-positivity) applies at total translation weight $5(8+j)$, with its smaller tests included in the same horizontal calculations.
