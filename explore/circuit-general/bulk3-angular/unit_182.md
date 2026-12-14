# A direct square and ten exceptional directions on graph 182

[Original first tensor](current_182.json) · [Quadratic integral](unit_182.json) ·
[Two-path driver](path_few.py) · [Square driver](path_square.py) ·
[Joint support on 181 and 182](pair_path.md)

## The two integrations

For each of the sixteen original labels take the three injections
at $8,9,10$ against 11 in this order. Use the zero-based slot
$3j+k$ for label $j$ and injection $k$. The 36 conservation
equations have rank 33. The response in slot 47 is the direct
$10\to11$ transfer under the same dipole, so its integral is
$3/8$ times the bare row by the [dipole law](chain_omissions.md).
This leaves fourteen integrations.

The original minor has 18,116 terms. After integrating the
chain coordinates, eliminating vertex 2 and merging the
resulting parallel powers, the fourteen first integrals contain
1,113,721 scalar terms in total. The
[two-path contraction](matrix_product.md) at level nine produces
273,557 plane rows. The [angular calculation](README.md)
has zero diagonal contribution in each case. The reconstructed
tensor has 31 positive and 17 negative entries by rational
Euler bounds.

For the second integral take the square of the transfer on
edge 15 under a unit injection at 8 against 11. Use the same
[compressed two-forest identity](unit_151.md#chain-compression-before-the-forest-sum)
with the direct segment at the other end. Here the 2,492 forests
give 66 groups and the density gives 42 blocks. The minimum
cut surplus on the 102 tested sets containing the marked
chain is two. Of 561,985 shifted powers, star reduction and
collection leave 273,866, giving 23,322 plane rows. The integral is
$$
\begin{aligned}
&-\frac{251555639552871818291}{3203069903953920000000}
+\frac{3036439760144555111}{4448708199936000000}\zeta(3)\\
&+\frac{804297613044181}{1318135762944000}\zeta(5)
-\frac{9685517}{7846046208000}\zeta(3)^2
-\frac{9701682983}{7116595200}\zeta(7).
\end{aligned}
$$

## Consequences for directions and words

Take the five formal channels of this display. The full first
tensor at a single nonzero balanced charge spans all five,
except at ten projective points where it spans four.
There are two real exceptional points and none rational.

Indeed by the [orbit criterion](one_square.md), the first
matrix modulo the bare row has basis labels $0,1,3,7,10$.
Write the charge at $8,9,10,11$ as $(x,1,y,-1-x-y)$ in the
chart containing all exceptions. The determinant eliminant
for $x$ has degree ten and determines $y$ uniquely. Its
squarefree factor degrees are $(1,2,7)$ at 11, $(1,9)$
at 13 and $(10)$ at 29. Hence the group is $S_{10}$ by
the [cycle test](z5_end.md#joint-galois-group), and Sturm
division gives the real count.

In the degree-ten field take alternating cofactors of the
bare row and labels $0,1,3$. Their five coordinates span
four rational dimensions. For the
[direct square test](z5_end.md#one-coefficient-on-the-defect-orbit)
use $u=x,v=1$. Coordinates multiplied by either $2x$ or one
span seven dimensions. Multiplication by $x^2$ and contraction
against the displayed square adds an eighth dimension.
Allowing every coefficient at $x^2$ gives dimension nine.
Thus the square on label 15 detects the missing coefficient at
every exception, independently of the two unevaluated square
coefficients. By the
[ordered argument](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
every ordered list of at least two nonzero charges gives five
independent rows, with repeated labels allowed.

The [polynomial-weight theorem](direct_means.md) also applies
on this graph. The extra check in [the replay](pair_path.json)
uses labels $0,1,3,7,15$ and gives the required ranks
$4,11,21,10$. In particular among all actual two-label
weights $\rho^i(1-\rho)^{N-i}$ at any fixed $N$ at most
26 indices can fail the five-row conclusion for ordered
lists of length at least two. Here $\rho$ is the direct transfer
under the direct dipole.

~~~sh
archive=$(mktemp -d)
python3 -B path_few.py 182 --archive "$archive/htf182" | cmp - current_182.json
for worker in scalar angular
do
    python3 -B path_square.py --archive "$archive" --worker "$worker"
done
python3 -B path_square.py --archive "$archive" | cmp - unit_182.json
~~~
