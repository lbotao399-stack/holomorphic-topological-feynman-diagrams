# Ten real rank defects on graph 130

[First tensor](current_130.json) · [Quadratic integral](unit_130.json) ·
[Coefficient calculation](z5_one_unit.py)

This is the $10\to11$ version of the
[compressed chain calculation](unit_151.md#chain-compression-before-the-forest-sum).
With bare coefficient row $K$ and $F_{3j+k}$ the integrated
response on label $j$ to a unit injection at site $8+k$ against
site 11, the direct relation is $8F_{47}=3K$. It supplements 36
incidence equations of rank 33. The fourteen remaining integrals
reduce via stars at 0 and 5 to 3,908,665 level-nine scalar terms
and 173,338 plane rows. The first tensor has 32 positive and 16
negative entries by the rational Euler bounds.

* Every nonzero balanced charge gives rank five in the formal
  coefficients of $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$,
  except for ten real projective directions of rank four.
  These form one orbit with symmetric group $S_{10}$.
* Every ordered list of at least two nonzero balanced charges
  gives rank five allowing repeated labels.

For the first assertion use the [orbit calculation](one_square.md)
on labels $0,1,3,7,11$. In the chart $(x,1,y,-1-x-y)$ the
elimination polynomial for $x$ has ten simple real roots by
Sturm division, each determining $y$ uniquely. Its squarefree
factor degrees at 13, 19 and 191 are $(1,9),(10),(1,2,7)$.
Apply the [cycle argument](z5_end.md#joint-galois-group).

Take the square on label 15 for a unit injection at 8 against 11.
The two-forest sum has 2,435 terms in 66 groups on the nonsingleton
chains. The bare numerator gives 97 blocks. The minimum surplus on
102 proper bridgeless sets through the marked chain is two.
The 585,439 scalar terms and 14,036 plane rows give the integral
$$
\begin{aligned}
 &-\frac{21227127239849905657}{4193109692448768000000}
 +\frac{8221168619224689901}{186845744397312000000}\zeta(3)\\
 &+\frac{653271175991981}{16608510613094400}\zeta(5)
 -\frac{539977}{164766970368000}\zeta(3)^2
 -\frac{144324739}{1642291200}\zeta(7).
\end{aligned}
$$

The alternating cofactors of the bare row and labels $0,1,3$
in the degree-ten field give a functional annihilating the
first responses. Its coordinates have rank four over the rationals.
Use the [single coefficient argument](z5_end.md#one-coefficient-on-the-defect-orbit)
with $u=x$, $v=1$. The coordinates multiplied by $2x$ or by
one span seven dimensions. The contraction against the displayed
square with multiplier $x^2$ raises the rank to eight, while
all coordinates with that multiplier give rank nine. Thus the
square at an exceptional charge has nonzero image under the
functional regardless of the other two coefficients.
The [ordered argument](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
applies.

~~~sh
archive=$(mktemp -d)
python3 -B z5_more.py 130 --archive "$archive/htf130" | cmp - current_130.json
for worker in scalar angular
do
    python3 -B z5_one_unit.py 130 --archive "$archive" --worker "$worker"
done
python3 -B z5_one_unit.py 130 --archive "$archive" | cmp - unit_130.json
~~~
