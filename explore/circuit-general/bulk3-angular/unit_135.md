# Lifting the exceptional orbit on graph 135

[First responses](current_135.json) · [Quadratic coefficient](unit_135.json) ·
[First driver](z5_more.py) · [Two-forest driver](z5_one_unit.py)

Take a nonzero balanced charge on $8,9,10,11$. The first
readings over the sixteen original labels span the five formal
coefficient channels $1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$,
except on one orbit of ten projective directions where their
rank is four. Four directions are real and none is rational.
At each length of at least two, every ordered list of nonzero
charges attains all five independent rows with repeated labels
allowed.

## First responses

Take the injections from $8,9,10$ against 11 for each original
edge in order, numbering from slot zero. The 36 conservation
equations have rank 33. The integrated slot 47 is $3/8$ times
the bare value by the [direct dipole identity](chain_omissions.md).
The remaining fourteen slots use the
[star and angular calculation](z5_first.md) at vertices 0 and 7.
They give a total of 3,529,608 level-nine scalar terms and
169,119 plane rows. The diagonal contribution vanishes.
Rational Euler bounds give 28 positive and 20 negative entries.

Modulo the bare row take labels $0,1,3,7,11$ as in the
[exceptional orbit test](one_square.md). The affine chart
$(x,1,y,-1-x-y)$ contains all rank defects. Each root of the
degree-ten eliminant for $x$ gives one value of $y$. At
13, 47 and 61 its squarefree factor degrees are respectively
$(1,9),(1,2,7),(10)$. The [cycle test](z5_end.md#joint-galois-group)
gives $S_{10}$, and Sturm remainders give the real count.

## Ordered words

For the square of the response on edge 15 to a unit injection
at 8 against 11, use the
[chain and forest calculation](unit_151.md#chain-compression-before-the-forest-sum)
with the direct edge $10\to11$. This gives 94 blocks of the
bare density and 66 groups from 2,340 forests. All 102 tested
cuts containing the marked chain have surplus at least two.
Reduction of 2,170,392 shifted powers leaves 529,200 scalar
terms, giving 14,410 plane rows and the value
$$
\begin{aligned}
 &-\frac{909635601343689094627}{32286944631855513600000}
 +\frac{11437337019443584001}{46711436099328000000}\zeta(3)\\
 &+\frac{1298399551128677}{5931610933248000}\zeta(5)
 -\frac{113}{523069747200}\zeta(3)^2
 -\frac{20882066191}{42699571200}\zeta(7).
\end{aligned}
$$

In the degree-ten field, alternating cofactors of the bare row
and the first rows on $0,1,3$ give a functional on the five
channels annihilating all first rows. Its coordinates span
four dimensions over the rationals. Apply the
[single coefficient test](z5_end.md#one-coefficient-on-the-defect-orbit)
with $u=x,v=1$. The coordinates multiplied by one or $2x$
span seven dimensions. Contraction against the displayed
square with multiplier $x^2$ raises the rank to eight, while
all coordinates with that multiplier give rank nine. Thus
the direct square detects the missing channel on the entire
exceptional orbit. The
[ordered argument](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
gives the conclusion for every list of length at least two.

~~~sh
archive=$(mktemp -d)
python3 -B z5_more.py 135 --archive "$archive/htf135" | cmp - current_135.json
for worker in scalar angular
do
    python3 -B z5_one_unit.py 135 --archive "$archive" --worker "$worker"
done
python3 -B z5_one_unit.py 135 --archive "$archive" | cmp - unit_135.json
~~~
