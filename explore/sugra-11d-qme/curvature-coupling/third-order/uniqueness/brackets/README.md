# The weight-fifteen obstruction has dimension one

Write $E=E(5|10)$ for the strict field-strength algebra at unit
cubic coupling. The index 15 below is the principal weight.
In ordinary continuous jet cohomology,
$$
 \boxed{\dim H^{15}(E,\mathfrak{sl}_5)_{15}
          =\dim H^{15}(E)_{15}=1.}
$$
The two ranks in the [orbit calculation](../orbit.md) are
$$
 431\xrightarrow{\ 355\ }1055\xrightarrow{\ 699\ }1442 .
$$
The [three-plus-six pairing](../../README.md#both-cycles)
therefore detects every class in the [translation-relative
integrated group](../../constant-forms/tower/translation.md)
at ten inputs and weight 25. See the [two-loop
equation](../../comparison.md) for the precise scope.

The [adjacent-rank replay](../ambiguity.md#checking-the-new-minors) adds lengths nine, twelve and thirteen. Together with the [exceptional shear map](../ambiguity.md#the-exceptional-positive-laurent-term) it gives the entire weight-fifteen cohomology. The length-nine minor also uses mixed Taylor directions in the closed two-form tests.

## Computing before conservation

Use the positive jets of the [Laurent calculation](../positive.md).
At length $m$ take all invariant symbols of cost 15 **before**
dividing by total derivatives. A vector jet $X_j$ of order $j\ge2$
is odd, divergence-free, of cost $2j-2$. A two-form jet $F_j$ of
order $j\ge1$ is even, closed, of cost $2j-1$. Test two kinds of
columns in the same space.

* Apply the constant-form differential $D$ to a length $m$ symbol
  of cost 14 with a single bivector argument. This argument is the
  Laurent coefficient with $b=1$.
* Apply the positive-jet bracket $Q$ to an unmarked length $m-1$
  symbol of cost 15.

In the source volume let $\sharp$ take a four-form to the vector
whose interior product with volume equals it. For constant
two-forms $f,h$, the [single-slot anticommutator](../../constant-forms/endpoint.md#operators)
on symbols of momentum $p$ is
$$
 D_fD_h+D_hD_f=[p\wedge f\wedge h]\,1 .
$$
Here brackets around a top form mean its volume coefficient.
The positive truncation on cochains is stable under these
operators. A coefficient on $X_j$ goes to one on $F_j$, and
a coefficient on $F_j$ goes to one on $X_{j+1}$. The slot sum
thus gives total momentum, with cross terms cancelling by odd
parity. The vectors $(f\wedge h)^\sharp$ span all translations.
Every total derivative lies in the first image, by applying one
action to a symbol of cost 13 and using the other for the marked
column. This holds on invariants too, by exactness of taking
$SL_5$ invariants. The same exactness lifts the balanced columns.
Thus the dimension discarded at the target is the raw dimension
minus the dimension of $C_{m,0}/DC_{m,1}$ in the orbit calculation.
The rank gain of the second image is precisely the rank of the
induced bracket there.

The [raw character table](../bounds.json) uses the entries of
`B20.profiles` at row $m-5$, $b=0$. The
[quotient dimensions](../orbit.json) give the next column.

| $m$ | Raw dimension | Quotient | Discarded | Combined minor | Gain |
|---:|---:|---:|---:|---:|---:|
| 10 | 17,131 | 1,055 | 16,076 | 16,431 | 355 |
| 11 | 11,634 | 1,442 | 10,192 | 10,891 | 699 |

These are integer minors with [nonzero residues](check.log)
modulo 251. They give lower bounds on both gains over
characteristic zero. Neither the words nor the tests need to span.
The [seven-input solution](../../constant-forms/ward.md) gives a
closed mixed bracket by Jacobi. Its pairing is $3\,483\,648$.
The cycle kills any integrated boundary, and both constant
insertions vanish on this bracket. By the [translation
isomorphism](../../constant-forms/tower/translation.md) it gives a
nonzero absolute class independently of the consistency of the
two-loop graph. Applying the [relative comparison](../relative12/)
and the middle cohomology formula gives
$$
 1\le\dim H^{15}(E)_{15}\le1055-355-699=1 .
$$
Both gains are consequently exact.

## The two minors

Each of [length ten](minor10.txt) and [length eleven](minor11.txt)
begins with the target length, the size of the square minor and the
number of marked columns. Then come the tests, one per row. The
remaining lines give a zero-based pivot row and a source word.
The pivot is checked after elimination and never used to construct
a matrix entry.

A test is a sequence of jets. A cost digit $c$ determines the order
$j=1+\lfloor c/2\rfloor$. Read $j$ sorted derivative indices, then
the vector direction if $c$ is even, or the ordered skew pair if
$c$ is odd. The five coordinate labels are 0 through 4. The
indicated derivative at the origin is one. Thus the coefficient
of the ordinary monomial is the inverse product of the factorials
of its five multiplicities. No vector direction occurs among its
own derivatives. For a form, all derivatives lie in its skew pair.
These conditions ensure divergence zero and closedness respectively.

The first letter of a word is `A` for an unmarked column or `B` for
a marked one. The second letter is the number of upper volume
tensors, using `A` for zero, `B` for one, and so on. Then each slot
has a cost digit and contraction labels from the same alphabet.

* For vectors read one upper label followed by $j$ lower derivative
  labels. For forms read $j$ lower derivative labels followed by two
  lower skew labels.
* Each volume label, starting at zero, occurs on five lower indices.
  Contract them against the inverse volume in occurrence order.
  Each other used label contracts one upper with one lower index.
  In a marked word the two upper indices of the bivector have the
  first two labels following the volumes, in that order.

Use full polarization, with the sign of the permutation of vector
arguments. For the first differential, pass the odd derivation
through the preceding slots. For each basis two-form $f$ replace
one vector test $X$ by $-\mathcal L_X f$, or a form test $F$ by
$(f\wedge F)^\sharp$, discarding orders below the positive cutoff.
Use the dual bivector at the mark. For the second differential,
move each pair to the front with the Koszul sign. On two vectors
use minus their commutator, on a vector and a form use
$-\mathcal L_X F$, and on two forms use $(F\wedge G)^\sharp$.
The two orders cancel the $1/2$ in the quadratic vector variation.

[Jet multiplication](jets.hpp) uses multinomial differentiation
on individual inputs. [Evaluation](place.hpp) tracks the five
occupied coordinates of each volume and the parity of their
ordering. For a pairing an upper entry occupies the complement
of its coordinate, so the lower entry must match it. Identical
even arguments are taken with multiplicity and repeated odd
arguments give zero. The [driver](driver.hpp) bounds the absolute
entry sums below $2^{62}$ by allowing every permutation within
each cost, each derivative permutation, both skew orders and both
mark orders. For elimination the unsigned accumulator is at most
$250+30\,000\cdot250^2<2^{32}$. The full determinant in file order
includes the pivot permutation sign.

The [component check](audit.py) instead substitutes the differential
in each source slot, differentiates ordinary monomials, and computes
the mixed bracket by $-\partial\iota_XF$ using $\partial F=0$.
It checks signed integer entries before reduction. This samples
every compatible pair of cost profiles represented in each minor.
Only the [full replay](replay.cpp) proves the two determinant tests.

~~~sh
(cd .. && python3 -B orbit.py | cmp - orbit.json)
c++ -O3 -std=c++17 -pthread replay.cpp -o /tmp/jet-brackets
(
  /tmp/jet-brackets 4 < minor10.txt
  /tmp/jet-brackets 4 < minor11.txt
  python3 -B audit.py /tmp/jet-brackets minor10.txt minor11.txt
  python3 -B comparison.py
) | cmp - check.log
~~~
