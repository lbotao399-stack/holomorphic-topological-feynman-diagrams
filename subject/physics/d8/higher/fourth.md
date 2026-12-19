# Fourth order on the traceless D8 stack

**[P+C]** For the [nine-dimensional heat equation](../../ninedim/NINEDIM.md)
with the defining trace metric and weight $e^{S/\hbar}$, both
$\mathfrak{sl}_3$ quintics
$$
 j(X)=\pm\frac{\operatorname{tr}X^2\operatorname{tr}X^3}{512\pi^4}
$$
extend through **order $\hbar^4$**. Every value of the
[free third-order coefficient](three.md#the-surviving-direction)
extends. At fixed lower orders there are two new fourth-order
parameters modulo classical boundaries in invariant positive jets,
three with the undifferentiated ghost. All three vanish on diagonal
inputs.

For a complex semisimple gauge algebra with any nondegenerate
invariant symmetric form, existence through order four with
translation-invariant local counterterms is equivalent to having
only $\mathfrak{sl}_2$ and $\mathfrak{sl}_3$ simple factors.
Necessity already holds [at order two](../../../foundations/bv/heat/semisimple.md).
The construction below proves sufficiency.

## The equation

Write $i_k$ for the order-$k$ correction, $\delta_{\rm CE}$ for
the classical Chevalley–Eilenberg differential, and $\epsilon$ for
the tree sign of the [third-order equation](README.md). The
fourth-order term to be integrated is
$$
 \delta_{\rm CE}i_4
 =\{j,i_3\}+\tfrac12\{i_2,i_2\}
 +\epsilon^{-1}\left(o_4^{(2,JJ)}+o_4^{(2,I_2)}+o_4^{(4)}\right).
$$
The three contacts use two quintics at two loops, one second-order
correction at two loops, and just the classical interaction at four
loops. They include the [74 and 17 decorated thetas and 4,777
four-loop graphs](../../ninedim/nd_hbar4.log). The argument retains
all of them.

Take the positive-jet solution through order three. The right side
is closed by the [quadratic identity](../../../foundations/bv/marked/README.md).
It has twelve fields and sixteen holomorphic derivatives in
determinant weight four, by the [slot count](stable.md#consequence-for-the-quantum-equation).
Each positive-loop contact vanishes when any one external momentum
is zero. For a classical cubic carrying such a leg, the incident
internal edges are in series. Redistributing their times at fixed
sum preserves the conserved currents, so the projective top
Jacobian has a kernel. At a quintic one can omit an internal leg
from the determinant. Every other corrected vertex already uses
positive jets. The same argument for the tree omits the contracted
leg of the quintic. Thus [simultaneous positivity and injectivity](README.md#positive-derivatives)
put the closed expression in the positive complex. Its charge under
$X\mapsto-X^{\mathsf T}$ is positive with the choices of the
[lower orders](README.md).

In the integrated $SL_4$- and colour-invariant complex the calculation
below gives
$$
 \boxed{H^{12}_{(4,4,4,4)}(\mathfrak{sl}_3)=0.}
$$
This holds in both the positive and the full holomorphic jet complex.
In particular the quotient by $\epsilon\{j,Z^9\}$ in OP-041 is zero
already before taking that quotient. Changing the nine-field
solution by a cocycle changes the displayed right side by a
classical boundary. The conclusion concerns the total contact
modulo boundaries. The numerical four-loop integrals have not
been used.

## Differential ranks for three colours

In the [positive-jet calculus](three.md#dimensions-and-differential-ranks),
use $k=4$ determinant factors throughout. In the table the sign is
the eigenvalue of negative transpose on the source of the differential.
The rank columns are outgoing. The final column is the dimension of
cohomology at that arity.

| Arity | Cochains | Incoming | Rank $+$ | Rank $-$ | Cohomology |
|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 0 | 0 | 1 | 0 |
| 6 | 10 | 1 | 4 | 5 | 0 |
| 7 | 176 | 9 | 95 | 72 | 0 |
| 8 | 1,134 | 167 | 489 | 477 | 1 |
| 9 | 3,590 | 966 | 1,256 | 1,368 | 0 |
| 10 | 6,584 | 2,624 | 1,988 | 1,972 | 0 |
| 11 | 7,407 | 3,960 | 1,791 | 1,654 | 2 |
| 12 | 5,215 | 3,445 | 874 | 896 | 0 |

Compute the dimensions by the [permutation character](dimensions.py)
with the constant jet removed and the four total momenta resolved.
For the ranks, the [fixed minors](words4.txt) and the single word
`f6dfb` in [the replay](fourth.py) give lower bounds in disjoint
eigenspaces. The differential squares to zero. In particular
$$
 \begin{aligned}
  (1{,}791+1{,}654)+(874+896)&=5{,}215,\\
  (489+477)+(1{,}256+1{,}368)&=3{,}590,\\
  (4+5)+(95+72)&=176 .
 \end{aligned}
$$
In each row except eight and eleven the lower bounds exhaust the
space. All ranks adjacent to either exceptional row are therefore
sharp as well. For example the two free directions at eleven come
from $7{,}407-3{,}960-3{,}445=2$. No assumption of spanning by the
input words is required.

## A primitive and the two free directions

A block of [the witness file](words4.txt) with target arity $n$ and
sign $+1$ gives an ordered list of trace words at $n-1$ and an
ordered list of coefficient tests at $n$. Apply the identity plus
negative transpose to each word. For any element of the positive
image of the differential in this charge, apply the tests and
solve the indicated **square system over characteristic zero**
whose columns are the tests of the differentials of these words.
Use the solution as coefficients of the words. This is a right
inverse on that image, since the nonzero minor has size equal to
its dimension. The same prescription using the difference instead
of the sum works for negative charge. For $n=12$ and positive
charge the system has size $1{,}791$ and determinant $6$ modulo
$19$. Applying it to the right side of the master equation gives
one definite $i_4$.

For each seed in the next table first add its negative-transpose
transform. Subtract the right inverse just specified applied to
its differential. This gives a closed representative with rational
coefficients. Digits are hexadecimal bit masks as
[in the third-order calculation](three.md#dimensions-and-differential-ranks).

| Arity | Seeds |
|---:|---|
| 8 | `e6\|58f\|183` |
| 11 | `25\|8244\|2598b` and `42\|12d\|92d\|482` |

To check independence, concatenate the incoming boundary columns,
the words used as sources for the outgoing positive rank, and the
unsubtracted positive seeds in the stated order. The
[additional rows](freedom.txt) give the following minors.

| Arity | Size | Determinant modulo $19$ |
|---:|---:|---:|
| 8 | $95+489+1=585$ | 5 |
| 11 | $1{,}988+1{,}791+2=3{,}781$ | 6 |

Subtracting the right inverse is a column operation using the
middle group. Thus the closed representatives remain independent
modulo boundaries. By the first table they exhaust cohomology.
In particular both eleven-field classes have positive charge.
On any diagonal input negative transpose acts by multiplication
by $-1$ on each slot, hence their restriction is zero. They cannot
be obtained by restricting closed, invariant, positive **formal
trace** cochains on unitary stacks. In that complex the charge on
eleven-field cohomology is [negative](stable.md).

## The extra class with undifferentiated ghosts

Use the [filtration by positive count](three.md#allowing-undifferentiated-ghosts).
With $m$ positive slots and $u$ undifferentiated ghosts, the second
page is positive cohomology at $m$ tensored with scalar
$\mathfrak{sl}_3$ cohomology at $u$. The latter dimensions for
$u=0,\ldots,8$ are
$$
 (1,0,0,1,0,1,0,0,1).
$$
Indeed averaging over the compact form preserves cohomology by
the Cartan homotopy formula. The invariant alternating tensors
have zero differential since the differential is half the sum of
exterior multiplication by a dual basis element composed with the
corresponding infinitesimal adjoint action. Use the same alternating
permutation trace as above with only the colour factor to obtain
the displayed dimensions. The degree-three generator is represented
by the invariant trace of $c^3$, with $c$ the undifferentiated odd
ghost. It has positive charge.

At total arity twelve the only candidates have
$m=12,9,7,4$. Each vanishes, the last because four conserving
momenta have rank below four at this weight. At total arity ten
the candidates have $m=10,7,5,2$, again all zero. At eleven the
surviving bidegrees $(m,u)$ are $(11,0)$ and $(8,3)$, of dimensions
two and one. Every later differential raises total arity by one,
so neither has a source or a target. Hence
$$
 \dim H^{11}_{(4,4,4,4)}(\mathfrak{sl}_3)=3
$$
with all ghost jets allowed. Positive charge on the graded pieces
gives positive charge on the whole space, since the involution is
diagonalizable. The third class has leading filtration term the
eight-field class above times $\operatorname{tr}(c^3)$. To lift it
choose an invariant density for that term, add the general invariant
terms of strictly higher positive count at arity eleven, and solve
for zero differential modulo total momentum. Survival proves this
finite linear system is consistent. Multiplying a divergence by
$\operatorname{tr}(c^3)$ alone need not give a divergence.

## Two colours and direct sums

For $\mathfrak{sl}_2$, the cycle of length $j$ has colour character
$1+x^j+x^{-j}$ in the positive-root coordinate $x$. Extract the
constant coefficient minus the coefficient of $x$ after multiplying
the colour factors. The same momentum calculation gives exactly
two positive cochains at arity twelve. On the two conserving waves
in [the rank-two test](fourth.py) the differentials of
`89|6c59|22142` and `6824|685181b`, without charge projection, give
$$
 \begin{pmatrix}4&3\\7&18\end{pmatrix}\pmod{19},
 \qquad 4\cdot18-3\cdot7=51=2\cdot19+13 .
$$
Thus every such twelve-field cochain is exact. The bare two-loop
class vanishes by [first-jet detection](../roots/stacks.md#when-a-cartan-test-is-sufficient)
after adjoining a free centre. Indeed the theta colour requires
three distinct labels. The primitive there uses one second jet and
six first jets and restricts to the traceless algebra. With $j=i_3=0$
that positive second-order solution extends to order four. Moreover
one may take $i_5=0$ on this factor since every lower vertex has
even order and odd loop number vanishes.

For a direct sum, each solution uses its own fields. Distinct
summands do not contract. A nonzero rescaling of an invariant form
on a simple summand rescales its classical action and is absorbed
by the formal loop parameter there. This proves sufficiency with
the same list of factors.

## How the tests work

For the differentiated words at target arity $n$ put the momentum
in slot $i$ equal to $x_i v_i$. Here $x_i$ is a scalar and $v_i$
is a fixed integral covector. In each of eight tests the last four
directions are the coordinate covectors in order. Every polarized
term contains $\prod_{i=1}^n x_i$. Factor it out first. For
coordinate $j=1,\ldots,4$, momentum balance now sets
$$
 x_{n-4+j}=-\sum_{\substack{1\le i\le n-4\\\mathrm{free\ slots}}}
             x_i(v_i)_j .
$$
The remaining degree is $16-n$ in $n-4$ variables. A coefficient
is a valid linear test on the integrated positive complex. Indeed
the factored product after substitution is a nonzero polynomial
for the chosen directions, so its cancellation respects all
relations on conserving waves. There are
$\binom{11}{16-n}$ tests per set of directions. Order monomials
by sorting their lists of variable labels, then comparing the
reversed lists lexicographically.

Each witness block begins with the target arity, sign, minor size
and residue. The next line uses zero-based colour digits $3i+j$,
representing $E_{ij}$ off the diagonal and $3E_{ii}-\mathbf1$
on it. The next eight lines give the first $n-4$ directions.
Then each line gives one zero-based test index in the concatenation
and one source word. [The extra blocks](freedom.txt) begin with
the arity, residue and seeds. Their colours and directions supply
a second set of tests appended to the positive block of that arity.
The final line selects inclusive ranges of rows.

The [batched evaluator](polynomial.cpp) enumerates all permutations
compatible with each trace, including diagonal entries. It stores
one reduced determinant per set of directions, with absolute value
at most $9$. A product of four has magnitude at most $9^4=6{,}561$,
inside the signed 16-bit range. At most two diagonal slots contribute
absolute entry sums at most four each. There are at most fourteen
ordered nontrivial splits of a letter and at most twelve source
letters. Including the involution, the signed 64-bit accumulation
is bounded by
$$
 13!\cdot4^2\cdot2\cdot14\cdot12\cdot9^4
 =219{,}639{,}079{,}128{,}268{,}800<2^{63}.
$$
Substitution reduces after each degree. The final multiplication
uses at most $\binom{15}{7}=6{,}435$ reduced terms of magnitude
at most $18^2$. Elimination reduces the pivot row and column
before a trailing update, accumulating at most $4{,}000$ such
updates per entry. Both bounds fit signed 32-bit arithmetic.
For each batched differential minor, [the scalar evaluator](wedge.cpp)
also checks four columns on two integral conserving waves against
the full coefficient expansion.

## Reproduction

From this directory with Python 3.11 or newer, NumPy, SciPy and
Clang with vector extensions, keep assertions enabled.

```sh
tmp=$(mktemp -d)
c++ -std=c++17 -O3 -march=native -ftrapv -Wall -Wextra polynomial.cpp -o "$tmp/polarize"
c++ -std=c++17 -O3 -march=native -ftrapv -Wall -Wextra wedge.cpp -o "$tmp/scalar"
python3 -B certify.py "$tmp/scalar" | diff - certify.log
python3 -B fourth.py "$tmp/polarize" "$tmp/scalar" | diff - fourth.log
```

[Replay output](fourth.log). The computations are finite integer
tests. No modular upper bound on a characteristic-zero rank is used.
