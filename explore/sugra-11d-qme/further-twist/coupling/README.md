# A regular two-loop counterterm at zero cubic coupling

Use the [ten opens](../puncture.md) on the nonzero constant
field strength $f=F_0$ of eleven-dimensional supergravity on
$\mathbb C^5\times\mathbb R$. Keep the unrooted heat convention,
the zero one-loop branch and the formal density completion.
Write $\mathcal O_g$ for the [two-loop sum](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle)
at cubic coupling $g$. Every contributing graph has at least
one cubic form vertex. On integrated field-strength cochains
let $D_g=\delta+(-1)^p Q_g$ in Čech degree $p$, where $\delta$
is alternating restriction and $Q_g$ the classical differential.

There is a primitive with all overlap terms, **polynomial in $g$**,
$$
 D_g B(g)=\mathcal O_g,\qquad
 \deg_g B_p\le\left\lfloor\frac{10-p}{2}\right\rfloor ,
 \qquad 0\le p\le9.                                             \tag{1}
$$
The reduced class $[\mathcal O_g/g]$ has annihilator exactly
$(g)$ over $\mathbb C[g]$, even allowing scalar and one-form
potentials. In particular a simple pole suffices
for its primitive, and the pole is necessary. This is regularity
in the coupling. The [obstruction at $f=0$](../README.md) and
the obstruction to ordinary gluing for $g\ne0$ remain.

## Which residues can be removed

Use $g=1$ first. Set $\nu=\operatorname{div}X=0$ including their
derivatives, with $X=\mu/(1-\nu)$. In the [all-negative Laurent row](../puncture.md#2-the-residue-and-its-order)
$T$, the class giving the graph by $d_{10}$ has degree five
and principal weight fifteen. Work relative to $\mathfrak{sl}_5$
as there, taking invariants without linear vector jets.

Let $s$ count translation letters, $m$ positive jets and $x$
the vectors among them. Positive jets are vector Taylor terms
$X_j$ of order $j\ge2$ and closed two-form terms $F_j$ of order
$j\ge1$, of respective weights $2j-2,2j-1$. Write $-10-b$ for
the Laurent degree in the ten coordinates of $f$. At degree $q$
the signed form number $w$ satisfies
$$
 q=s+m-10-b,\qquad w=m-x-10-b=q-s-x,\qquad
 5+2s-b-(m+x)\in2\mathbb Z_{\ge0}.
$$
The differential preserves $w$ or raises it by two, since only
the vector variation by a pair of forms changes it. Take the
quotient by the subcomplex $w\ge-1$.

In degrees four through six, $9\le m\le15-b$. Use the
[character calculation](../../curvature-coupling/third-order/uniqueness/positive.md#dimensions-before-applying-2)
at each $s$, **before** dividing by translation transport.
Here the positive form count in that calculation is $m-x$.

| $q$ | $s$ | $m$ | $b$ | $x$ | $w$ | Dimension |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | 10 | 0 | 3 | $-3$ | 10524 |
| 5 | 5 | 10 | 0 | 5 | $-5$ | 2999 |
| 5 | 5 | 11 | 1 | 3 | $-3$ | 11243 |
| 6 | 5 | 11 | 0 | 4 | $-3$ | 4622 |

[All three degrees](profiles.log) give the complex in the first
line below. The second line gives orders and determinants of
minors in file order.
$$
 \begin{aligned}
 59862&\longrightarrow24766\longrightarrow4622,\\
 (20144,91)&\quad (4622,123)\pmod{251}.
 \end{aligned}
$$
The determinants give rank lower bounds over characteristic zero.
Successive differentials compose to zero in the quotient. Thus
$$
 24766-20144-4622=0 .
$$
Project the degree-five cocycle, solve for its preimage and
subtract the **whole relative boundary** in $T$. This gives a
representative with $w\ge-1$, hence $s+x\le6$.

## The two mixed matrices

For the lower bounds use only columns containing the five
translations in volume order. The row tests all have $s=5$.
Translation transport on either a slot or a Laurent coefficient
would require a sixth translation. Replacing one translation by
the dual of $f\wedge f/2$ cannot contribute to these tests.
Linear-vector terms are absent on relative cochains. What
remains, up to the common minus from passing the five translations,
is the sum of the constant-form action and the positive bracket.
They act on the **same** column.

A mark is a bivector variable dual to a constant two-form.
Under the differential pairing with polynomials, multiplication
by $f_{ij}$ acts by differentiation in the corresponding mark
coordinate. On a one-mark column the constant action removes
the mark and the bracket retains it, with the same multiplicity
one. On a two-mark column polarize using the external test and
the bivector paired with the constant action. Sum both assignments
and the four choices of skew orientations with their signs.

The files [into five](into5.txt) and [into six](into6.txt)
begin with target degree and size. Each test has the number
of marks and a [jet string](../../curvature-coupling/third-order/uniqueness/brackets/README.md).
For one external mark the string begins with its two ordered
coordinate digits, indexed from zero. After all tests, each
column has its zero-based pivot position and contraction word in
the same convention, extended by `C` for two marks. Their four
upper labels immediately follow the five inverse volume labels.

| Target | Unmarked columns | One mark | Two marks | Pivot product | Permutation sign |
|---:|---:|---:|---:|---:|---:|
| [5](into5.log) | 215 | 13375 | 6554 | 91 | $+1$ |
| [6](into6.log) | 4 | 4618 | 0 | 128 | $-1$ |

The [full elimination](replay.cpp) bounds unreduced entries by
counting slot and derivative permutations and skew orientations.
The unsigned modular accumulator is bounded by
$250+20144\cdot250^2<2^{32}$. A [separate evaluation](audit.py)
checks all words, permutations and profiles, and 64 signed integer
entries covering every compatible pair of cost profiles.
All four tests omitting mark exchange and five tests discarding
odd signs change the results. [Entry log](audit.log)

## Restoring the coupling

In the [density lift](../puncture.md#3-descending-from-the-tenfold-intersection)
the differential adds at most one vector and the contraction
of a $Q_g\nu$ jet to a $\nu$ jet removes one. Thus the lifted
tenfold residue still has at most six vectors. The $9-p$ Čech
steps each add at most one. Translation descent removes five.
The discrepancy on charts has a polynomial primitive of arity
nine, so at most nine vectors there. The integrated terms have
signed arity $9-p$, weight 25 and vector count $v$ with
$$
 v\le6+(9-p)-5=10-p .
$$
Replace $F$ by $\sqrt g F$ and multiply by $\sqrt g$.
Each form contributes odd principal weight and each vector
and density even weight. The resulting power is integral,
$$
 0\le\frac{1+(9-p-v)}{2}\le\frac{10-p}{2}.
$$
This proves (1) for $g\ne0$ and hence identically. In particular
the last overlap has one vector and signed form count $-1$.

At $g=0$ the [one-form projection](../puncture.md#4-the-coupling)
of the reduced graph cannot be exact. Its last overlap would need
a negative number of vectors. Eliminating the remaining overlaps
would give a polynomial primitive, excluded by the cycle value
$-63/(256\pi^{10})$. Denoting differentiation in $g$ by a prime,
$$
 D_0B(0)=0,\qquad
 [D'_0B(0)]=[(\mathcal O_g/g)|_{g=0}]\ne0 .
$$
Indeed $D_0 D'_0+D'_0D_0=0$. In particular the constant term of
**every** regular primitive represents a nonzero class.
This proves the annihilator assertion.

The lower bound persists in the original potentials. At $g=0$
use signed potential count $w$, counting each $\gamma$ and
$\beta$ once, including negative powers of coordinates of $f$.
This count is preserved by the differential. At the last overlap
the condition $w=1$ would require
$$
 0=D=w+v+\#\beta\ge1
$$
for signed arity $D$, which counts $\beta$ twice. At weight 25
the [horizontal comparison for potentials](../coherence/potentials.md#passing-to-integrated-potentials)
again eliminates the other overlaps. The same cycle kills
polynomial boundaries in potentials. Thus even with these fields,
a family of two-loop corrections regular in $g$ cannot have a
classically exact constant coefficient when cancelling only the
bare graph. At $g=0$ in isolation the graph vanishes.

For the [unit curvature interaction and its seven-input correction](../../curvature-coupling/third-order/comparison.md#polynomial-dependence-on-the-coupling)
$J,K$, the polynomial primitive in equation (3) there is divisible
by $g$. The density recursion preserves this factor because the
leading differential is independent of $g$ and the error at each
step is divisible by $g$. Divide that identity by $g$. For any
polynomials $a(g),b(g)$ one obtains the criterion
$$
 \boxed{
 \left[a(g)\frac{\mathcal O_g}{g}+b(g)\{J,K\}\right]=0
 \quad\Longleftrightarrow\quad
 a(0)=14\,155\,776\pi^{10} b(0) .}
$$
This concerns the overlap complex over polynomial couplings.
At the origin in field-strength space the mixed cancellation
requires the [full coefficient identity](../../curvature-coupling/third-order/comparison.md).

## Replay

Use Python 3.10 or later, and a C++20 compiler with 128-bit
integer support. The argument `2` selects the worker count.
The entry tests also work without `--logs` before elimination.

~~~sh
python3 -I -B profiles.py | cmp - profiles.log
c++ -std=c++20 -O3 -pthread replay.cpp -o /tmp/coupling
/tmp/coupling 2 < into5.txt | cmp - into5.log
/tmp/coupling 2 < into6.txt | cmp - into6.log
python3 -I -B audit.py /tmp/coupling --logs | cmp - audit.log
~~~
