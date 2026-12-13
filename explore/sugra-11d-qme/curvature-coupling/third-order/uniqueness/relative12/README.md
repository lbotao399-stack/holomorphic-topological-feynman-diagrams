# Degree twelve at principal weight fifteen

In the [field-strength complex](../README.md) at unit cubic coupling
write $E=E(5|10)$ and let $\mathfrak h=\mathfrak{sl}_5$ denote the
linear vector fields. The grading here is ordinary cochain degree.
Then
$$
 H^{12}(E,\mathfrak h)_{15}=H^{12}(E)_{15}=0.
$$
The natural map
$$
 H^{15}(E,\mathfrak h)_{15}\longrightarrow H^{15}(E)_{15}
$$
is an isomorphism. This places the absolute group between dimensions
one and 36,774 inclusive. The lower bound uses the integrated graph
cycle. The calculation does not establish uniqueness, or identify the
ordinary degree convention with a physical obstruction grading.

## Two adjacent differentials

Use [the translation row](../README.md#relative-classes-as-integrated-symbols).
At degree twelve it consists of seven slots with total momentum
zero, each vector letter differentiated at least twice. In this
row $w$ counts closed two-form letters. The part $Q_0$ preserving
$w$ consists of vector commutators and Lie derivatives of two-forms.
The remaining part raises $w$ by two. The following are the ranks
for $Q_0$ alone.

| $w$ | Incoming | Seven-slot dimension | Outgoing |
|---:|---:|---:|---:|
| 1 | 39 | 1,294 | 1,255 |
| 3 | 113 | 6,906 | 6,793 |
| 5 | 29 | 4,559 | 4,530 |
| 7 | 0 | 235 | 235 |
| Total | 181 | 12,994 | 12,813 |

The dimensions and incoming ranks are from the
[six-wave proof](../six.md). For the pure form row
[the naturality argument](forms.md) proves injectivity.
We give modular minors certifying the other three outgoing
ranks over characteristic zero. Incoming and outgoing ranks
sum to the stated dimension in each row, so the ranks are sharp
by $Q_0^2=0$. The filtration by $w$ is finite at each degree.
It follows that the full relative degree-twelve group vanishes.

Filter the absolute complex by degree excluding linear letters
as in [the Euler calculation](../README.md#scope-for-the-absolute-class).
After the linear and relative differentials, the scalar
$\mathfrak h$ cohomology multiplies the relative result.
Degrees through eleven have already vanished in the relative
calculation. This proves the absolute vanishing in degree
twelve too. The first positive scalar degree is three. Thus
in total degree fifteen all entries except relative degree
fifteen with scalar degree zero are zero. There is no incoming
higher differential since total degree fourteen has only
scalar degree zero, and no outgoing one can start in that
row. This proves the claimed isomorphism. The dimension bound
uses the [Laurent table](../README.md#the-three-translation-rows-on-laurent-coefficients)
and [highest row ranks](../top.md). In particular the possible
relative degrees now range from thirteen through nineteen.

## Seven-slot columns

Take $x=7-w$ vectors first, with transverse waves
$u_i\exp(p_i z)$. The remaining test fields have coefficients
$p_i\wedge\alpha_i$ in front of the same exponentials.
The momenta sum to zero. A column before symmetrizing is the
product of $k=(5+w)/2$ determinants of five covectors and
$x$ pairings, one $p_{f(i)}(u_i)$ per vector. Each $\alpha_i$
occurs exactly once in a determinant containing $p_i$. This
is a polynomial on the two-form letter since the determinant
alternates these two entries. Repeated appearances of $p_i$
in the other factors are derivatives. Each vector momentum
occurs at least twice and $f(i)\ne i$. The $5k+x$ lower
indices include $w$ polarizations. Thus the number of derivatives
of the actual fields is $5k+x-2w$, giving the prescribed weight
after the five translations.

Alternate over the $x$ vectors and symmetrize the $w$ forms
without division by any factorial. Within each determinant put
the momentum labels in increasing order followed by the polarization
labels in increasing order. Under a relabeling include both sorting
signs in each determinant and the sign of the vector
permutation. The resulting expressions belong to the correct
seven-slot cochain space. We only need their images to give
the claimed minors, so no assumption on completeness of this
particular determinant construction is necessary.

[The evaluator](seven.cpp) generates trial tuples with a fixed
integer stream. The [selection masks](columns.json) use bit $i-1$
of each hexadecimal integer to select trial $i$ starting at
one. This is a compact way to list the chosen columns.
In the two-vector case five more explicit tuples are included.
Each such tuple gives first the two pairing targets and then five
bit masks for the momentum sets. Slot numbers within columns start
at zero. The form in determinant $j$ of each extra tuple has
label $j+2$. All these columns pass the same order and polarization
checks as the others.

## Evaluating the outgoing differential

Polarize on $x+1$ vectors followed by $w$ forms. Use every
pair with at least one vector. For positions $i<j$ numbered
from zero, a vector pair with waves $(p,u),(q,v)$ contributes
$$
 (p+q,\ q(u)v-p(v)u)
$$
at the front with sign $(-1)^{i+j}$. For the pair
$(p,u),(q,\alpha)$ insert the form with potential polarization
$$
 q(u)\alpha+\alpha(u)p
$$
at momentum $p+q$ at the front of the form slots, with sign
$(-1)^{i+1}$. This uses the Lie derivative of a one-form,
which commutes with taking its exterior derivative. As in
[the preceding outgoing test](../six.md#seven-wave-test),
inserting full brackets gives the relative formula on conserving
waves. Linear actions cancel by invariance. The common transport
term vanishes by conservation and transversality.

The calculation uses the prime 11. Lift the first seven momenta
integrally and impose conservation for the last, which belongs
to a form. Lift each vector polarization by solving the same
transverse pivot equation over the rationals. The pivot is
a unit modulo 11 by construction. The other test data lift
integrally. Consequently every minor is the reduction of a
rational evaluation minor with denominator prime to 11.
Even if some sampled invariant were zero after reduction, the
modular rank would still give a valid lower bound over the rationals.

The determinant and pairing entries are centered residues of
absolute value at most five. Each orbit term has at most nine
factors, stored as products of four and at most five residues.
Thus both halves fit in signed 16 bits. Summing a complete
orbit at a fixed fused test is bounded by
$720\cdot5^9=1\,406\,250\,000$, within signed 32 bits.
The at most 28 pair values use a signed 64-bit sum before
reduction. The column elimination stores normalized pivots as
centered residues. The running integer column changes by at
most 25 per pivot. Its entries are thus bounded by $5+25N$
at $N$ test rows. No floating-point arithmetic enters the rank.

## Replay

With a C++17 compiler and Python, run

~~~sh
g++ -std=c++17 -O3 -march=native seven.cpp -o /tmp/curvature-seven
python -B rank.py /tmp/curvature-seven | cmp - result.jsonl
~~~

[The driver](rank.py) reads the [integer cochain counts](../integrated.json)
and checks saturation. A final argument of 1, 3 or 5 runs
just that number of form slots. Each row in the
[receipt](result.jsonl) is a separate JSON object. The
case of seven two-forms uses the analytic proof.
