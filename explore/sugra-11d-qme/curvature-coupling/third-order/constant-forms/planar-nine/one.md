# The one-form comparison on the ten coordinate waves

The two-loop graph and cubic curvature bracket are linearly independent
on **every one** of the five separate form counts. The
[minor formula](minors.md) supplies the separating tests on three,
five, seven and nine forms. For one form, use the following two
restrictions at the same [strict primitive](../ward.md). The graph
column removes $g\hbar^2/\pi^{10}$, and the mixed column removes
$\lambda^3$.

| Restriction | Unrooted graph | Mixed |
|---|---:|---:|
| Ten coordinate waves | $73/35424829440$ | $0$ |
| Conserving three-plus-six cycle | $-63/256$ | $3483648$ |

The determinant is $657/91520$. The first graph value is the
[original five-shape integral](../../../../collaboration/five_theta/README.md#scope-of-the-coefficient).
The second row is the [cycle calculation](../detectors.md).
It cancels at the calibrated coupling. We derive the upper-right zero
here. The [boundary of the coordinate waves](../../../../collaboration/five_theta/fixed_support_cycles.md)
is nonzero. Hence their uncancelled graph contribution tests a strict
representative. It does not establish a nonzero cohomology class.

## The three nontrivial contractions

Use the **one-based** axes of the original calculation. Put the
potential $(e^1,e^2)$ after the nine vectors. The vectors in order
of positions zero through eight are
$$
 (e^2,e_3),\ (e^3,e_4),\ (e^4,e_5),\ (e^5,e_2),
 \ (-e^1,e_2),\ (-e^2,e_1),\ (-e^4,e_1),\ (-e^3,e_1),\ (-e^5,e_1).
$$
At one form the mixed bracket is
$-(P\circ j+j\circ P)$ in the [current convention](../../README.md#the-term-that-enters-the-pairing).
Here $P$ is the strict six-vector current and $j$ obeys
$$
 a(j(1,2,3,4))
 =\det(p_1,p_2,p_3,p_4,a)\det(p_i(u_k))_{1\le i,k\le4}.
$$
For four selected vectors use their current as the first vector
of $P$, at the sum of their momenta. For six selected vectors, use
the displayed formula with the first input free at the selected
momentum sum and with the three complementary vectors. Set
$a=e^2$. The resulting covector is the potential for $P$ at the
negative selected momentum sum. Keep each subset and complement
in increasing order, and use the shuffle sign
$(-1)^{\sum_{i\in S} i-|S|(|S|-1)/2}$.

Out of $\binom94+\binom96=210$ choices, only the following three
give a nonzero insertion in this procedure. Write $r$ for the
row supported on orbit serials $(10,21,37,56)$ with entries
$(1,-1,1,-1)$ in that order.

| Inner positions | Shuffle | Insertion into $P$ | Row of all 67 orbit values |
|---|---:|---:|---:|
| $0,1,2,3$ | $+1$ | $-e_1$ | $0$ |
| $0,1,4,6$ | $-1$ | $-e_5$ | $r$ |
| $0,3,4,5,6,7$ | $+1$ | $e^3$ | $-r$ |

The [strict coefficients](../ward.json) at these serials are
$(-2,27,6,-23)/60$. Thus $r(P)=(-2-27+6+23)/60=0$. Every
surviving insertion gives zero separately.

## Replay

The [script](one.py) generates every insertion and calls the
[seven-input orbit evaluator](evaluate.cpp) with its entry point
set to six vectors. The [receipt](one.json) lists all nonzero orbit
entries. The previously integrated graph and cycle values are inputs
to the final two-by-two arithmetic.

~~~sh
sed 's/int main(){run<0>();run<2>();}/int main(){run<6>();}/' evaluate.cpp |
   g++ -std=c++17 -O3 -ftrapv -x c++ - -o /tmp/one-axis
python3 -B one.py /tmp/one-axis | cmp - one.json
~~~

The [independent evaluation](../../../../../../notes/reviews/2026-12-13-planar-one.md)
regenerates the seeded tensor words and computes all 144,720 ordered
products without the orbit evaluator.
