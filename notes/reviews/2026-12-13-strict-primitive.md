# Direct evaluation of the differentiated curvature primitive

The [strict seven-input solution](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/ward.md)
has a one-form sector in a different basis from the earlier
[current solver](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/../README.md).
I checked the counts of all eight spaces independently, the constant
action in each sector, and the full two insertion sums on both
published cycles. This check uses the supplied basis indices and
numerators. The proof for arbitrary momenta uses the separating ranks
in the solution, including the earlier 358-dimensional current test.

## Dimensions without packed coefficients

Use a primitive seventeenth root in the field in the [receipt](2026-12-13-strict-primitive.json).
At cost $2j-2$ the dual divergence-free vector jet has character
$h_j V^*-h_{j-1}$ and at cost $2j-1$ the closed form jet has
$h_{j+1} V-h_{j+2}$. Here $V$ denotes the defining character in the
index convention of the solution, and $h_j$ its complete symmetric
power. The first subtraction is the divergence relation and the second
is the kernel of exterior differentiation on potentials. Omit the
nonpositive costs. Take exterior powers of the entire vector series and
symmetric powers of the entire form series. For power $k$, multiply the
series for order $k-i$ by the original series with all variables,
including the cost variable, raised to $i$. Sum for $1\le i\le k$
and divide by $k$, inserting $(-1)^{i-1}$ for exterior powers.
This is the logarithmic derivative of the finite product of the
individual weight factors. The computation truncates only in cost.

Use $x$ vectors, $7-x$ forms, $b=x\bmod 2$ distinguished constant
forms and exterior degree $s$. Read cost $5+2s+b$, multiply by
$\Lambda^s V^*$ and, when $b=1$, by $\Lambda^2 V=\Lambda^3 V^*$
on the special linear torus. The Weyl weight is the product over
ordered pairs $i\ne j$ of $1-z_i/z_j$, for diagonal entries $z_i$.
Repeated entries therefore vanish. The finite torus average on
ordered entries divided by $5!$ is exactly the sum on the 364
unordered tuples divided by $17^4$.

Indeed, subtract the common determinant exponent $(8-x+b)/2$ from
each weight coordinate. The centered weights sum to zero. The finite
torus selects coordinates all congruent modulo 17, hence all zero
modulo 17. Each is bounded below by
$-4-x-1-(8-x+b)/2>-17$, so all are exactly zero. Finally the
multiplicity is at most the dimension before Weyl extraction.
At cost at most sixteen every individual jet has dimension at most
$5\binom{14}{4}<5\cdot2000$. Thus
$32\cdot10\cdot(16\cdot5\cdot2000)^7$ bounds the total and is smaller
than the prime. All 48 dimensions coincide exactly.

## The signs and the two cycles

In the constant action, move the $i$th vector to the final vector
position before converting it to a form. The initial vector count
is odd, so the parity with zero-based indices is $(-1)^i$. Form
slots commute. The other action creates a first vector by contraction
of $f\wedge p\wedge\alpha$ into the inverse volume. The sign between
the two actions is negative because the Lie derivative has a minus
sign and the two choices of the constant in the quadratic term remove
its half. This gives the stated equation for all four counts, including
the first where no upward action occurs. The [new tests](2026-12-13-strict-primitive.py)
use independent conserving waves and linear combinations of the ten
coordinate two-forms. All 140 summands are nonzero in the test field.
Their twenty signed sums vanish. These are controls on the exact
characteristic-zero equations, without extrapolating from samples.

For the one-form part, the [reader](2026-12-13-strict-primitive.cpp)
uses the column generator only for the labeled contractions. It
evaluates determinants by fraction-free elimination. Reconstruct the
four-current by multiplying the determinant of its pairing matrix
by the four-momentum cofactor vector. Inserting it into the
six-current uses a potential with momentum minus the sum of all
nine momenta. In the reverse insertion the potential paired with
the inner six-current has momentum minus the sum over **its six
slots only**. Its polarization is obtained by applying the outer
four-current to each coordinate vector in the first position.
The sign in either insertion counts inversions in the selected
unshuffle. This procedure evaluates the original polarized sums
using the new strict primitive, including both values of the varied
momentum in every polarization.

On the 60-node cycle the two signed numerators are $-7680,11136$,
with denominator 60. With the minus in the primitive and the negative
cycle factor their sum gives
$$
 60480(-7680+11136)/60=3\,483\,648 .
$$
On the other 77 nodes the individual contractions are listed as
weighted sums in the receipt. The total again agrees exactly with
the earlier primitive. Both pairings test the same cohomology direction.
The exchange of the primitive is therefore a check on the normalization,
without any inference that the kernel of that pairing vanishes.

~~~sh
cd notes/reviews
python3 -B 2026-12-13-strict-primitive.py | cmp - 2026-12-13-strict-primitive.json
~~~
