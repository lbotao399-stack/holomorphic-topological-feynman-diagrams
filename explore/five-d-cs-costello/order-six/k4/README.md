# All twelve sixth-order contacts reducing to a tetrahedron

The earlier [series and parallel reduction](../ladders/README.md)
partitions the 4,420 six-loop graphs by final vertex count. Exactly
twelve have four vertices left. Every terminal vertex then has degree
at least three in a simple graph, hence the terminal graph is $K_4$.
Reducing the [original chains](../census/graphs_10.json) in both
orders gives precisely **3–10 and 55–58**. This completes the first
non-series-parallel family of bare contacts in the sixth-order sum.

For all twelve graphs the signed kernel and every finite product of
original currents at rational balanced external momenta have the form
$$
 a\pi^3+b\pi^5,\qquad a,b\in\mathbb Q .
$$
The [bare polynomials](kernels.json) include arbitrary balanced
momenta. With $[p_i,p_j]$ the determinant of the two momenta, each
record $[i,j,a,b]$ multiplies the indicated pair of periods by
$[p_0,p_1]^{6-i-j}[p_3,p_2]^i[p_0,p_2]^j$ in original vertex order.
For example the kernels on graphs 6 and 55 are respectively
$$
 [p_0,p_1]^3[p_3,p_2]^3
 \left(\frac{187\pi^3}{2857680000}-\frac{\pi^5}{152409600}\right),
 \qquad
 [p_0,p_1]^3[p_3,p_2]^3
 \left(-\frac{13\pi^3}{59270400}+\frac{\pi^5}{45158400}\right).
$$

## Calculation and controls

1. [Original chart](original.md) fixes the sign against the full
   nineteen-edge heat density. [Local calculation](local.md) integrates
   the three extra cycle directions by contracting the sheared
   Pfaffian with the two holomorphic blocks.
2. [Core calculation](base.md) gives five distinct exterior products
   with a total of 10,727 numerator terms. Changing a parallel split
   changes a tail domain and a beta factor. Counting each graph once
   gives 21,460 terms.
3. [Single momentum cut](period.md) evaluates the remaining tetrahedral
   periods with one half-integral edge. A cancellation over recursion
   paths bounds the regulator poles at every level. The
   [exhaustive check](period_checks.json) covers 56,189 scalar orbits,
   34,129 dimension identities and 204,774 marked identities.
4. [Original currents](currents.md) gives the finite integral for
   repeated and mixed words. The [second calculation](verify_assembly.py)
   integrates the arm variables by multinomial moments, checks all
   192 parallel exchanges and 1,512 signed automorphisms, and rebuilds
   the physical checkpoint in two ways.
5. The [independent calculation](../../../../notes/reviews/2026-12-13-k4-six.md)
   uses incidence minors in the original metric and a different scalar
   reduction. Among all 288 assignments the integrated geometric
   values have 88 positive, 104 negative and 96 zero entries.

## Physical sum

After removing the [common factor](original.md)
$(\epsilon\pi\nu)^3$, the twelve original graphs contribute the following
[coefficients](assembly.json) before division by the determining value 64.
Both the 288-assignment sum and its reduction to 24 weighted requests
give this table, with $N$ the defining representation dimension.

| Power of $N$ | Rational part | Coefficient of $\pi^2$ |
|---:|---:|---:|
| 0 | $-1015166/1719073125$ | $7687/130977000$ |
| 2 | $-61133/8595365625$ | $929/1571724000$ |
| 4 | $1737739/42865200000$ | $-45281/6706022400$ |
| 6 | $-1687031/2829103200000$ | $-241/12875563008$ |

The [updated partial sum](verified.json) adds this table divided by
64 to the [preceding result](../quadratic/assembly.json).
The unsolved six-loop terms have 6, 8 or 10 terminal vertices.
The [complete coefficient](../README.md) remains open.

## Reproduction

Run in this directory with Python, python-flint, NumPy, SymPy and NetworkX.
The checks read the committed results without updating them.

~~~sh
python -B original.py
python -B local.py
python -B check_period.py
python -B integrate.py
python -B currents.py
python -B verify_assembly.py
python -B ../../../../notes/reviews/2026-12-13-k4-six.py
~~~
