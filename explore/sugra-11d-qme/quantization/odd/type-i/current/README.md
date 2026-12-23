# One marked current

Use the two interactions of the [interval comparison](../../retained.md#the-remaining-comparison-at-the-two-ends) at order three. The [high terms](../high/) and the [relative gauge momentum calculation](../noncurrent/) reduce their two-gauge difference $U_2$ modulo alternating currents to a current at every remaining two-form count $r\le4$. The two-gauge term is closed in this quotient since
$$
                  \delta U_2=-P\partial_b U_0,\qquad
                  \delta=d_{\rm Lie}-G\partial_b .
$$
Here $b$ is the odd harmonic two-form, $P$ the gauge current, $G$ the gravitational shift and $U_0$ the difference without gauge slots. The replacements are made by subtracting full $\delta$ boundaries and $P\partial_b$ images.

## The fixed-count equation

Let $F$ denote the space of closed two-form jet letters. Put the marked current last. At $r$ unmarked slots the coefficient space before translations is
$$
                 (F\otimes\Lambda^r F)/\Lambda^{r+1}F .
$$
The denominator is exactly the replacement of one alternating slot by the current. Indeed $P$ at momenta $L-v,v$ gives $L\wedge v$ with arbitrary potential $v$. The [translation and gradient argument](../../../wall/current.md#integration-and-gradient-shifts) applies also with strict vector jets of order at least two. With $h$ vectors the translation weight $5(3+h)$ exceeds $5+5h$. Thus the subspace and its quotient can be taken before or after integration. Lie transport preserves the quotient and the gravitational substitution lowers $r$ by one. The latter preserves the alternating subspace since it anticommutes with $P\partial_b$.

The required middle term has $h=7-r$. First use strict vectors. The [dimension calculation](dimensions.py) uses the symmetric powers $H_j$ of the derivative labels. Its vector and form characters at excess $j$ are
$$
            H_{j+1}H_1^*-H_j\quad (j\ge1),\qquad
            H_{j+1}H_1-H_{j+2}\quad(j\ge0).
$$
These remove the divergence and the exact potential, respectively. Take the exterior power in vectors, the displayed current quotient on forms and the alternating translation resolution. At resolution degree $k$ the excess over all slots is $15-2(r+1)-k$. The [Weyl grid](../comparison.md#finite-rank-witnesses) of order nineteen suffices since the total degree with the translation factor is fifteen, the determinant exponent is three and the least exponent even with the Weyl factor is at least $-h-4>3-19$. A different exponent vector congruent to the required one would need a smaller entry.

## Transport on conserved waves

Use conserved momenta $p_i$. A vector has polarization $v_i$ with $p_i(v_i)=0$, a form has value $p_i\wedge u_i$. The [columns](hook.hpp) have three determinants of five covectors each and one evaluation per vector. Each vector momentum occurs at least twice. Put one form momentum and its potential in a determinant together or antisymmetrize their two labels. Alternate all vectors, and independently the unmarked forms. For each target configuration add the evaluation interchanging the first form with the marked one. This kills the whole alternating subspace. Only a lower bound on rank is needed, so no spanning assumption on these tests is required.

Number vectors first, from zero. For $i<j$ use combined momentum $p_i+p_j$. In the [differential](hook.cpp) replace two vectors by the first vector of polarization
$$
            (-1)^{i+j}\big(p_j(v_i)v_j-p_i(v_j)v_i\big).
$$
For vector $i$ and form $j$ replace the form in its own position by one with potential
$$
            (-1)^{i+1}\big(p_j(v_i)u_j-u_j(v_i)p_j\big).
$$
The second equation is the exterior derivative of the contraction with the vector. It applies also to the marked slot. Common translation vanishes by conservation and divergence. The terms of order one in any vector give the traceless linear action and vanish by invariance, as in the [fixed-count comparison](../../../wall/branch.md#translation-comparison-at-fixed-count). Hence these full substitutions test the strict transport map.

The [rank witnesses](verify.log) work over the field with seventeen elements. Lift all but the last momentum to integral covectors, fix the last by conservation and solve a transverse component at a nonzero pivot on each vector. At a zero vector momentum use the zero lift. Thus the tested matrix lifts over the local ring at seventeen. Candidate selection uses preliminary evaluation only. The rank is computed again after differential substitution. The [panel elimination](../noncurrent/matrix.hpp) bounds each floating point dot product by $160\cdot16^2<2^{24}$ with nonnegative integer summands. The vectorized field products use powers of three with $255$ reserved for zero. Each nonzero exponent sum is at most $10\cdot15<255$, and each decoded sum is at most $4095\cdot16<2^{16}$.

## Exact rows

| Unmarked forms $r$ | Strict vectors $h$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 4 | 3 | 405 | 160 | 245 |
| 3 | 4 | 3094 | 872 | 2222 |
| 2 | 5 | 10143 | 2009 | 8134 |
| 1 | 6 | 12083 | 1666 | 10417 |

For positive vectors use the five-translation comparison in the ordinary absolute and linear-relative complexes, retaining the same permutation quotient. In the Hochschild–Serre filtration for the linear $\mathfrak{sl}_5$ the integrated strict vector number is reduced by the linear-field degree. The positive degrees through six are three and five. At degree three the rows are

| $r$ | $h$ | Dimension | Outgoing |
|---:|---:|---:|---:|
| 4 | 0 | 1 | 1 |
| 3 | 1 | 3 | 3 |
| 2 | 2 | 2 | 2 |
| 1 | 3 | 0 | 0 |

All rows reduced by five have negative vector count or zero dimension. At each tested middle space the ranks exhaust the dimension. Since the transport differential squares to zero, its cohomology vanishes there over the rationals, hence also in the positive-vector complex after the linear-field comparison.

Start at the greatest remaining $r$. Lift a primitive of its transport term and subtract the **full** $\delta$ boundary. Its gravitational component enters the next equation. At one unmarked form the last rank equality is
$$
                         12083-1666-10417=0 .
$$
Descend from four through one. At $r=0$ the current quotient is zero. Sum these lifts with the earlier lifts modulo currents. The remainder is alternating at every count. For polynomial integrated terms $W_2,W_0$ with respectively two and zero gauge slots this gives one identity
$$
                   U_2=\delta W_2+P\partial_b W_0 .
$$
The [bulk change of generators](../../retained.md#the-first-physical-equation) now applies with this same $W_0$.

Run `python3 -IB replay.py` with C++20 and Accelerate or CBLAS. The replay computes the dimensions before the rank tests and compares all rows with the recorded output.
