# Measuring the bulk curvature coupling with a mixed hexagon

Use the [exceptional primary theory](README.md) and keep the vector cubic and mixed quintic of [the order-three solution](third.md). The fifth-order equation fixes the remaining one-trivector gravitational quintic. Compare this result with the [strict interval action](../../sugra-11d-qme/walls/slab.md#strict-interval-action), initially keeping the coefficient $\lambda$ of $C\wedge c_4$ free. Here $\lambda$ is the **eleven-dimensional** coupling. The ten-dimensional variation coefficient is denoted by $\lambda_{10}$ as in the interval calculation.

## Two mixed experiments

Take wave momenta $p_0,\ldots,p_4$ to be the ordered coordinate covectors, with $p_5$ minus their sum. On slots zero and one use the first Cartan coordinate $X$ of one $E_8$ in the [root realization](fourth.md#two-cartan-tests). For even $j>0$,
$$
 C_j=\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^j)
     =28+128\,2^{-j},\qquad
 C_2=60,\quad C_4=36,\quad C_6=30 .
$$
Indeed 28 rotation roots have first coordinate $\pm1$ and all spin roots have first coordinate $\pm1/2$. Thus $a_1=C_2/60=1$, $a_2=0$.

On slots $i=2,3,4,5$ put vectors $v_i$ with $p_0(v_i)=-1$, $p_{j_i}(v_i)=1$ and other entries zero. The two lists of targets are
$$
               (j_2,j_3,j_4,j_5)=(3,4,5,2),\qquad (3,2,5,4).
$$
Each row sums to zero and has zero diagonal. The first test has no reciprocal pair of vectors. The second has two.

Compute the heat terms directly. Fix slot zero and order the other five slots cyclically in all $120$ ways. For each order let $S_k$ be the cumulative momentum through position $k$, and $x_k$ the corresponding edge fraction. For the vector in position $l$ the outgoing current evaluates to
$$
     \sum_{\substack{0\le k\le5\\\mathrm{cycle\ edges}}}
                  x_k(S_l-S_k)_a v_i^a .
$$
The incoming value is equal by transversality. Expand the four factors. For exponents $m_k$ of sum four the simplex integral of the monomial is $\prod_k m_k!/9!$. The [integer sums over orders](measure.log) are $504,2520$. No closed loop can contain a gauge vertex here. With the [unoriented heat sign and unit](../gravity/README.md#integrating-the-currents) the two reduced coefficients are therefore
$$
   \frac{60}{2}\frac{504}{9!}=\frac1{24},\qquad
   \frac{60}{2}\frac{2520}{9!}=\frac5{24}.
$$

## What is forced

For the tangent curvature argument $R$ put $p=\operatorname{tr}R^2$, $u=\operatorname{tr}R^4$. On each wave $R_i$ is the Jacobian with components $v_i^a(p_i)_b$. In the first experiment four of the 24 trace orders close the four-cycle. In the second, eight pair orders close the two reciprocal pairs. The polarized values of $(u,p^2)$ are therefore $(1/6,0)$ and $(0,1/3)$.

The two-gauge insertion in the quintic has factor $a_1+a_2$ in the [quartic convention](../../sugra-11d-qme/walls/slab.md#disk-and-loop-units). The factor 15 in the six-field product cancels the 15 placements of the gauge pair. The vector insertion has factor $-p$ since the vector cubic has $6b_2=-2$. Its product with the fixed mixed term $-(a_1+a_2)p/2$ contributes zero in the first experiment and $1/6$ in the second. Thus the required quartic coefficients are
$$
 [u]\;:\quad 6\cdot\frac1{24}=\frac14,\qquad
 [p^2]\;:\quad 3\left(\frac5{24}-\frac16\right)=\frac18 .
$$

There is no assumption of a trace ansatz for uniqueness. At $\mu^4 A^2$ the external length is fourteen. The [six-field graph argument](../gravity/classification.md#graphs-and-local-vertices) leaves only the mixed hexagon and two trees. The tree with the vector insertion into the mixed quintic is already fixed. The other inserts the two-gauge variation of $b=B_\eta$ into the unknown quintic. The cyclic transgression of
$$
          a_1^2-a_1 a_2+a_2^2
          -\tfrac12(a_1+a_2)p+\tfrac18p^2+\tfrac14u
$$
solves the entire projection at arbitrary conserved momenta by [polarization of the six-field polynomial](../gravity/classification.md#sufficiency-and-the-four-couplings). Subtract this particular solution. The difference is linear in $b$ and is zero upon replacing it by $P=D_1+D_2$ in every two-gauge test.

Indeed at momentum $q$ the gauge insertion supplies $z\wedge(q-z)$ for every covector $z$, up to a nonzero kinetic pairing. This detects every closed two-form for $q\ne0$. For a polynomial proof at all momenta, replace $b$ by $\partial$ of an unrestricted potential. This substitution is the Koszul embedding of the second syzygy in the free module of one-form potentials. Its kernel after imposing total momentum is a quotient of first total-momentum homology with the first syzygy in place of $b$. That group has weight at most five by [the shift calculation](columns.md#passing-to-the-integrated-equation). The quintic has weight twenty-five. The polynomial identity with arbitrary $z$ says exactly that the potential substitution is zero. Hence the difference vanishes in the integrated complex. This proves uniqueness for the chosen mixed representative. The same factorization gives the pure six-vector equation at order seven.

## All transverse waves

Here is a [second calculation](review/degree5/all_waves.py) without a trace assumption on the loop. Allow every $j_i\in\{1,2,3,4,5\}\setminus\{i\}$. At fixed $i$ these four rows form a basis of the hyperplane $p_i(v_i)=0$. In each cyclic order let $d$ be the position of the target. The partial sums on $v_i$ are $-1$ on the prefix $[0,d)$ and zero on the suffix $[d,6)$. Thus the current is the prefix mass when the vector comes after the target, and minus the suffix mass otherwise.

For the four chosen intervals $I_i$, the absolute simplex numerator is
$$
       \sum_{\substack{\sigma\in S_4\\\mathrm{permutations}}}
            \prod_{\substack{c\ \mathrm{cycle}\\\mathrm{of}\ \sigma}}
                 \left|\bigcap_{i\in c} I_i\right|.
$$
Indeed $\prod_k m_k!$ counts permutations preserving the edge assignment, so each cycle chooses one common edge. Restore the four signs and sum over orders. Evaluate the two trees separately by counting trace orders as above. The [complete test](review/degree5/all_waves.log) gives

| Assignments | Numerator | Mixed quintic tree | Gravitational quintic tree |
|---:|---:|---:|---:|
| 247 | 0 | 0 | 0 |
| 6 | 504 | 0 | $1/24$ |
| 3 | 2520 | $1/6$ | $1/24$ |

In every row the sum of the trees is $30/9!$ times the numerator. An invertible change of the five independent momenta preserves these pairings and multiplies the common wedge by its determinant. Polynomial continuation on transverse waves gives the identity at dependent momenta as well. Indeed away from zero individual momenta the transverse constraints form a vector bundle over the momentum space with total momentum zero. When one or more individual momenta vanish, vary each zero momentum inside the annihilator of its vector, compensating with the other momenta and varying their transverse vectors. If all momenta vanish, the common fivefold wedge vanishes directly.

## An independent bulk normalization test

Keep the common endpoint coefficient $\rho$, the bulk cubic coupling $g$ and the stationary transfer of [the strict interval model](../../sugra-11d-qme/walls/slab.md). Assume its stated interaction content in this projection. The endpoint curvatures have symbols $L_i=a_i-p/2$. The gauge-normalized quartic from the interpolation and the curvature coupling is
$$
 \begin{aligned}
 L_1^2-L_1L_2+L_2^2+\frac{6\lambda}{g\rho^2}c_4
  &=a_1^2-a_1a_2+a_2^2-\tfrac12(a_1+a_2)p\\
  &\quad+\left(\tfrac14+\frac{3\lambda}{4g\rho^2}\right)p^2
                     -\frac{3\lambda}{2g\rho^2}u .
 \end{aligned}
$$
Here $c_4=(p^2-2u)/8$ for trace-free curvature. The two measurements independently give
$$
       \frac{\lambda}{g\rho^2}
           =-\frac23\cdot\frac14
           =\frac43\left(\frac18-\frac14\right)
           =-\frac16.
$$
The first measurement alone is insensitive to the vector insertion. Even the $p^2/4$ from the interpolation drops out on that input.

Use the gauge hexagon to fix the disk product. With $\hbar$ the eleven-dimensional loop parameter, the [interval units](../../sugra-11d-qme/walls/slab.md#disk-and-loop-units) give
$$
 4g\rho^2=-\frac{\hbar}{2\rho(2\pi i)^5},\qquad
 \boxed{\displaystyle
     \frac{\lambda^3}{g\hbar^2}
       =-\frac{1}{6^3\,8^2(2\pi i)^{10}}
       =\frac{1}{14\,155\,776\,\pi^{10}} .}
$$
This uses neither the downstairs value of $\rho$ nor the bulk two-loop integral. Substitution into the [independent eleven-dimensional class](../../sugra-11d-qme/curvature-coupling/third-order/comparison.md) gives
$$
     \frac{g\hbar^2}{\pi^{10}}
            \left(\frac{3\,483\,648}{14\,155\,776}-\frac{63}{256}\right)=0 .
$$
The inference assumes the specified endpoint action and excludes an independent additional local curvature coupling on the interval in this projection. It does not construct a quantum boundary condition.

Run `python3 -IB measure.py | cmp - measure.log` for the [two simplex integrations](measure.py), trace polarizations and coupling tests.
