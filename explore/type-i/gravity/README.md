# The six-field gauge and gravitational anomaly on a fivefold

For a gauge Lie algebra $\mathfrak g$ with invariant nondegenerate kinetic form, a single set of six divergence-free Beltrami waves gives
$$
 \boxed{\displaystyle
       -\frac{\dim\mathfrak g}{60480}+\frac{31}{3780}
       =\frac{496-\dim\mathfrak g}{60480}.}
$$
The terms are respectively the open and closed hexagons in the [reduced heat convention](../README.md#the-hexagon). Every allowed local tree correction in the [primary grading](classification.md) vanishes on these waves. This evaluates the contribution discussed in [Costello–Williams, Remark 5.1](https://arxiv.org/pdf/2110.14616v1#page=16).

For $\mathfrak{so}_{32}$ the whole answer factors. Write $X$ for the gauge argument in the vector representation and $R$ for the traceless Jacobian argument on the holomorphic tangent space. The traces below are in these two defining representations. With the same overall factor $-1/(6!(2\pi i)^5)$ as the pure gauge characteristic polynomial, the polynomial multiplying that factor is
$$
\frac{15}{2}
\left(\operatorname{tr}X^2-2\operatorname{tr}R^2\right)
\left(\operatorname{tr}X^4
 -\frac14\operatorname{tr}X^2\operatorname{tr}R^2
 +\frac14\operatorname{tr}R^4+\frac18(\operatorname{tr}R^2)^2\right).
$$
The [noncommuting colour replay](sew.log) cancels the gauge, mixed and gravitational coefficients separately. The [D9 and O9 charges](charge.md) give both factors. The [heterotic bracket calculation](wick.md) independently gives relative coefficient $-2$. The [six-field classification](classification.md) also admits $\mathfrak e_8\oplus\mathfrak e_8$, with a different quartic. The test includes arbitrary local quintics of the prescribed grading. It does not assert anomaly cancellation at higher arity for the exceptional algebra.

## Ordered wheel

Use the [primary interactions (38), (42), (43)](https://arxiv.org/pdf/2110.14616v1#page=13), with the gauge trace in the kinetic term and Beltrami coupling taken in the same bilinear form. Denote the gauge field by $A$, the vector by $\mu$ and the three-vector by $\eta$. Keep only $A,\mu$ external. Label the six incoming momenta $p_0,\ldots,p_5$ of sum zero. At a vector insertion let $v_i$ be its polarization, $p_i(v_i)=0$, and use
$$
                     (R_i)^a{}_b=v_i^a(p_i)_b .
$$
For a labelled coefficient take the symmetric polarization of the polynomial, multiply by $\det(p_0,\ldots,p_4)$, and restore $-1/(2\pi i)^5$ for the physical heat convention. Thus the component with $k$ specified vector slots uses the bidegree-$(6-k,k)$ polynomial divided by $\binom6k$ before separate polarization.

The heat and odd-slot signs are those of the pure gauge hexagon. At each vertex order the odd flags as external, incoming, outgoing. In the open loop a gauge vertex propagates by the adjoint action. At a Beltrami vertex, alternating the two internal arguments cancels the $1/2$ in (43) since the outgoing and incoming currents differ by $p_i$. The multiplier up to the common direction sign is
$$
           \alpha_i=y_{i-1}(v_i)=y_i(v_i),\qquad y_i-y_{i-1}=p_i ,
$$
in cyclic order. Derivatives on opposite ends have opposite signs. Reversing the open direction transposes the adjoint matrices and reverses the differentiated current. Only even numbers of each species survive below. The unrooted divisor $12$, the alternating $6!$ assignments and the simplex volume $1/120$ leave one half the average over orders and normalized simplex fractions.

In the closed loop each vertex has one internal vector and one internal three-vector. At a vertex with incoming vector $w$, the two placements in $\eta\mu\mu/2$ cancel the denominator. The outgoing divergence gives
$$
          \iota_{y_i}(v_i\wedge w)=\alpha_i w-y_i(w)v_i .
$$
This maps into $\ker y_i$. On $\ker y_{i-1}$ it equals $(\alpha_i\,1-R_i)w$. On the ambient vector space
$$
         y_i(\alpha_i\,1-R_i)=\alpha_i y_{i-1}.
$$
Consequently the trace around the constrained cycle is the ordered ambient trace of the product minus $\prod_i\alpha_i$. First use nonzero currents and then polynomial continuation. The cubic and divergence can both be read with the opposite direction. The internal three-vectors give the dual trace in reversed order by the volume pairing. They have the same odd coefficient parity as the vectors and the open letters. The two orientations cancel the half, so the closed contribution is one constrained trace. [Exterior-coordinate test](closed.py) · [Both orientations](closed.log).

## Integrating the currents

Choose six independent uniform points on the unit circle with parameters $\phi_i$ modulo one. Fixing a label as origin gives uniform cyclic order and the uniform simplex law on edge gaps. The piecewise constant function of zero mean with jumps $p_j$ is
$$
 y(\phi)=\sum_{\substack{j=0,\ldots,5\\\mathrm{marked\ points}}}
   p_j\left(\frac12-\{\phi-\phi_j\}\right).
$$
The braces denote fractional part. Between marks its derivative is zero by conservation. Thus it solves exactly the two Kirchhoff conditions. In $\alpha_i$ the self term drops out. Expand the product of the scalar insertions. Choosing the momentum $p_j$ at vertex $i$ gives an arrow $i\to j$ and factor $p_j(v_i)$. An insertion with no incoming arrow integrates to zero by the mean-zero kernel. Every scalar insertion must therefore have exactly one incoming arrow. None can end on a gauge vertex or on a vertex supplying an explicit matrix $R_i$ in the ambient trace. Those remaining matrices consequently have independent uniform order, giving a symmetrized trace.

A directed cycle of length $m\ge2$ contributes the trace of the $m$th power of the mean-zero inverse derivative on the circle. Its Fourier eigenvalues give
$$
 \sum_{\substack{n\in\mathbb Z\setminus\{0\}\\\mathrm{Fourier\ modes}}}
    (2\pi i n)^{-m}
 =\begin{cases}
 0 & m\ \text{odd},\\
 -1/12 & m=2,\\
 1/720 & m=4,\\
 -1/30240 & m=6.
 \end{cases}
$$
[charge.py](charge.py) obtains the same numbers by integrating the preceding kernel and subtracting its mean at each step. Each cycle carries the corresponding trace of the rank-one Jacobians in reversed arrow order. For two, four and six vector slots, the diagonal scalar moments in the argument $R$ are respectively
$$
 \begin{aligned}
 &-\frac{\operatorname{tr}R^2}{12},\\
 &\frac{\operatorname{tr}R^4}{120}+\frac{(\operatorname{tr}R^2)^2}{48},\\
 &-\frac{\operatorname{tr}R^6}{252}
 -\frac{\operatorname{tr}R^2\operatorname{tr}R^4}{96}
 -\frac{5(\operatorname{tr}R^2)^3}{576}.
 \end{aligned}
$$
The last line counts $120$ six-cycles, $90$ permutations of type $(4,2)$ and $15$ of type $(2,2,2)$. The closed trace contributes four times this last line, plus the terms with two, four and six explicit $R_i$ factors. Those have multiplicities $15,15,1$. The result is
$$
              \frac{62}{63}\operatorname{tr}R^6
              -\frac76\operatorname{tr}R^2\operatorname{tr}R^4
              +\frac5{18}(\operatorname{tr}R^2)^3 .
$$

For $C_j=\operatorname{Tr}_{\mathrm{ad}}((\operatorname{ad}X)^j)$ and $d=\dim\mathfrak g$ the combined coefficient is
$$
 \begin{aligned}
 &\frac{C_6}{2}
 -\frac58 C_4\operatorname{tr}R^2
 +C_2\left(\frac{\operatorname{tr}R^4}{16}+
            \frac{5(\operatorname{tr}R^2)^2}{32}\right)\\
 &\quad+\frac{496-d}{504}\operatorname{tr}R^6
 -\left(\frac d{192}+\frac76\right)\operatorname{tr}R^2\operatorname{tr}R^4
 +\left(\frac5{18}-\frac{5d}{1152}\right)(\operatorname{tr}R^2)^3 .
 \end{aligned}
$$
At $d=496$ the last two coefficients are $-15/4,-15/8$. The orthogonal identities are $C_2=30\operatorname{tr}X^2$, $C_4=24\operatorname{tr}X^4+3(\operatorname{tr}X^2)^2$, $C_6=15\operatorname{tr}X^2\operatorname{tr}X^4$. Substitution gives the stated product.

## Six conserved waves

Take $p_0,\ldots,p_4$ the ordered unit covectors and $p_5$ their negative sum. With labels modulo six require
$$
              p_j(v_i)=\delta_{j,i+1}-\delta_{j,i+2}.
$$
Here $\delta$ is the Kronecker delta. Each row sums to zero and the diagonal vanishes. A six-cycle following steps of one or two has total step six or twelve. The first case gives the unique cycle of unit weight. The second gives two three-cycles and integrates to zero. There are no reciprocal pairs. Thus the open answer per generator is $-1/(2\cdot30240)$. The constrained closed answer is
$$
                 -\frac4{30240}+\frac1{120}=\frac{31}{3780}.
$$
Thus the dimension is detected on genuine traceless rank-one Jacobians, without treating traces of five-by-five matrices as independent.

[Direct heat replay](waves.py) uses all $120$ cyclic orders and solves for the original currents. To integrate a homogeneous polynomial $f$ of degree $k$ in the six edge fractions, sum all forward differences of total order $k$ at zero. A monomial of multi-degree $\beta$ contributes its coefficient times $\prod_i\beta_i!$. By the binomial series the unnormalized simplex integral is therefore
$$
 \frac1{(5+k)!}
 \sum_{\substack{\gamma\in\mathbb N^6,\ |\gamma|\le k\\
                  \mathrm{difference\ nodes}}}
 (-1)^{k-|\gamma|}\binom{5+k}{k-|\gamma|} f(\gamma).
$$
Indeed the sum of the products of the component binomials with lower entries $\gamma_i$ has generating series $z^{|\gamma|}/(1-z)^{6+|\gamma|}$. No characteristic-class coefficient is used in this integration. Each current component on these nodes has magnitude at most six, so the open scalar is bounded by $60$ and the absolute row sum of each closed matrix by $120$. The trace bound $5\cdot120^6<2^{60}$ permits signed 64-bit matrix products. The signed quadrature uses arbitrary-precision integers. [Exact roots and mixed tests](waves.log).

## Replay

Use Python 3.10 or newer with NumPy and SymPy.

~~~sh
./replay.sh
~~~
