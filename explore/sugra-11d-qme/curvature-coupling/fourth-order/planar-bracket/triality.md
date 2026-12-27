# Rank-one five-dimensional Chern–Simons theory and triality

At gauge rank $K=1$ specialize the [regular five-dimensional bulk interaction](../../../../line-defects/m2-fusion/bulk.md). Use its Moyal parameter $e$ and denote its original loop parameter by $\delta$ as in the [matrix ribbon calculation](../../../../../deepen/moyal/). On three scalar inputs write $J(x)$ for this cubic, where $x$ is the determinant of the first two incoming momenta. The two holomorphic directions are identified in their respective volume orders. In particular $J(x)=2\sinh(ex/2)$ at $\delta=0$.

The [M2 line parameters](../../../../line-defects/m2-fusion/) specialized from the matrix family satisfy
$$
 \epsilon_1=\frac{\delta}{4\pi^2},\qquad
 \epsilon_1+\epsilon_2+\epsilon_3=0,\qquad
 e^2=-\epsilon_2\epsilon_3 .
$$
This uses specialization of the full family. At rank one alone the traceless line inputs used to fix the dictionary are absent. In the signs of [Gaiotto–Rapčák, (2.3)](https://arxiv.org/pdf/2012.04118v1) put
$$
 \sigma_2=\tfrac12(\epsilon_1^2+\epsilon_2^2+\epsilon_3^2)
          =e^2+\epsilon_1^2,\qquad
 \sigma_3=\epsilon_1\epsilon_2\epsilon_3=-e^2\epsilon_1.
$$

**At every order the normalized scalar cubic $J(x)/e$ depends on the three parameters only through $\sigma_2,\sigma_3^2$.** Here division means cancellation in the polynomial family before specializing $e=0$. The original interaction at $e=0$ is zero. The result is equality of the reduced bulk equations and their selected cubic solutions. It does not identify the full eleven-dimensional fields with an Omega background.

## The two parameters from diagrams

Only odd determinant powers occur by skew symmetry, and the [polynomial family](../../../../line-defects/m2-fusion/bulk.md) gives a factor of $e$ in each. At rank one the tensors $\pi^*D_3,D_3,S_{0,3}$ of the [weight-four graph calculation](../../../../line-defects/m2-fusion/projection.md) have scalar coefficients $0,2,1$. Therefore
$$
 \begin{aligned}
 [x]\,J(x)/e &=1,\\
 [x^3]\,J(x)/e
 &=\frac13\left(\frac{e^2}8+\frac{13\delta^2}{1280\pi^4}\right)
    -\frac{\delta^2}{1280\pi^4}
 =\frac{\sigma_2}{24}.
 \end{aligned}                                                  \tag{1}
$$
At $n$ loops each term in the unrooted curvature contains $2n+2$ cubics. Substituting $J=e(J/e)$ and canceling the common $e^2$ changes the loop factor to $(e^2\delta)^n$. Only even loops occur. In the [heat normalization of the reduction](reduction.md#couplings-and-tree-normalization) this gives
$$
 \hbar_5^2=e^4\delta^2=16\pi^4\sigma_3^2,\qquad
 (-1)^r\left(\frac{\hbar_5}{8\pi^{5/2}}\right)^{2r}
 =\left(-\frac{\sigma_3^2}{4\pi}\right)^r .                       \tag{2}
$$

For the normal endomorphism $M$ of the [eleven-dimensional field strength](README.md) let $d=-\operatorname{tr}M^2/2$, $V=(\operatorname{tr}M^3)^2$ and $s=\lambda g$. Equations (1) and (2) agree with the supergravity reduction under
$$
 \boxed{\displaystyle \sigma_2=24sd,\qquad
 \sigma_3^2=-1536s^3V .}                                        \tag{3}
$$
These are exactly the symmetric invariants obtained by multiplying the three eigenvalues of $M$ by a common scalar whose square is $-24s$, since $\operatorname{tr}M^3=3\det M$. The two graph calculations fix the same scaling. Even loop order cannot fix the sign of $\sigma_3$. In particular (3) gives $\hbar_5^2=-g^4(\det M)^2\hbar^2/(64\pi^6)$ using the calibrated relation for $s^3$.

Now $J/e$ satisfies the [scalar equation](all-orders.md#the-scalar-equation) with exactly the first two coefficients in (1). By the [uniqueness argument](all-orders.md#detecting-a-closed-symbol-by-one-coefficient), the entire cubic equals $F$ with (3) substituted. Every occurrence of $s^k d^{k-3j}V^j$ is replaced by $(\sigma_2/24)^{k-3j}(-\sigma_3^2/1536)^j$. This proves invariance under every permutation of the three $\epsilon_i$ and gives, for example,
$$
 [x^7]\,J(x)/e
 =\frac{\sigma_2^3}{322560}
 +\frac{323\,\sigma_3^2}{1037836800}.
$$
This also fixes the common scaling used to [test the Yangian projections](comparison.md) at the level of the selected bulk and line parameters. The [ordered Wilson calculation](endpoint.md) tests the relation to nonlinear line operators separately.

Conversely the [zero pairs of the normalized cubic](zero-sums.md) determine the unordered triple of line parameters up to simultaneous sign. Two inverse power sums suffice, including at $\sigma_2=0$.

## Independent ribbon check

At determinant power $2k+1$ let $C_{2k-1}$ denote the rank-one coefficient of $\delta^2 e^{2k-1}x^{2k+1}$ in the unnormalized $J$, divided by $-1/(64\pi^4)$. The [four trace channels](../../../../../deepen/moyal/boundary_coefficients.py) contribute twice the disk and twice the genus-one single trace, three times the double trace and once the triple trace. These multiplicities count the cyclic, singleton-pair and singleton assignments of the three scalar inputs.

From (3), the terms at most quadratic in $\sigma_3$ are
$$
 [x^{2k+1}]\,J(x)/e
 =\frac{\sigma_2^k}{4^k(2k+1)!}
 -\frac{b_k\,\sigma_2^{k-3}\sigma_3^2}{1536\cdot24^{k-3}}
 \pmod{\sigma_3^4}\qquad(k\ge3).
$$
Here $b_k$ is the coefficient from the [two reduced theta integrals](theta.md). Comparing the $\delta^2$ terms gives the identity
$$
 b_k=1536\cdot24^{k-3}
 \left(\frac{k}{4^k(2k+1)!}+\frac{C_{2k-1}}4\right).
$$
The first summand removes the variation of the classical Moyal parameter. For $k=1,2$ the same parenthesis is zero with $C_1=-1/6$ and $C_3=-1/240$.

The [replay](triality.py) uses the original collinear ribbon probe with 40 genus-one phases per shape and its original Dirichlet functional. It computes powers in FLINT and checks the low orders against the original polynomial implementation. All entries through $e^{17}\delta^2$ reproduce the [soft calculation](reduced.log) exactly. Run `python3 -IB triality.py | cmp - triality.log` with SymPy, python-flint and the repository directories `deepen/moyal`, `deepen/deform/code` and `deepen/o3/code`.
