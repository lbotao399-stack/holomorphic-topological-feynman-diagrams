# A terminating choice of Riesz bounds by electrical elimination

The [factorial reduction](factorial.md) leaves a sum of monomials
on an ordinary grounded graph. There is an upper bound by a product
of gamma functions for **each integrable monomial**, with a rule
that never encounters a divergent intermediate star. One initial
network determines all the splits. We also give a lower bound
using its tree polynomial.

Let a connected simple graph have $h+1$ vertices and positive edge
powers $a_e$ summing to $hq$. Use a positive integer dimension $2q$.
The determinant $U(t)$ is the sum over spanning trees of the product
of their conductances. Fix any one conductance to one and integrate
the others with ordinary positive measure $d\Omega$. Assume
$$
 I=\int\frac{\prod_e t_e^{a_e-1}}{U(t)^q}\,d\Omega(t)<\infty .
$$
At sixth order $h=6$ and $q=15/2$. All nonzero terms of the
collected numerator in the factorial formula meet this hypothesis.

## The bounds

Choose positive $c_e$ such that the effective resistance $R_{ij}$
between the ends of each edge $e=ij$ satisfies
$$
                         a_e=q c_e R_{ij}.                        \tag{1}
$$
Here and below effective resistance is the voltage drop for
one unit of current from $i$ to $j$. The proof below gives existence
and uniqueness up to a common scale. Maintain the network and the
edge powers as follows, merging parallel edges by adding both
conductances and exponents. With more than two vertices left,
choose a vertex of minimum incident power sum $S$. Write $a_i,c_i$
for its incident powers and conductances, indexed by neighbours,
and put $C=\sum_i c_i$, $T=S-q$. Add to each neighbour pair $ij$
the conductance $c_i c_j/C$ and the power
$$
       \beta_{ij}=q\frac{c_i c_j}{C}R_{ij}.
$$
Delete the chosen vertex and its incident edges. At this step put
$r_i=a_i-\sum_{j\ne i}\beta_{ij}$, using symmetric indices.
Record the factor
$$
 K=\frac{\Gamma(T)}{\Gamma(q-T)}
     \prod_i\frac{\Gamma(r_i)}{\Gamma(a_i)}
     \prod_{i<j}(\beta_{ij}/T)^{\beta_{ij}} .                     \tag{2}
$$
At every step $0<T<q$, $\sum_{i<j}\beta_{ij}=T$ and
$r_i=c_i(q-T)/C>0$. Stop when only two vertices remain.

Write $(hq)_h=\prod_{j=0}^{h-1}(hq+j)$. With $c,a,U$ on
the original graph the resulting bounds are
$$
 \boxed{\displaystyle
 \frac{\prod_e\Gamma(a_e)}{\Gamma(hq)}
       \prod_e(c_e/a_e)^{a_e}\left(\frac{(hq)_h}{U(c)}\right)^q
 \ \le I\le\
 \frac{\prod_e\Gamma(a_e)}{\Gamma(q)}\prod_{\rm steps} K .}       \tag{3}
$$
For actual certificates the left side works for **any** positive
conductances. The right side works with any deletion order (with two fixed
survivors) and nonnegative pair powers verifying the strict inequalities
for $T,r_i$ and the sum condition for $\beta$. Thus one can use a
rational approximation at every step. No accuracy assumption about
a numerical solution of (1) enters a bound.

## Why a simultaneous choice exists

Use log conductances $x_e$ with one coordinate zero. The integrand
in log volume is $\exp(-G(x))$ for
$$
 G(x)=q\log U(\exp x)-\sum_e a_e x_e .
$$
For any nonzero direction $y$ in this section,
$$
     q\max_{\rm trees}\sum_{e\text{ in tree}} y_e >
                   \sum_e a_e y_e .
$$
Otherwise $G$ is bounded above on the positive ray and even on
a tube of fixed radius around it since its gradient is bounded.
This contradicts integrability. Compactness of the unit sphere
now gives coercivity. The Hessian in a direction is $q$ times
the variance of the tree sum with probabilities proportional to
the tree monomials. Zero variance on a nonzero direction is
impossible by the two strict inequalities for opposite rays.
Thus there is a unique minimum. The stationary equations also
hold in the omitted coordinate by homogeneity. The logarithmic
derivative of the determinant in $c_e$ is $c_e R_{ij}$, by the
rank-one update of its grounded matrix, giving (1). The single-edge
case holds directly. The same minimum maximizes the lower bound
in (3).

The graph has no cut vertex. Otherwise every spanning tree would
use the same number of edges on a component together with its
attachment, in contradiction to the strict ray test. Hence every
vertex has a spanning tree using at least two of its edges when
there are more than two vertices. Equation (1) shows $S/q$ is
the mean degree of the chosen vertex in a random tree, so $S>q$.
The average over vertices is strictly less than $2q$ in power
units. This gives $0<T<q$ at the minimum. Eliminating the star by
the Schur complement preserves every resistance between remaining
vertices. Its clique has exactly the indicated conductances.
Therefore (1) continues to hold and the new power sum is $(h-1)q$
at the first step, and decreases by $q$ thereafter. This proves
$\sum\beta_{ij}=T$. The new graph again has no cut vertex, since
a path avoiding any other deleted vertex can bypass the star
through its clique. The argument iterates to the last edge.

For the exact slack identity, realize the original vertices by
vectors with Gram matrix the inverse grounded Laplacian, using
zero at the ground. Denote the deleted vector by $b$ and its
neighbours by $b_i$. Squared distances are resistances.
With $m=\sum_i c_i b_i/C$, the inverse matrix identity gives
$\|b-m\|^2=1/C$ and $b-m$ is orthogonal to all remaining vectors.
Here one may ground any surviving vertex. Put
$D=\sum_i c_i\|b_i-m\|^2/C$. Then
$$
  a_i/(q c_i)=1/C+\|b_i-m\|^2,\qquad
  \sum_j\beta_{ij}/(q c_i)=D+\|b_i-m\|^2,\qquad
  S/q=1+CD .
$$
Subtraction proves the stated formula for $r_i$. For dyadic input
powers and $q$, all the strict tests persist in a neighbourhood of
this finite sequence of choices. Approximate each split by dyadics,
using one last share to enforce its sum. Each new target sum depends
continuously on the preceding choices. This proves existence of a
finite dyadic certificate even if the first convenient proposals
fail. Exhaustive enumeration by increasing denominator over all
orders and splits terminates.

## Proof of the two bounds

For the lower bound put $t_e=(c_e/a_e)x_e$ and choose the section
$\sum x_e=1$. The monomial measure contributes
$\prod (c_e/a_e)^{a_e}$ times the Dirichlet measure of shapes
$a_e$, of total mass $\prod\Gamma(a_e)/\Gamma(hq)$.
Each tree uses $h$ **distinct** edges. Its expectation under the
normalized measure is the product of its $c_e$ divided by $(hq)_h$,
by the elementary simplex integral. Convexity of $u^{-q}$ gives
the left inequality in (3).

For the upper bound choose one of the last two vertices as
ground and place it at zero in $\mathbb R^{2q}$. Use the Gaussian
formula for the determinant with one point $x_i$ at every other
vertex and measure $d^{2q}x_i/\pi^q$. Its exponent is
$-\sum t_{ij}|x_i-x_j|^2$. Write the squared radius of the
second surviving vertex as $s$ and divide every point by
$\sqrt s$. The radial factor including the other variables is
$s^{hq-1}ds/\Gamma(q)$ and the direction is averaged uniformly.
Rotational invariance fixes that direction arbitrarily.
Absorb $s$ into all conductances. The radial direction and
the unfixed conductances give precisely full monomial measure
on the positive orthant since the initially fixed conductance
becomes $s$. Their integrations give
$\prod\Gamma(a_e)/\Gamma(q)$ times the integral over the
$h-1$ remaining points, with the two survivors unit distance
apart and edge kernels $|x_i-x_j|^{-2a_e}$.

At an eliminated point integrate its incident kernels using
independent positive Schwinger parameters. Complete the Gaussian
square and integrate the sum of those parameters, leaving simplex
fractions $u_i>0$, $\sum_i u_i=1$. The exact star integral is
$$
 \frac{\Gamma(T)}{\prod_i\Gamma(a_i)}
 \int\frac{\prod_i u_i^{a_i-1}\,du}
 {(\sum_{i<j}u_i u_j|x_i-x_j|^2)^T}.
$$
Here $du$ omits one dependent fraction. Apply the weighted
arithmetic-geometric mean inequality with shares $\beta_{ij}/T$
to the denominator sum, dividing each summand by its share
before taking the geometric mean. If some shares are zero,
first drop their summands in this positive sum, use only the
remaining shares and set $0^0=1$ in (2). An absent edge of zero
new power stays absent. This bounds the integral,
including its prefactor, by
$$
 K\prod_{i<j}|x_i-x_j|^{-2\beta_{ij}},
$$
because the residual simplex shapes are exactly $r_i$ and
their sum is $q-T$. Iteration proves the upper bound. Every
exchange before taking inequalities uses a nonnegative integrand.

The [product beta bound](beta_mesh.md) improves this lower bound
uniformly on all sixth-order integral profiles of 15 to 17 edges.

## A sixth-order check

Use vertices zero through five with ground six and internal
edges in the following order, followed by the six ground
edges in decreasing order of the other endpoint.
$$
 (01,02,03,04,13,15,24,25,34,35,45).
$$
On this graph of disk 1532 take powers
$(4,2,3,1,2,1,5,1,5,2,1,3,3,3,3,3,3)$.
The following bounds are on the unweighted monomial integral
$I$, before its signed numerator coefficient or physical
normalization. The [replay](riesz_mesh.py) gives
$$
 2493918408357177383023510
 <10^{42}I<
 1653438566898338929527255501 .
$$
It uses positive integer conductances with $U(c)=503364368618283$.
The script updates the network exactly and checks the resistances
by adding unit edges. At each star it normalizes the predicted
pair powers to the required sum and rounds in quanta of $2^{-24}$.
The [complete splits](riesz_mesh.json) delete $5,1,2,0,6$ in order
and have least slack $280573/16777216$. The inequalities use only
those exact splits and directed ball arithmetic at 160 bits.

~~~sh
python3 -B riesz_mesh.py | cmp - riesz_mesh.json
~~~
