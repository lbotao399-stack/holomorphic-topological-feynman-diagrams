# A linear holomorphic vector inserted in a bulk contact

Use the [eleven-dimensional local heat prescription](../even-weights/tadpole/angular.md) and the [strict reduction](README.md#strict-reduction-and-translations). External potential variations are transverse. In addition to the two classical cubics, allow scalar-free corrections whose strict symbols vanish on insertion of a constant or linear traceless vector, also in the Euler derivatives used on internal flags. Differentiating every vector at least twice suffices.

**Claim.** In the complete unrooted contact at every positive loop number, any one external vector can be set to a constant or a traceless linear field with result zero. The claim includes the [two-loop contact with a curvature insertion](README.md#the-fourth-coefficient). It holds before the last integrations, grouping graphs by the edge obtained on deleting that external vertex. At two loops and on classical vertices alone this recovers the [five-shape cancellation](../../collaboration/current_complex/mixed_integration/README.md#the-complete-five-shape-sum-on-one-linear-vector-field).

## Deleting a marked vertex

Odd loop numbers vanish by reflection. For positive even loop number $n$ there are $6n+1$ edges and $5n+2$ vertices. Only the classical term $X^aX^b\partial_a\gamma_b$ can supply the specified vector. Here $X$ is the odd vector and $\gamma$ the even potential. Since univalent vertices give zero, the other two legs are internal. A two-edge circuit would require five holomorphic cycle factors on two differentials and is zero. Thus removing the vertex leaves a connected graph $G$ with $6n$ edges, $5n+1$ vertices and no self-edge.

Fix a contraction of $G$ and orient each edge from vector to potential. For edge $e$ make a graph by inserting the marked vertex on it. Keep the old order of the vertices, followed by the marked vertex. Keep the first piece of edge $e$ in the old position and append the second piece last. Every placement has the same prefactor. In the labeled Wick expansion the old flags remain assigned, the extra vertex carries the chosen external input, and its two assignments to the vector flags give the derivative of the antisymmetric cubic. For unlabelled graphs the stabilizer of a marked insertion is the stabilizer of the chosen directed edge in the automorphism group of the contracted graph. Thus summing over all edges with the common weight of $G$ counts even the placements on equivalent edges correctly.

The full ordered weight is unchanged by the reorderings made here. For $H=5,T=1$, edge permutations contribute their sign to both the kernel and the odd Wick derivatives. The vertices are even and their permutation contributes $+1$ to the kernel. Edge reversal also contributes $+1$ to the kernel, with the momentum and the two flags reversed together. See [htk, section 2.2](../../../../code/htk/CONVENTIONS.md) and the [heat sign](../../../../subject/foundations/bv/heat/README.md). We may therefore take the ordered left derivative of the appended edge first. Its vector derivative acts only at the new vertex. The potential derivative is even. All other odd derivatives act in their original order on the original vertices. The remaining external odd variable is last for every placement.

## Splitting the Schwinger time

Let $t_e$ be the positive times on $G$, $C$ an integral cycle basis and $y_e$ its holomorphic edge currents. Fix all old external sources with one determined by conservation. Put a wave with vector coefficient $u$ and momentum $\epsilon q$ at the new vertex, compensating the old dependent source. A linear insertion is the coefficient of $\epsilon$ for $q(u)=0$. Such $u\otimes q$ span the traceless matrices. Indeed the off-diagonal units are included, and the difference of two diagonal units is obtained from $(e_i+e_j)\otimes(e^i-e^j)$ by removing its two off-diagonal terms.

Give the two pieces times $(1-s)t_e,s t_e$ for $0<s<1$. The cycle column $C_{\cdot e}$ is repeated. This is an integral basis by contraction, and the sign of its orientation drops out in total dimension six. The period matrix $M=C\operatorname{diag}(t)C^{\mathsf T}$ and its differential pull back unchanged. Thus the real factor
$$
 (\det M)^{-1/2}\operatorname{Pf}\!\left(-\tfrac12 dM\,M^{-1}\wedge dM\right)
$$
has no $ds$ component. The same holds for the extra factor $(\det M)^{-5}$. Write $y_-,y_+$ for the first and second currents. Kirchhoff at the new vertex gives $y_+-y_-=\epsilon q$. In holomorphic coordinate $i$ and circuit $r$, the contribution of the two pieces to the one-form $\psi^i_r$ is
$$
 C_{re}\left(\big((1-s)y_-^i+s y_+^i\big)dt_e+
                       \epsilon t_e q^i ds\right).
$$
At $\epsilon=0$ both currents equal $y_e$. Every other current also has its value on $G$, independently of $s$. The projective form needs a $ds$ factor since we can fix the scale using only old times. The change of variables preserves orientation, with Jacobian $t_e$ in the edge order chosen above. This is exactly the $t_e$ in the displayed $ds$ term when working with forms.

It follows first that the constant insertion vanishes. At order one exactly one holomorphic factor contributes $ds$. Therefore **all other factors**, including the Lie tensors and every current word, are evaluated at zero inserted momentum. Moving $ds$ last defines a common linear functional on the column with entries $t_e C_{re}q^i$. Neither this functional nor the other factors depend on the chosen edge. The $s$ integral has length one.

## The tensor contraction and the sum

In the [left derivative convention](../../VERIFY.md) the pass-through matrix at the new vertex has entries
$$
 u^a(y_e)_b-\delta^a{}_b y_e(u).
$$
In the first term the covector contracts the original potential variation at the head of the edge. This is zero by invariance under $\gamma\mapsto\gamma+\partial h$, including after every other flag derivative. At each vertex total momentum is conserved by Kirchhoff. The second term restores the original contraction with scalar $-y_e(u)$. Consequently the entire edge sum inserts into the linear functional the column
$$
 -q^i\sum_{\substack{e\in G\\\mathrm{edges}}}
       C_{re}t_e y_e(u)=0 .
$$
Indeed $t_e y_e$ is the difference of two vertex potentials, and every circuit has zero boundary. This also proves the formula for parallel edges and for higher-valent vertices. A zero cycle column contributes zero.

The [local period representation](../../../../subject/foundations/periods/ALL_ORDERS.md#2-remove-one-core-integration-exactly) gives absolute convergence coefficientwise for the finite current words. The split and the edge sum apply to the full projective integral. A finite box cutting the two pieces separately would give different $s$ intervals. No finite-box cancellation is used.

Combining this calculation with the [constant two-form test](README.md#the-ten-constant-two-form-actions) gives the following induction rule. If every varied lower correction retains two derivatives per remaining vector and one per remaining field strength, the strict higher contacts kill linear vectors, constant vectors and constant two-forms. A classical cubic with one external field strength is bivalent and gives zero at constant external field strength by the same $ds$ factor. For the other insertions use the assumed derivative bounds. A tree bracket of two such corrections preserves the bounds in its remaining slots. This formulation includes the exceptional five-input $J$. Its four-vector term has total potential and vector momentum degree eight, so one cannot impose degree two simultaneously on all five slots. After varying a flag, eliminate its momentum by conservation. The two determinants then give the required orders in the remaining slots, as in the [Euler derivative calculation](../third-order/constant-forms/ward.md#2-why-these-equations-imply-the-full-primitive-equation). A tree bracket varies at least one flag at each of its two vertices, and a nonzero positive-loop graph uses at least two at each vertex. These statements constrain the space of possible higher obstructions. They do not by themselves make a closed obstruction exact.

## Replay

[The rational calculation](subdivision.py) uses the theta graph with path lengths $4,4,4$ and the triangular and pentagonal prisms with subdivided edges. It tests two traceless matrices on each resulting graph at $n=2,4,6$. To compute the top coefficient after removing $(\det M)^{-11/2}$, use $dt_0/t_0$ and the $5n$ holomorphic rows as the first $5n+1$ rows. Choose pivot columns, change to the kernel basis on the other $n$ columns and evaluate the real Pfaffian there. Multiply by the pivot determinant and column sign. Moving the $n$ real directions through the holomorphic directions has sign $+1$.

For $q=e^1$ only $n$ rows of the original child kernel contain the new momentum. Its first derivative is recovered exactly from values at integers $-n/2,\ldots,n/2$ by differentiating the interpolation polynomial. This second route uses the actual split graph with a new cycle basis at $s=1/3,3/5$. It checks every edge for $n=2$ via `htk.brute.density` and the first and last edges at $n=4,6$ via `htk.brute.currents` and independent elimination of the full child matrix. The [six sums](subdivision.log) vanish with 142 nonzero terms in total. Deleting the factor $t_e$ gives six nonzero answers.

```sh
PYTHONPATH=../../../../code python3 -B subdivision.py | cmp - subdivision.log
```
