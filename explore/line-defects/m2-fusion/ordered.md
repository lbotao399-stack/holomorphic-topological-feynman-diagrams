# Matrix Wilson endpoints at every transverse order

Use the [bulk cubic $J$](bulk.md) in the defining trace at rank $K$, including $J_0(X,Y,Z)=\operatorname{tr}(X[Y,Z])$. Use its trace dual $J(f,g)$ on two holomorphic matrix polynomials $f,g$. The physical line letter $T(f)$ on $f=z^m w^n X$ is
$$
 T_{m,n}(\pi X)+\frac eK\operatorname{tr}(X)t_{m,n},
 \qquad \pi X=X-\frac{\operatorname{tr}(X)}K1 .
$$
Take $\epsilon_1=\hbar/(4\pi^2)$, $\epsilon_3=-K\epsilon_1-\epsilon_2$, $4\alpha=\epsilon_2-\epsilon_3$, $e^2=-\epsilon_2\epsilon_3$ as in the [jump](jump.md) and [colour calculation](coproduct.md).

For **all** $K\ge1$ the later-left two-ghost heat relation holds in the [regular GRZ algebra](regular.md) before projection to any representation or word length,
$$
 \boxed{\displaystyle
 T(J(f,g))=[T(f),T(g)]+
 \sum_{\substack{h\ge1,\ 2\le L\le h+1\\\text{folded cycles and probes}}}
 (-\epsilon_1)^h
 \sum_{\substack{\Gamma\\\text{ordered graphs with labelled inputs}}}
 \frac{P\chi\,(-1)^{\binom h2+h(L-1)}}{|\operatorname{Aut}\Gamma|}
 \int_\Gamma\Omega\,\prod_{\text{vertices}}J
                  \prod_{\text{probes, later first}}T .}             \tag{1}
$$
Here the integral uses the [ordered heat form and flags](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md#the-common-form). Evaluate polynomial tests by taking Taylor coefficients of plane exponentials. The momenta are incoming at each flag, and opposite flags of each edge contract by the inverse defining trace. Use the ordered product on the indicated line, with no factorial for the chamber. The result is for time-independent holomorphic ghost tests. No choice of resolution for general supported observables is needed.

## Common form and signs

Keep the trivalent flags in the same order as their matrix arguments. A change of order changes both the full cubic and $P$ by the permutation sign. The scalar part of each propagator is independent of colour. The number of edges less the number of bulk vertices is $h$. Each independent cycle contributes $\hbar/(4\pi^2)$ with the sign of the [later-left kernel](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_four.md#folded-kernel-including-time-order). In particular at rank one $N+L=2h+2$ for $N$ vertices, so removing the common $e^2$ gives
$$
 (-\epsilon_1)^h e^{N+L-2}=(-\epsilon_1 e^2)^h=\sigma_3^h.
$$
This recovers the [rank-one result](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_all.md) by polynomial multiplication, including $e=0$.

For a direct sign check at $h=1$, take the edge from the first vertex to the second, then their two pendant edges. Put the first probe later. The incidence and cycle are
$$
 D=\begin{pmatrix}1&-1\\1&0\\0&1\end{pmatrix},\qquad C=(1,-1,1).
$$
Order both bulk triples along the path from the first probe to the second, with ghosts in the middle. Then $P=-1,\chi=1$. For input momenta $p,q$ and fractions $u,v$ of the total resistance on the second and first pendant, the respective probe currents are
$$
 x=(1-v)p+u q,\qquad y=v p+(1-u)q .
$$
The planar minor with the first edge deleted is $-[x,y]=-(1-u-v)[p,q]$. The positive time difference supplies half a normalized Gaussian and the radial denominator cancels $1-u-v$ in the simplex change. Hence the correction on the right of (1) is positive $\epsilon_1[p,q]/2$ times the triangle integral in each order. Its two cubic areas are $u[p,q]$ and $v[p,q]$. For $J_0,J_0$ the colour is $\operatorname{tr}(H[X,[Y,H']])$ on probe matrices $H,H'$ and ghost matrices $X,Y$. The resulting sign in the **commutator** is negative, as in the [direct integral](jump.md#transposition-to-the-line).

## Three ghosts

Call the right side minus the left side of (1) $E(f,g)$. This includes both graphs at $h=0$. For the positive-cycle sum, a component with $N'>0$ bulk vertices, $L'$ incident probes and at most one exterior input has at least $(N'+L'-1)/2>0$ folded cycles. Its currents are collinear. Its two holomorphic blocks have dependent rows, even with constant cubic tensors. Thus both ghosts must be in one component. With just one probe its edge is a bridge. Removing that time leaves $3h$ times with a horizontal form of degree $3h$, giving zero. Otherwise the internal cycle count $h+1-L$ is nonnegative. In every surviving graph the two complete holomorphic blocks supply $[p,q]^h$ by the linear dependence of all currents on $p,q$.

Apply the [three-input Stokes calculation](../../sugra-11d-qme/curvature-coupling/fourth-order/planar-bracket/interval_faces.md) with the same inverse trace on every edge. Short interior faces have the [bulk curvature](bulk.md#proof) as coefficient. For $2n$ collapsed cycles the factor is
$$
 (-\epsilon_1)^{2n}(-1)^n(4\pi)^{-n}
 =\left(-\frac{\hbar^2}{64\pi^5}\right)^n .
$$
These terms therefore sum to zero. The line faces give $E$ in the collapsed slot and the sign $(-1)^t$ for $t$ preceding probes. No commutation of the matrices or of the line words has been used.

First work over $\mathbb C(\epsilon_2)[[\epsilon_1]]$, choosing $e$ with constant term $\epsilon_2$. Modulo $\epsilon_1$ the bulk operation is the matrix Moyal commutator, with $[z,w]_{\rm Moyal}=\epsilon_2$. If $E=0$ modulo $\epsilon_1^k$, all faces with a positive outer cycle carry at least $k+1$ powers. The remaining faces give
$$
 \sum_{\substack{(f,g,h)\\\text{cyclic inputs}}}
 \left(E([f,g]_{\rm Moyal},h)+[E(f,g),T(h)]\right)=0
 \pmod{\epsilon_1^{k+1}} .                                          \tag{2}
$$
In (2) the third test is denoted by $h$. Alternation follows from the two exterior flags. The zero assertion modulo $\epsilon_1^0$ starts the induction.

## Generation at rank at least two

The relation is exact when one input is constant or linear. For a constant only the ordinary colour action remains. For $zX,w^nY$ with $n\ge1$ all $h\ge2$ vanish by $[p,q]^h$, and the triangle uses only $J_0$ at each vertex. On the tree one retains $J_0,J_1$. The beta moment of the triangle with the two output jets $i+j=n-1$ is
$$
 \frac n2\binom{n-1}{i}
 \int_0^1 u^i(1-u)^{j+1}\,du=\frac{j+1}{2(n+1)}.
$$
The other chamber gives the reversed word. This is exactly the symmetric [first commutator](coproduct.md#which-scalar-mode-couples-to-the-identity), including the scalar normalization of its linear part. For a linear input in the same direction as the other polynomial the positive-degree terms vanish. Rotations then give every pair with one linear input by the [two summands of the tensor product](rigidity.md#proof).

Now fix $k\ge0$ in (2). The inputs pairing to zero with every test modulo $\epsilon_1^{k+1}$ form a Lie subalgebra for the matrix Moyal operation. It contains all traceless modes. Indeed for a linear polynomial $l$,
$$
 [lX,l^jY]_{\rm Moyal}=l^{j+1}[X,Y].
$$
The traceless algebra is perfect and pure powers span. For traceless $X$ with $\operatorname{tr}(X^2)\ne0$,
$$
 [zX,w^{n+1}X]_{\rm Moyal}=(n+1)\epsilon_2 w^n X^2 .
$$
Subtract its traceless part and rotate to get every scalar mode. Thus $E=0$ at the next order. This proves (1) in the series ring.

For fixed polynomial inputs the cycle count and all vertex degrees are bounded by the available transverse degree. The graph sum and each word have only finitely many terms. In the [free ordered basis](regular.md#ordered-basis) the coefficients belong to the polynomial surface ring. This ring injects into the series ring, since $\epsilon_2(\epsilon_2+K\epsilon_1)$ is not a square in the rational function field. Equation (1) therefore descends, including both $e=0$ branches with their independent central generators.

The [oscillator calculation](colours.md) evaluates the first two positive cycle counts without Stokes and recovers the quadratic and scalar cubic coefficients of the bulk interaction.
