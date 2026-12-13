# Angular dependence to every order for the defining line

Take the same trace form on $\mathfrak{sl}_N$, $N\ge2$, and ordered straight Wilson integrals as in [the fourth-order variation](README.md). Work coefficient by coefficient in $\hbar$. This note proves three extensions.

1. All positive-loop bulk four-input link integrals vanish individually, for all allowed holomorphic tests.
2. There is a unique homogeneous linear jet coupling with zero first derivative translation for which the two-input line operation vanishes at every order. Its odd coefficients are zero. Each even coefficient is fixed by the previously constructed coupling and an explicit link integral.
3. For these two identical defining lines, every angular coefficient is determined by the perpendicular ones. In particular all nonconstant angular terms of the **fifth-order** crossing follow from the completed fourth-order calculation.

The integration prescription, orientation, and terminology of a link are given in [limits.md](limits.md) and [signs.md](signs.md). The estimates there use only finiteness of the graph, the full exterior numerator and the order of differentiation of its edges. In what follows the general degree counts are unchanged. At any specified power of $\hbar$ the number of vertices, slots and differentiations is bounded. No uniformity in that power is required.

[Finite replay](higher.py) · [Exact checks](higher.json)

## 1. The all-order bulk cancellation

An internal bulk link with $v$ vertices, $e$ edges and four outgoing flags has $3v=2e+4$. At loop number $h=e-v+1\ge1$ this gives
$$
 v=2h+2,\qquad e=3h+1.
$$
Only a connected graph needs consideration by the relative translation argument. Fix one vertex at the origin and use the other $v-1$ bulk positions as coordinates. Write $\Omega$ for the product of internal propagators with the $v-1$ relative $dz$ factors and a holomorphic polynomial of degree $h$ from the external Taylor coefficients. Constants and colors play no role in this section. Then $\Omega$ has degree $4(v-1)-1$, is homogeneous of degree zero, and is annihilated by the complex dilation vector $H$ of [the collision estimate](limits.md#2-the-estimate-at-a-finite-collision).

### A Gaussian representation with the right covariance

Use the two quadratic forms
$$
 F=\sum_i|z_i-z_{\rm mean}|^2,\qquad
 Q=\sum_{ij\text{ edge}}|X_i-X_j|^2 .
$$
Here $X_i$ is the full bulk position and $z_{\rm mean}$ in this formula denotes the arithmetic mean $\sum_i z_i/v$ of the spectral positions. For clarity the center is subtracted before taking a complex absolute square. Connectedness makes $Q$ positive definite after removing translations. In the following expression $\varepsilon>0$ is an auxiliary damping parameter. Integrate over all relative coordinates, keeping compact heat cutoffs first:
$$
 \int e^{-F-\varepsilon Q}\,dF\wedge\Omega .
$$
After removal of the heat cutoffs this equals
$$
 \int_{\text{unit link}}\frac{F}{F+\varepsilon Q}\,\Omega.
$$
Indeed $\iota_H dF=2F$, and contraction of the full volume by the angular part of $H$ restricts to zero on a sphere. Thus at fixed shape and radius $r$ the radial factor is $2r^2F\exp[-r^2(F+\varepsilon Q)]\,d\log r$, with $F,Q$ evaluated on the unit sphere. The radial computation also works before removing cutoffs, retaining the scalar heat multipliers at their actual radii.

Here are details of the two limits. Choose the unit section using the Euclidean norm about the mean of **all** vertices. The spectral variance $F$ is invariant under rotation of the spectral differences of any subset about its own mean. The same holds for the norm of the section. For fixed $\varepsilon$ the differentiated smooth weight in the shape estimates is bounded by a polynomial in $r$ times a decaying Gaussian for $r\ge1$, and by a constant times $r^2$ near zero. This follows since $Q$ is bounded below on the section, the Taylor expansions are only over small separated ratios, and the normalized edge heat bounds in [the dyadic argument](limits.md#3-simultaneous-small-distances-and-the-heat-prescription) hold at every $r$. The scalar $F$ itself can be held fixed during angular averaging, since it is invariant. These estimates justify removal of the cutoffs and the radial integral. After radial integration, for $F/(F+\varepsilon Q)$ hold the invariant $F$ fixed during each Taylor expansion. All derivatives of fixed order in $Q$ are uniformly bounded for $Q$ bounded below, including as $\varepsilon\downarrow0$. Hence the same dyadic top-integral estimate is uniform in $\varepsilon$. On pieces away from coincidences $F=0$ is a measure-zero set. The limit is the original link integral. This way of inserting $dF$ preserves a horizontal precision matrix involving only the actual edges.

### Vanishing at every positive set of heat times

The $dF$ insertion has no horizontal differentials. Its $dz$ part vanishes against the relative $dz$ volume, leaving one $d\bar z$. Thus exactly $v-2=2h$ propagators must supply
$$
 (x_e\,dy_e-y_e\,dx_e)\wedge d\bar z_e ,
$$
and the other $h+1$ propagators must supply $2\bar z_e\,dx_e\wedge dy_e$. Here a subscript $e$ on a coordinate denotes a difference across an oriented edge. Call these two edge sets $M,A$ respectively.

Let $D$ be the incidence matrix with the grounded vertex column omitted, and write $D_A,D_M$ for its row restrictions. If $D_A$ has dependent rows, the horizontal differentials on $A$ already wedge to zero. Otherwise take a matrix $U$ whose columns are a basis of $\ker D_A$, of dimension $h$. Set $J=D_M U$. To finish the horizontal exterior product it suffices to evaluate the remaining rows on the two copies of this kernel. Up to a fixed determinant and sign, the entire dependence on the horizontal positions is
$$
 \det\left[-\operatorname{diag}(y_M)J\ \ \operatorname{diag}(x_M)J\right].
$$
The vectors $x_M,y_M$ consist of the horizontal coordinate differences on $M$.

With Schwinger parameters $t_e$, put $T=\operatorname{diag}(t_e+\varepsilon)$ and let $T_M$ be its restriction. The two horizontal vectors are independent centered Gaussians of the same covariance
$$
 K=\tfrac12 D_M(D^{\mathsf T}TD)^{-1}D_M^{\mathsf T}.
$$
Their covariance satisfies the exact identity
$$
 K T_M J=\tfrac12 J,
$$
since $D_M^{\mathsf T}T_M J=D^{\mathsf T}TD U$. Each row of the determinant contributes **one** coordinate from its own edge. Thus in every Wick pairing only off-diagonal covariances occur. Replace $K$ in both sets of Wick moments by
$$
 K'=K-\tfrac12 T_M^{-1}.
$$
The new matrix is used algebraically. No positivity is needed. In fact write $K'=S S^{\mathsf T}$ over $\mathbb C$ using a full-column-rank factor on its image, by diagonalizing the real symmetric matrix and taking complex square roots of its nonzero eigenvalues. Then $S^{\mathsf T}T_M J=0$. Wick moments for $K'$ are obtained by applying $S$ to independent standard Gaussian columns. Consequently $x_M^{\mathsf T}T_M J=y_M^{\mathsf T}T_M J=0$. The determinant has the common nonzero left null vector $\mathbf1^{\mathsf T}T_M$, so its expectation is zero.

This argument holds for **every** choice of $M,A$ and every positive set of edge parameters. It proves the bulk assertion at all $h\ge1$. At $h=0$ the three resolutions still cancel by Jacobi, with the sign of [the principal bulk face](README.md#2-bulk-faces).

## 2. Construction of the quantum jet coupling

Use a linear coupling
$$
 E(X)=\sum_{j\ge0}e_j\hbar^j X^{(j)},\qquad e_0=1,\qquad e_1=0,
$$
where $X$ is a holomorphic test with values in the traceless matrices. Spectral derivatives on a Wilson endpoint act on its individual kernel. Denote the alternating two-input operation of [the fourth-order proof](README.md#3-the-two-input-line-operation) by $B(E)$. Its degree-zero tree part vanishes. Suppose the terms below order $h\ge2$ have been canceled and initially set all unknown $e_j$ to zero. Write $B_h$ for the order-$h$ coefficient in this trial operation. If all lower odd couplings vanish, reflection in the line normal shows that $B_h=0$ for odd $h$. The same reflection already gives order one with $e_1=0$.

### A three-input Stokes identity

Take fixed-angle links with **three** ordered open inputs $X,Y,Z$. As in [the angle calculation](README.md#1-varying-the-angle), use the term of total holomorphic degree $h$. For a graph with $v$ bulk vertices and $m$ line points the shape has dimension $4v+m-2$ and the internal form has degree $4v+m-3$. Apply Stokes to the link, using the same pair regulator and angular estimates. There is no angle boundary. A proper bulk face cancels by Section 1. A proper line face needs exactly two free flags, because there is no angular differential available. The center and radius constraints have no positive holomorphic Taylor coefficient, with the same justification as in [the second Stokes identity](README.md#4-a-second-stokes-identity-determines-the-one-input-term).

All lower-order two-flag terms cancel by the induction hypothesis. If the inner term is of order $h$ the remaining coefficient must have order zero. With $V$ bulk vertices and $M$ ordinary line slots remaining, this order is $(V+M-1)/2$ before decorations, and $V+M\ge1$ for a proper face. Thus exactly one additional bare line slot or one additional bulk vertex is possible. The first placement gives a commutator with an ordinary zero jet. The second gives the principal radial moment on a bracket of two inputs, with its full derivative if a flag of the inner operation is differentiated.

More explicitly, [the sewing rule](signs.md#sewing-a-line-face) now gives $(-1)^{L+1}$ for a two-flag group with $L$ ordinary slots before the group. The terms with the ordinary slot before and after the pair give $Z(0) B_h(X,Y)-B_h(X,Y) Z(0)$, in spectral coordinates centered at the line. For the bulk alternative, put the internal edge first in the compound slot, then $Z$. Order the bulk triple as edge, $X$, $Y$. The flag permutation is odd, giving the product of three minus signs from the flag order, sewing with $L=0$, and principal moment. Summing the cyclic relabelings gives exactly
$$
 \sum_{\rm cyclic}\big\{[Z(0),B_h(X,Y)]-B_h([X,Y],Z)\big\}=0 .
$$
Here the bracket inside $B_h$ is the pointwise bracket of test polynomials. Antisymmetry of $B_h$ follows from interchanging the two ordered open flags. The combinatorial weights are the labeled sewing weights of the fourth-order proof.

### Solving the identity on all homogeneous jets

For $i+j=h$ write $B_{i,j}(a,b)=B_h(z^i a,z^j b)$ with $a,b$ traceless. If one input is constant the operation vanishes. Indeed take inputs $a,b,z^h c$. Expanding the three terms above by equivariance leaves $B_{0,h}([a,b],c)=0$. Commutators span the traceless matrices.

For $i,j>0$ each $B_{i,j}$ is a linear combination of
$$
 [a,b],\qquad ab+ba-\frac2N\operatorname{Tr}(ab)I,\qquad
 \operatorname{Tr}(ab)I .
$$
This follows directly from the trace contractions. Expand every cubic bracket and every inverse trace tensor in matrix units and its scalar subtraction. The two inputs then occur either in one open word, in either order, or in a single trace. A trace of just one input vanishes. At $N=2$ the middle tensor is zero by polarization of the traceless quadratic identity. Denote the coefficients by $p_{i,j},s_{i,j},c_{i,j}$ respectively, omitting $s$ at rank two. The first is symmetric in its indices and the other two are antisymmetric.

For $i,j,k>0$ of sum $h$ the identity reduces to
$$
 B_{i+j,k}([a,b],c)+B_{j+k,i}([b,c],a)+B_{k+i,j}([c,a],b)=0.
$$
Take $a=b$ diagonal and $c$ an off-diagonal matrix unit in row $u$, column $w$. For distinct diagonal entries $a_u,a_w$ this equates the $p$ and $s$ coefficients in slots $(h-i,i)$ and $(h-j,j)$. Indeed the two factors after removing the nonzero commutator are $a_w-a_u$ and $a_w+a_u$ and vary independently when $N\ge3$. At $N=2$ only the nonzero difference is needed. For $h\ge3$ set $j=1$ to compare every $1\le i\le h-2$ with $1$. Symmetry then makes $p$ constant also at $h-1$. For even $h\ge4$, the middle index $i=h/2$ makes $s$ zero by antisymmetry, so all $s$ vanish. The case $h=2$ is immediate from antisymmetry. Odd orders already vanish by reflection.

For the scalar component put $c_i=c_{h-i,i}$. The trace of the last cyclic identity gives $c_i+c_j+c_k=0$ since $\operatorname{Tr}([a,b]c)$ is cyclic and can be nonzero. Together with $c_{h-i}=-c_i$ this gives $c_{i+j}=c_i+c_j$ for $i+j<h$. Hence $c_i=i c_1$, and $h c_1=0$. The scalar component also vanishes.

There is therefore a single number $p_h$ such that every pair of positive monomial degrees summing to $h$ has output $p_h[a,b]$. One may compute it using $za,z^{h-1}b$ with $[a,b]\ne0$. The new coupling $e_h\hbar^h X^{(h)}$ enters at this order only through $[E(X),E(Y)]-E([X,Y])$. Its contribution on these monomial pairs is $-h!e_h[a,b]$, and on pairs containing a constant it is zero. Consequently
$$
 \boxed{e_h=p_h/h!}
$$
is necessary and sufficient. At order two this reproduces [the original ordered Ward coefficient](../../quantum-line/README.md), $e_2=\gamma$. This proves all-order existence and uniqueness in the stated linear homogeneous convention. The recursion specifies higher couplings by finite sums of link integrals. It does not give their numerical values beyond $e_2$.

## 3. All-order angular transport

With $B(E)=0$ established, consider the angular two-input Stokes identity of [Section 4 of the fourth-order proof](README.md#4-a-second-stokes-identity-determines-the-one-input-term). Every proper two-flag contact vanishes. All bulk contacts have been dealt with in Section 1 above. Thus the one-input angular insertion $D$ satisfies
$$
 B'(E)D=0 .
$$
A common spectral translation still satisfies
$$
 (B'(E)(E\circ\partial_z))(X,Y)=B(E)(X',Y)+B(E)(X,Y')=0 .
$$
Indeed every two-input connected link with positive undeformed order has at least two line slots. A single slot would leave just three non-internal bulk flags, contrary to the internal form bound for $v\ge2$. The single bulk vertex with one slot is the principal tree term, for which translation follows by Leibniz. Thus the fixed-span heat argument for spectral translation in the fourth-order proof works for every remaining topology. Arbitrary pre-existing holomorphic derivatives commute with the common change of variables.

The first-order one-input coefficient is $N/(2\pi)$ [by integration](signs.md#rotating-the-one-input-graph). Higher coefficients at order $j$ are scalar multiples of $\partial_z^j$ by degree and equivariance. At a first discrepancy between $D$ and $\hbar N E\circ\partial_z/(2\pi)$ of degree $j\ge2$, only the linearization of the tree contacts can act on their difference. For $X=za$, $Y=z^{j-1}b$ this linearization on $\partial_z^j$ equals $-j![a,b]$. There can be no such discrepancy. Consequently
$$
 D=\frac{N\hbar}{2\pi}\,E\circ\partial_z .
$$

For later use these statements also hold after a constant formal shift $E\mapsto E\exp(\ell\partial_z)$ with $\ell$ of order $\hbar$. Translation of the bulk variables gives the same shift on both inputs of $B$ and the single input of $D$. A nontrivial one-input link has at least two line slots by the same internal bound, so the span argument applies. In particular the shift does not create any new contact coefficient.

Returning to the two-line family now yields, coefficientwise,
$$
 \boxed{\partial_\theta R(z,\theta)
 =-\frac{N\hbar}{2\pi}\partial_z R(z,\theta).}
$$
The line being rotated carries the spectral coordinate $z_B$ and $z=z_A-z_B$. At fixed angle each coefficient is homogeneous of its negative order in $z$ by scaling and common spectral rotation. Thus for $x=\theta/\pi$ and $C_n(x)=z^n[\hbar^n]R(z,\theta)$,
$$
 C_n(x)=\sum_{k=1}^n\binom{n-1}{k-1}
 \left[\frac N2\left(x-\frac12\right)\right]^{n-k} C_k(1/2),\qquad n\ge1.
$$
This determines the angular dependence in terms of the integration constants at the perpendicular angle; it does not evaluate new perpendicular constants.

### Explicit fifth-order variation

Write $P$ for exchange and $I$ for the identity. For $j=1,2,3,4$ define the explicit polynomials $b_j=(N/2)^j(x^j-2^{-j})$ in this paragraph. Substitution of the first four integrated coefficients gives
$$
\begin{aligned}
 C_5(x)-C_5(1/2)={}&
 P\left[b_4-\frac4N b_3+3(1+N^{-2})b_2
         -\left(\frac{2N}3+\frac8{3N}+\frac2{3N^3}\right)b_1\right]\\
 &+I\left[-\frac{b_4}N+2(1+N^{-2})b_3
         -\left(N+\frac4N+\frac1{N^3}\right)b_2
         +\left(\frac{13}6+\frac5{3N^2}+\frac1{6N^4}\right)b_1\right].
\end{aligned}
$$
In particular $e_4$ on a direct exchange cannot affect this difference. The nonconstant part is determined even before calculating its value. The proof of the difference alone would only need the vanishing of $B$ through degree three and $D$ through degree four as given by the displayed derivative formula. Indeed each two-input replacement has positive even $V+M$ outside it, hence leaves at least two powers for the crossing. A one-input replacement leaves at least one.

## Reproducibility

Run `python3 -B higher.py` with SymPy. The finite checks use the complete small bulk graph lists, rational Wick covariances, all positive Taylor splits up to the listed degrees, and the two stated formulas for angular transport. The general proofs are the identities above.
