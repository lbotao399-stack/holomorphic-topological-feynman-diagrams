# The first-jet residue on the puncture of constant forms

Use absolute cochains and write $f=F_0$, $A=F_1$. The latter is the forty-dimensional space of linear closed two-forms. Write $H^d_{A=0}(f\ne0)_P$ for hypercohomology with support at $A=0$ on the open $f\ne0$, at principal weight $P$. The [absolute puncture](../origin/puncture.md) has an analogous supported comparison:
$$
                 H^d_{A=0}(f\ne0)_P \cong H^{d-52}(f\ne0)_P .
                                                               \tag{1}
$$
Here $52$ is twice the dimension of the kernel of wedging a linear closed form with a nonzero decomposable constant form. This is support in the full jet complex and includes the linear fields. In particular for odd $T\ge11$, $P=5T$, $d=T+12$, the supported puncture is zero in degrees $d-1,d$ unless
$$
                   25\le T\le41 .
                                                               \tag{2}
$$
The exceptional interval is an upper bound. Thus only nine physical orders, $14\le k\le22$, can require the additional restriction at nonzero $f$ in the [two-support comparison](origin.md).

## The two sorts of linear pairs

Use the same moving-frame calculation with the augmented Čech complex in the forty entries of $A$. Filter on each $f$ chart by the signed number of letters other than $f$, plus total auxiliary degree. Here auxiliary degree is ordinary degree plus principal weight and includes the Čech degree. Use algebraic localizations, hence finite sums. At the initial contraction the three independent components of $(f\wedge f)^\sharp/2$ and their translations cancel. Next take together the linear action of $f$ and the Čech differential on $A$.

Let $f_*=dp\wedge dq$ in a split frame. On slots the map from the forty first forms to traceless linear vectors has image the fourteen transverse divergence-free linear fields. The kernel is the image of the seventy quadratic divergence-free fields, of rank twenty-six, by the [linear calculation](../origin/positive.md#one-length-on-the-puncture). Thus there are fourteen pairs with linear differential $X_1\mapsto A$ and twenty-six with $A\mapsto X_2$, in adapted coordinates over the rank-two orbit. In the first case the supported complex maps isomorphically to the ordinary pair on cohomology, since inversion of the even letter contracts it. Its Laurent representative is $X_1/A$. In the second case the Laurent representative is $X_2/A$, by the derivative of each inverse power. Both cases have zero signed number of positive letters and zero compensated character. Including one unit of support degree, their auxiliary shifts are respectively $1-2+1=0$ and $3-2+1=2$. Thus the total shift is $52$.

## A comparison including the nonlinear terms

Use [the split affine bundle and connection](../origin/puncture.md#a-global-moving-frame-calculation) there. In this paragraph denote the traceless normal connection by $B$, its curvature $C=dB-B^2$, the moving frame by $g$, the planar Hamiltonian by $x$, the three normal coordinates by $z$, and their volume by $\nu_3$. Introduce a variable $\alpha$ in the kernel just described. Choose a linear lift to divergence-free quadratic vector fields by
$$
                 -\mathcal L_{Y_\alpha} f_*=\alpha.
$$
A splitting equivariant under the two special-linear blocks and the compensating block torus exists by reductivity. For the torus give the target the character of the source under the displayed map, since $f_*$ is a weight vector. The bundle of these $\alpha$ over the split orbit has rank twenty-six. Let $\phi_\alpha=\exp(Y_\alpha)$ be the time-one formal flow and $G=g\circ\phi_\alpha$. The flow preserves volume and is polynomial in $\alpha$ at each spatial Taylor order. With $d$ including the de Rham differential in $\alpha$, substitute at the point $Z=G(p,q,z)$
$$
 \begin{aligned}
 X(Z)&= (dG)\circ G^{-1}(Z)+G_*(x,Bz)(Z),\\
 F(Z)&=(G^{-1})^*(dp\wedge dq+\iota_{Cz}\nu_3)(Z).
 \end{aligned}                                                   \tag{3}
$$
Here the first term denotes the parameter velocity at fixed source coordinates, evaluated at $G^{-1}(Z)$. The chain identity follows by the same change of coordinates as in the linear frame. In detail the velocity $V=(dG)\circ G^{-1}$ satisfies $dV=-V\cdot\partial V$. Differentiating the pushforward of a field or a form adds minus its Lie derivative by $V$. The curvature equations in the fixed coordinates are unchanged. Equivariance of the lift ensures the same transition functions for $x,B$ and the linear transition on $\alpha$.

In the $g$ frame the first form jet is
$$
                     A=\alpha+\iota_{Cz}\nu_3 .
$$
The second summand is nilpotent, so the support pulls back to $\alpha=0$. For a localized component substitute in the original forty linear coordinates, expanding an inverse in the nilpotent term, or taking the zero localization if its scalar part is zero. Their scalar parts generate the ideal of the twenty-six fibre coordinates. The resulting augmented Čech complex compares to the one on the fibre coordinates by common refinement. This also works over the polynomial base with denominators, since at each Čech term de Rham forms with jet coefficients are quasi-coherent modules and the internal differential commutes with restrictions.

For the local comparison restrict the target to the zero graph of a chosen complement in a trivialization over a chart. Each planar letter has count one, $\alpha,d\alpha$ each have count one, and one counts every base differential. The auxiliary degrees of $\alpha,d\alpha$ are two and three. The linear part of (3) identifies the twenty-six pairs with $\alpha,d\alpha$. In the fourteen other pairs the even letter maps to zero in the linear part, and support projects to ordinary cohomology as above. Equivalently first forget support in just these fourteen variables, which is a quasi-isomorphism for the linear differential. All remaining positive-order pairs are contractible, the seven tangent directions give the base differentials, and the planar fields restrict identically after the usual linear frame shift. Thus (3) gives an isomorphism after the contraction and the linear calculation with support.

For convergence, at fixed total auxiliary degree $H$ the signed letter count $N$ here is bounded above: the auxiliary cost of each letter is at least twice its count contribution except for $X_0,X_1$, with bounded exterior multiplicities. The cost of $A$ is two, also for signed powers. The same bound holds on the target. Each element has finitely many pieces in this filtration. In the cone of the comparison one can successively remove its lowest pieces by increasing the filtration index up to the upper bound. No completion in arbitrary inverse powers is needed.

Finally the restriction of the full target to a zero graph is a local quasi-isomorphism. In local split coordinates, first take the supported de Rham complex along $\alpha$. It is the top residue in degree $2\cdot26$ by the one-variable calculation. The line is canonically trivial: the simple pole transforms by the inverse determinant, the top differential by the determinant, and terms involving differentials of a transition matrix have lower vertical form degree. Projection to the all-negative Laurent row followed by this residue is the de Rham comparison; equivalently take the local cohomology sheaf first and integrate its top fibre forms. The construction commutes with restriction, with the horizontal de Rham differential and with planar cochains. The remaining complement variables form an ordinary affine de Rham factor. Thus (3) compares on all chart intersections, and finite Čech totalization and the relative residue give (1).

For the character, write $h=\operatorname{diag}(t^{1/2}I_2,t^{-1/3}I_3)$. Under $g\mapsto gh$ use $\alpha\mapsto t h^*\alpha$. The lift then transforms by $Y\mapsto t^2 h^{-1}_*Y$, by the defining equation and the equivariant splitting. Spatial scaling in (3) consequently gives the usual principal weights and the residue has character zero. The shift $52$ is therefore also the ordinary shift.

## The upper end of the interval

The [planar page](../origin/puncture.md#degrees-after-descent) for (1) has de Rham degree $a\le13$ and planar length $n$. For a degree $D$ before removing the shift it requires
$$
                   n+a=D-52+T,\qquad r=2T ,
$$
where $r$ is the sum of Taylor order minus one over the planar letters. Each order-$j$ letter contributes $5(j-1)/2+10(3-j)/2$ to $P+10(D-52)$. Only $j=0,1,2,3,4$ contribute positively. Their exterior multiplicities $j+2$ give a sum of at most $125$. Therefore
$$
                   P+10(D-52)\le125+130=255 .
$$
For $D=T+11,T+12$ this rules out $T\ge45$.

At $T=43$ one needs $n\ge32$. The minimum possible $r$ at lengths $32,33$ is $83,88$ respectively, by filling the orders from zero upwards. At $r=86$ only length $32$ requires a test. We show that the planar chain boundary there is injective, hence the dual cohomology zero. There are at most three letters of order at least seven, and none of order ten or higher, by the excess of three above the minimum. In a proposed cycle take the nonzero terms with the largest number of slots of order at least seven. Project the boundary to a new order-ten slot and that same number of unchanged high slots. Only a pair of orders five and six can give this projection, since every other possible pair uses a high slot. There are at least $32-20-3=9$ letters in these two orders.

Order five and six correspond to Hamiltonian degrees six and seven. Extract the coefficient of $p^6q^5$ from their bracket. The alternating matrix on their sum has rank fourteen. Indeed the powers $i,6-i$ of $q$ give anti-diagonal entries $36-13i$, $0\le i\le6$. Thus the projected chain boundary contracts exterior words by a symplectic form on a fourteen-dimensional space with one further null direction. On exterior degree at least nine the contraction is injective, by the elementary symplectic Lefschetz identity on the fourteen-dimensional summand in degrees above seven, applied also after taking out a null letter. This contradicts the chosen nonzero terms.

## The lower end of the interval

For $T\le19$ the required $n+a$ is negative. For $T=21$ it is at most two. At positive planar weight there is no invariant one-letter chain, and at weight $42$ the sole invariant two-letter line pairs degree-$23$ Hamiltonians. Its differential on $p,q^{24},p^{23}$ is nonzero, since only $\{p,q^{24}\}=24q^{23}$ can contribute. Taking invariants suffices by Cartan insertion of the linear fields.

At $T=23$ the planar weight is $46$ and $n\le6$. Take the planar linear $\mathfrak{sl}_2$ cohomology first. It suffices to remove relative degrees through six. As in the [planar translation calculation](../../curvature-coupling/fourth-order/endpoint.md#the-induced-differential-on-the-quotient), translation transport leaves the two translations and balanced positive Hamiltonians of weight $48$, in lengths at most four. At zero and one positive slot the extra translation homology has weights at most one. Two slots have no invariant, by the [two-cubic-ideal multiplication argument](../../curvature-coupling/fourth-order/STRONG.md#localization-below-the-diagonal). At lengths three and four the balanced tensor injects into unrestricted conserved polynomials, by two-slot momentum depth on the remaining factors. In this model the differential on invariant alternating symbols is
$$
             \sum_{\substack{i<j\\\text{momentum slots}}}(-1)^{i+j}
                    [ij]\,c(\lambda_i+\lambda_j,\ldots) ,
$$
with $[ij]$ the determinant of the two momenta and the unmerged ones kept in order. The discarded linear and quadratic Hamiltonian terms cancel by momentum conservation and $SL_2$ invariance, as in the [signed evaluation](../../curvature-coupling/fourth-order/STRONG.md#signed-elimination-of-the-last-row). The unique trilinear line $[12]^{27}$ has differential $4\cdot2^{27}-3^{27}-5\ne0$ on the four tests there.

For four momenta the determinant ring is freely generated by three determinants after eliminating the fourth momentum. Use coordinates
$$
 z_i=(-1)^i([jl]+[lh]+[hj]),\qquad
 \{j<l<h\}=\{0,1,2,3\}\setminus\{i\}.
$$
Their sum is zero and the remaining three are independent linear combinations of the determinants. They transform by the sign times the permutation. Each symbol has degree $48+8=56$ in momenta, hence even degree $28$ in the $z_i$. The alternating polynomials are the Vandermonde determinant times symmetric polynomials. With $e_j$ the elementary symmetric functions, a basis is therefore
$$
             \prod_{i<j}(z_i-z_j)e_2^u e_3^v e_4^w,\qquad
             2u+3v+4w=22 .
$$
There are sixteen columns. The [integer evaluation](apex.py) on sixty-four conserved five-tuples has rank fifteen modulo $1009$. This lower bound over the rationals leaves at most the already exhibited trilinear image, so the relative cohomology vanishes in this degree also. This proves (2).
