# Normal vector coefficients through order seventeen

Let $T=2k-3$ and take a global supported class of degree $T+12$ and principal weight $5T$. On invertible three-space pencils, the generic restriction in **every positive nonlinear normal exterior count** $h$ vanishes through $k=17$. At $h=1$ this includes all spectral points by [torsion freeness](cyclic-leading.md#a-transverse-section-for-the-incoming-rank). At $h\ge2$ spectral torsion still needs testing.

At the three new orders $k=15,16,17$ the remaining generic scalar test has normal index one. Its plane weight is respectively $52,56,60$ and its degree is at most eight. Vanishing in these plane degrees implies zero restriction of the whole global image to the corresponding nonresonant open, with all jets and frame degrees. We separate the plane calculation from the following proof.

## At a double root include the linear Hamiltonians

Fix the frame and $h$. Use the [first nonzero toric coefficient](cyclic-leading.md#an-equation-on-the-first-toric-coefficient), of normal index $R$ and nonlinear length $m$. Work at the [two-dimensional block](doubles.md#a-chart-through-the-double-root). The traceless part of the actual block matrix is a regular coordinate near zero. Indeed in the determinant normalization the scalar part $\sigma$ is a unit and multiplication of $Z$ by $\sigma$ has invertible derivative there. Represent the traceless part by an auxiliary quadratic Hamiltonian. The scalar part acts trivially on the even-degree Hamiltonians of degrees at least four. In a diagonal frame the quadratic is $vH_0$ with $H_0=PQ$ and $v$ a nonzero constant multiple of the difference of the two eigenvalues.

Take the invariant representative $\alpha$ of the ordinary chart class killed by $\delta$ as in the [cyclic equations](cyclic-leading.md#an-equation-on-the-first-toric-coefficient). We may evaluate its cocycle equation with a quadratic exterior argument. Extend its values by zero on such arguments and let the quadratic fields act on the traceless block by the adjoint action. With exactly one quadratic exterior argument the cocycle equation is then equivariance, with two or more it is zero. With only positive arguments it is the original equation, since the positive fields have zero quadratic variation. This applies after extracting the frame factor by reductivity. In particular the quadratic coefficient in an **even** argument is allowed to vary.

Use
$$
 H_j=(PQ)^{j+1},\qquad A_r=P^{r+2}Q^r,\qquad B_s=P^sQ^{s+2},
                 \qquad r,s\ge0.
$$
The same bracket calculation as in [equation (2)](cyclic-leading.md#an-equation-on-the-first-toric-coefficient) now applies to every $n=r+s\ge0$. When $r=0$ the first exterior argument $A_0$ gives precisely the equivariance equation. When $s=0$ the even derivative in $B_0$ differentiates the quadratic matrix. At $r=s=0$ the bracket $[A_0,B_0]=4H_0$ gives $2\partial_v$ after division by two. This extends the array equation with $z_0=v$. Here $z_j,u_j$ denote the even and odd coefficients of $H_j$ for $j\ge1$.

In the homogeneous part of total length $m$, counting the three entries of the traceless block with weight one, the toric term $\Gamma$ is independent of $v$ by the first nonzero choice. Indeed in these coordinates the linear commutator is linear in the three entries, so the positive differential increases this length by one and equivariance preserves it. On diagonal inputs all shorter toric coefficients vanish identically as functions of the spectrum. The shift substitution and exterior multiplication of the cited equation at $n=1$ give
$$
             \sum_{j\ge1} j(j+1)(j+2)u_j\partial_{z_j}\Gamma=0,
                     \qquad \delta\Gamma=0 .
$$
Their anticommutator is diagonal and strictly positive at $R>0$. Thus the leading coefficient vanishes at $v=0$ for all $h,R,m$.

In total length $m+1$ write the toric term as $G+vF$. The lengths of $G,F$ are $m+1,m$ respectively. All shorter **toric** terms vanish, while shorter charged terms in $\alpha$ are allowed. Write
$$
 U_n=\sum_{\substack{j\ge1\\n+j-1\ge1}}
       j(j+1)(n+j+1)u_j\partial_{z_{n+j-1}},\qquad n\ge0 .
$$
The equations after the shift substitution are
$$
 \begin{aligned}
    \delta F&=\delta G=0,\\
    U_nG-\sum_{l\ge1}(l+1)z_l U_{n+l}F
                   +4\,\mathbf 1_{n=0}u_1 F&=0\qquad(n\ge0).
 \end{aligned}                                                    \tag{1}
$$
Indeed on the array let $x,y$ shift $r,s$ up by one. Substitute $-\sum_{l\ge1}(l+1)z_l x^l$ for $v$ **after** taking the derivatives. The mixed second derivatives have the factor $v+\sum_{l\ge1}(l+1)z_l x^l$ and disappear. The other charged terms have the exterior factor $\sum_j(j+1)(x^j-y^j)u_j$. They disappear on exterior multiplication by $\sum_j(j+1)\sum_{i=0}^{j-1} x^{j-1-i}y^i u_j$. On the toric side this increases $n$ by $j-1$, producing $U_n$ on the derivatives with positive index. The $2\partial_v$ term at $n=0$ is multiplied only by $2u_1$, giving the last term of (1).

In the [rational elimination](generic-seventeen.py) we retain every toric monomial with at least $h+1$ distinct indices. The omitted lists give zero by $\delta$, since in exterior degree $h$ a list of exactly $h$ distinct indices allows just one exterior placement and its $\delta$ image is nonzero. On each list use all choices of $h$ odd positions among the distinct indices. Equation (1) is imposed on both lengths together. For all 21 required triples $(h,R,m)$ below the combined ranks equal the dimensions, totalling $244$. The largest system has $48$ columns. In particular $F=0$ there. Each toric direction is the diagonal representative times a nonzero constant, independent of the radial direction because the simple eigenvalue is nonzero. The area factors are therefore units. Vanishing of the value and first derivative gives multiplicity at least two in the leading area coefficient.

## A first jet at the cubic spectrum

For $(h,R,m)=(1,4,3)$ there is a further zero on each of the six lines of spectrum $(2,-3,1)$. Use the [cyclic chart](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) at $N=3$. Test $H\alpha$ in exterior degree two of $\ker H$. This detects $\alpha$ by $\delta H\alpha=2R\alpha$ and preserves length. Count the spectral parameter and all nonlinear modes with weight one, and retain total length four. The linear commutator acts on $P^iQ^j$ by $i-j$ times the parameter, choosing $-v$ for this parameter in the notation of the cyclic equations.

For each charge-zero occupation list of length $b\le4$ use the [first occupied label basis](resonances.md#torsion-and-the-special-ranks) with parameter power $4-b$. Drop only toric lists shorter than three. The normal differential raises total length by one. Its bracket part raises $b$ by one and its linear part raises the parameter power by one. Read the outputs containing the first occupied exterior label. On the $43$ columns other than the toric length-three column, the exact rank is $25$. On adjoining that column the rank is $26$. Thus no cocycle has a nonzero first spectral derivative there. The value already vanishes by the [cubic equation](cyclic-leading.md#an-equation-on-the-first-toric-coefficient). Changing the order of the roots gives the assertion on every line.

## Degree and descent

Use [the degree test](generic-fourteen.md#a-uniform-degree-test) with $m\ge h+1$ and $m+\binom{h+1}{2}\le R\le(T-1)/2$. Start with the old repeated-root bound $v$ in that test, including the parity $v\equiv R-m\pmod2$. Use $v$ here for multiplicity. A surviving case requires
$$
 T-2R-2h+m-3s-3v-6-6\,\mathbf1_{h=1,\ R>2m-1}
                       -6\,\mathbf1_{(h,R,m)=(1,4,3)}
$$
to be nonnegative and different from one, where $s\ge0$ is the first vertical symmetric count. Before using the last subtraction, the 21 triples recorded in the [log](generic-seventeen.log) are all possibilities with $v=1$ under nonnegativity at $s=0$. For them increase $v$ to three by (1) and parity. For $v=0$ increase it to two by the value calculation and parity. Other $v$ need no increase. The remaining cases for $T=27,29,31$ are exactly
$$
\begin{array}{c|c|c}
 h&R&s\\\hline
 1&3&0,1,2\\
 1&4&0,1\\
 1&5&0\\
 2&6,8&0,1\\
 2&7,9,11&0 .
\end{array}
$$
They all vanish by the [ordinary vertical ranks](vertical.md#ordinary-ranks-and-the-pole-bound) and the [translation kernel ranks](generic-fourteen.md#ranks). This excludes every first positive-exterior generic component.

For $h=0$ the [scalar bound](scalar-multiplicity.md) requires $T\ge33$ at $R\ge2$. At $R=1$ the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) therefore leaves plane weight $2(T-1)$ and degree at most eight. At any of the three orders where relative planar cohomology through that degree vanishes, the absolute groups vanish as well by taking linear cohomology first. Index zero vanishes by the [linear calculation](planar-low.md). The [nonresonant comparison](generic.md#forgetting-the-plane-support-in-positive-index) then gives vanishing on the entire nonresonant open at that order. Indeed the ordered normalized family is affine, the ordinary diagonal differential is independent of the spectrum at zero plane constant and the coefficients are torsion-free. Zero over the fraction field implies zero on the whole ordered cover. Trace removes the ordering and determinant normalization. This uses the full Taylor bound $5T+50$, including the moving frame and the supported comparison. The argument does not remove special torsion at $h\ge2$.

Run `python3 -IB generic-seventeen.py | cmp - generic-seventeen.log` here.
