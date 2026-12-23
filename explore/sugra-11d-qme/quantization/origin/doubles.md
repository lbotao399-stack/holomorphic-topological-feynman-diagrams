# Two scalar tests for the order-seven image on the invertible pencils

Let $E=E(5|10)$ and use the [absolute support sequence](README.md). In degree twenty-three and principal weight fifty-five, the image of the global group $H^{23}_{f=0}(E)_{55}$ on the full open stratum of invertible three-space pencils has **dimension at most two**. Each possible scalar uses the planar weight-fourteen degree-nine [Metoki class](../../further-twist/coherence/planar.md), a degree-three frame primitive and a normal class supported at one of the following spectra, up to scale and permutation:
$$
                   (2,1,-3),\qquad (1,1,-2).
$$
In each case the normal calculation gives a module of length exactly one in a local spectral parameter. The second test includes nonsemisimple matrices. The bound concerns the global image, and does not assert that either projection is attained by a global class or by a particular physical residual.

## Removing the larger frame degrees

Write $a$ for the degree in the full $SL_5$ frame of [the commuting test](toric.md#two-consequences-of-the-moving-frame). There is a useful additional consequence of the ambient map (3) there. Under two successive changes of frame, the substitutions compose by group multiplication, also on the supported complexes. The exterior generators in degrees $3,5,7,9$ can be taken primitive for group multiplication by the universal Chern transgressions. Thus the operation taking the coefficient of any exterior monomial is the product of the operations taking its individual factors, in order up to the exterior sign. This follows by comparing the two-frame map with pullback along multiplication.

Both degree-twelve operations vanish, by $H^{11}_{f=0}(E)_{55}=0$ in [the six-input calculation](toric.md#lower-global-groups-at-weight-fifty-five). Hence every product containing the pair $3,9$ or $5,7$ vanishes. In particular this removes the remaining degrees $15,17,24$ of [the spectral test](resonances.md#torsion-and-the-special-ranks). Consequently every global-image test has
$$
                          a\le10.                               \tag{1}
$$

## A chart through the double root

Normalize the determinant by the same unramified cube-root choice as in [the generic comparison](generic.md#the-normalized-moving-family). Near a double root choose the unique simple eigenvalue, denoted by $-2\sigma$. Separate its axis, taken second, from the complementary two-dimensional invariant subspace. On the latter write the matrix as $\sigma(1_2+Z)$ with $Z$ traceless. Set
$$
      u=\operatorname{tr}(Z^2)/2,\qquad -2\sigma^3(1-u)=1 .
$$
Use the chart where the selected eigenvalue is simple and all extra distinct resonances through the chosen cutoff are removed. At $u=0$ this retains **every** $Z$ with $Z^2=0$. The scalar $u$ is a local parameter there.

Replace the normal torus in the [moving comparison](generic.md) by $GL_2$ on the two-dimensional block, with the inverse determinant on the second axis. It acts also by conjugation on $Z$. Indeed the simple eigenvalue and its spectral projector determine the two blocks. Choosing their volume frame leaves exactly this group in the normal determinant-one frame. The base with ordered simple root is obtained from $SL_5$, the three entries of $Z$ and $\sigma$ subject to the displayed relation, by quotienting by this normal group, the plane $SL_2$ and the same six shears. After adjoining the complementary plane the quotient uses only the two reductive factors. Use normal invariants and planar basic forms as before, with $DZ=D\sigma=0$ on the frame space.

For the normal nonlinear fields take (1) of [the resonant lift](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) with $N=2,l=1$. Thus $i+j$ is even, $i+j\ge4$ and $k=(i+j)/2$. These fields are stable under the normal group. Its scalar subgroup acts trivially on them. Keep the full equation (2) there with the indicated nondiagonal $M$. Its square including the frame is the simultaneous action of $bM$, zero on normal invariants since $M$ commutes with $Z$. At $Z=0$ the same argument removing the second vector component by a multiple of $My$ proves the higher linear comparison. At nonzero nilpotent $Z$ the comparison still holds. On the first count step, exactness of the finite free comparison cone is open and invariant under the block group. Every nonzero nilpotent orbit has zero in its closure. A failed comparison would therefore fail at zero as well. With distinct eigenvalues the nonresonant comparison applies. The support pairs and the chart descent do not change, with the three $Z$ parameters in place of the ordered spectral parameter and two orbit coordinates. This gives the all-jet chart including the collision. The index-zero transgression is also unchanged since $DM=0$ in this frame.

For positive normal weight $2R$, (3) of [the positive comparison](resonances.md#positive-weights-and-the-plane-constant) again gives injection at $b=0$ and detection by the class of $HP$ in the kernel of the weighted contraction $H$. Here $P$ denotes the ordinary restriction class. The contraction on the frame induced by $M$ is zero on cohomology: before taking the normal group invariants use right invariant frame representatives and the vanishing of insertion for each constant matrix, then take the indicated linear combination and invariants. At $b=0$ the linear commutator in the normal complex is given by $Z$, up to the unit $\sigma$. Scaling all even normal coefficients by a common unit absorbs this factor and preserves $\ker H$. The surviving frame and planar groups are the same as before. In (4) of that calculation, $3R$ is the total normal order minus the number of normal inputs even before taking invariants, since $k=(i+j)/2$.

## Equivariant coefficients at the collision

On auxiliary Hamiltonian variables $P,Q$ use
$$
          E_+=P\partial_Q,\qquad E_-=Q\partial_P,\qquad
          Z(u)=E_++uE_- .
$$
The normal coefficient spaces before invariants are sums of even symmetric powers of the doublet. This holds also for the kernel of $H$ by equivariance. On a copy of $\operatorname{Sym}^{2j}$ the equivariant polynomial functions of a traceless matrix $Z$ form a free rank-one module over $\mathbb C[u]$. Restriction to $Z(u)$ identifies it with the kernel of $Z(u)$ acting on the representation. To see this, identify traceless matrices with binary quadratics by the Hamiltonian correspondence. The $j$th power of the quadratic gives an equivariant polynomial with nonvanishing value on the displayed section, including at $u=0$. The kernel has dimension one for both nonzero semisimple and nonzero nilpotent matrices by the doublet weight basis. On the section a highest coefficient of this polynomial is constant nonzero. Therefore every section of the kernel is a polynomial multiple of this generator, and restriction of an equivariant polynomial is injective by conjugacy on the dense semisimple locus. This proof also works after the scalar étale extension by $\sigma$ and localization on the chosen chart.

Thus the special fibre of the invariant module is the space of **highest vectors evaluated at a nonzero nilpotent**, with the nilpotent contribution to the differential included. For the distinct resonance $N=3$ keep instead the ordinary charge-zero words in the ordered frame. The projective eigenvalue variation can be taken in direction $\operatorname{diag}(1,0,-1)$, since this is independent of $(2,-3,1)$. The scalar restoring determinant one is a unit absorbed as above. Write $v$ for this parameter in the distinct case and $v=u$ in the double case.

## The remaining ranks

Let $h$ count exterior normal inputs and $n$ be planar degree. We need
$$
                n=6+2R-a-h,\qquad \text{planar weight }2(11-R).
$$
The two planar translations give $R\le12$. In either algebra at most eight distinct positive modes fit in total weight twenty-four. For $N=2$ the first multiplet has five letters of weight two and further ones cost at least four. For $N=3$ the multiplicities at weights one through four are $2,1,2,3$, and the next weight exceeds the remaining two units. Thus $h\le7$ by detection in degree $h+1$ of $\ker H$. By (1) the cases $R=11,12$ would require $n\ge11$, which the planar groups at weights zero and minus two exclude. As in [the relative planar tests](resonances.md#torsion-and-the-special-ranks), the possible absolute degrees three above the relative ones at weights fourteen and eight are detected by the planar frame, and $h=0$ is torsion-free. Counting the distinct letters in degree $h+1$ leaves
$$
 \begin{array}{c|c|c|c}
 R& n & (h,a) &\text{normal weight}\\ \hline
 4&9&(2,3)&8\\
 7&7&(3,10),(4,9),(5,8)&14 .
 \end{array}
$$
For example $h=5$ in the first row would require six distinct letters, which already cost at least fourteen.

The following ranks are for the differential **from degree $h$ to degree $h+1$ on $\ker H$**. The generic ranks are obtained by the diagonal calculation as in [the preceding test](resonances.md#torsion-and-the-special-ranks). At the double root its dimensions are still the zero-weight dimensions, by the equivariant coefficient calculation. Every entry in the last column is a rational rank for the doubled matrix over $\mathbb C[v]/v^2$, viewed as a matrix over $\mathbb C$.

| $N$ | $R$ | $h$ | Generic | Special | Modulo $v^2$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 4 | 2 | 16 | 15 | 31 |
| 3 | 4 | 2 | 30 | 29 | 59 |
| 2 | 7 | 3 | 371 | 371 | |
| 2 | 7 | 4 | 56 | 56 | |
| 2 | 7 | 5 | 1 | 1 | |
| 3 | 7 | 3 | 415 | 415 | |
| 3 | 7 | 4 | 68 | 68 | |
| 3 | 7 | 5 | 1 | 1 | |

For the distinct root the matrix is the bracket differential plus the linear term $\xi_{ij}\mapsto v(i-j)c_{ij}$. At the double root stack the linear action of $Z(v)$ on the source above the differential including its linear term $[Z(v),U]$. Subtract the rank of the linear action. This computes the rank on its kernel, including over the doubled scalar space, since the linear kernel is a subbundle. Explicitly for an input labelled $(i,j)$ the linear terms of the differential are
$$
   \xi_{ij}\longmapsto (j+1)c_{i-1,j+1}
                        +v(i+1)c_{i+1,j-1},
$$
omitting terms with negative indices. The stacked action has the same shifts on both parities, up to a common sign. At $R=4$ the [rational calculation](doubles.py) uses all $346$ columns in the double case, subtracting $302$ and $604$ for the linear action. The distinct case uses $68$ columns. For a matrix $A+vB$ the doubled calculation stacks the two columns $(A,B)$ and $(0,A)$ blockwise.

At $R=7$ the special rank lower bounds use the prime $1009$. For the nilpotent calculation on degree three, one needs only nonnegative cochain charges $(j-i)/2$ since every highest vector has nonnegative charge. Split the stacked matrix by charge plus total length, increased by one by all its terms. The [logged ranks](doubles.log) show the expected sum of highest dimensions, so the linear action has full expected rank modulo the prime and subtracting it is valid. In degrees four and five it already suffices to keep only the bracket part on the highest vectors. Indeed this part preserves the charge while the nilpotent term raises it. The rank of the bracket part on highest vectors is its rank on weight zero by complete reducibility. This is the lower bound obtained by the same charge-zero calculation as for the distinct roots. All these lower bounds exhaust the corresponding generic ranks.

In a local parameter ring each of the two maps at $R=4$ therefore has one nonunit nonzero elementary divisor. Its exponent is one: reducing modulo $v^2$ loses only one in rank from twice the generic rank. The torsion of the cokernel is also the torsion of cohomology in degree three, because the next image embeds in a free module. This proves the asserted length-one calculation. Reduction of a torsion class to the corresponding special cohomology is injective on that torsion. The scalar frame degree three and the planar Metoki group each have dimension one. The possible accompanying planar degree twelve at frame degree zero is detected by this same degree-three coefficient by [the planar frame test](toric.md#two-consequences-of-the-moving-frame).

## Descent across the double root

We give the gluing argument to distinguish a bound on the full open from a collection of pointwise tests. Keep the cube-root normalization for now. The spectral parameter is $b_0=\operatorname{tr}(M^2)/2$, with characteristic polynomial $x^3-b_0x-1$. Use the open $V$ of distinct roots and the étale chart $U$ selecting a simple root and omitting all extra distinct resonance values through the cutoff. Over the double-root divisor the selection is unique, so the map is an isomorphism there, including over a Jordan matrix. On the overlap $U^\times$ we have the generic open with one eigenvalue distinguished.

These charts have the usual exact sequence with difference map from cohomology on $V,U$ to cohomology on $U^\times$. Indeed compare the two support triangles for the double-root divisor and its pullback to $U$. The supported terms agree by étale excision. To check it here, take the bounded pencil and linear-count filtrations of [the comparison](generic.md#comparison-with-all-jets). On the linear-over-$A$ step the ordinary localization complexes have the same local cohomology along the divisor: these modules are unions of parts annihilated by powers of the defining ideal, and all corresponding thickenings agree under the étale map. This proves the comparison through the filtrations as well. The spectral functions and étale changes can be used on the formal neighborhoods by lifting the simple root; on each infinitesimal neighborhood the lift is unique once the polynomial coefficients are specified. Equivalently one may lift the spectral polynomial locally off the integrable locus and compare on the common étale pullbacks, where the same reductions and the same open and closed subsets result.

The degree-twenty-two difference map is onto. Here are details for this step.

1. On the ordered generic locus use the finite filtration by $(R,m)$ of [the regular gluing argument](resonances.md#gluing-on-the-ordered-curve). The degree-twenty-two groups have associated quotients given by constant vector spaces with regular coefficients. Their diagonal direction may be taken as $\operatorname{diag}(1,0,-1)$ with the distinguished axis second. Changes to a different axis act on the associated quotients by units since the matrices remain invertible. Permutations also act regularly there by permuting the diagonal axes and the determinant-one frame. These statements need only the changes on the associated quotients.
2. In the chosen direction the restriction from $U$ contains all generic sections on $U^\times$ with sufficiently high vanishing at the double roots. This follows by finite generation and localization on the chart: use the invariant modules above and the left frame invariants as in the ordered-curve calculation. The generic comparison is literally restriction to diagonal $Z$ and the commuting normal modes, followed by descent under the interchange of the two remaining axes. It is linear over the chart parameter ring. Thus denominators on a finite basis can be cleared at the removed points.
3. The normalized ordered curve $\sum_i\lambda_i=0,\ \prod_i\lambda_i=1$ is smooth and affine. Over the generic open, sections on $U^\times$ correspond to invariants under interchange of the two nondistinguished axes. Prescribe their finite pole parts and sufficiently many further jets at the branches where the distinguished eigenvalue is the simple one. The stabilizer of such a point is precisely this interchange, so the prescribed data extend consistently by permutation to the entire orbit on the ordered curve. At every added distinct resonance prescribe sufficiently high zeros for extension to $V$ in its local representative. On each associated quotient interpolate the finitely many jets by the Chinese remainder theorem with a divisor allowing the prescribed poles, then average over the permutations. The averaging respects the data since the changes on the associated quotient are regular units. A lift to the filtered group may also be averaged, by exactness of finite group invariants. Subtract the resulting common class and correct the sufficiently vanishing remainders by the local images. At each successive pair use the actual remainders, as in [the ordered gluing proof](resonances.md#gluing-on-the-ordered-curve). This needs no regularity of the change on higher components of a lift. It produces a generic invariant section extending to $V$ and agreeing with the prescribed section modulo the image from $U$. Extension on $V$ uses that same gluing proof, now with the $N=3$ charts included; the argument on degree twenty-two uses finite generation, independently of the degree-twenty-three ranks. This proves surjectivity.

Consequently the degree-twenty-three restriction to the two charts is injective. The ordered-curve argument on $V$ also gives injection into its resonance charts and the generic open. Taking invariants under the permutations and the determinant normalization leaves at most one independent test at each of the two unordered spectra, since the finite choices act transitively above each. The initial support sequence identifies the kernel of both tests in the global image with the classes lifted from the complementary pencil support. This proves the bound of two.

Run `python3 -IB doubles.py | cmp - doubles.log` in this directory for both first-order rational ranks and the special rank tests.
