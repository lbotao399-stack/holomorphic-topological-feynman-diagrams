# Exact half-plane Poisson sigma model through five insertions

This evaluates the boundary weights left open in [the topological calculation](../REPORT.md#6-stretch-b-poisson-sigma-model-on-the-upper-half-plane-heat-kernel-gauge-with-images) and [PLAN §10](../../../../PLAN.md). The physical diagrams have two ordered boundary observables and one outgoing pair at each Poisson vertex. All Poisson tensors and boundary observables may carry arbitrary target-space jets. The weights themselves have been computed in the literature. Here they follow from a separate heat-image calculation by Fourier transformation, directed circulations and a recursion for logarithmic volumes. We use a published period lattice bound. No table of graph values or associativity equations enters their evaluation.

| Poisson vertices | All ordered labelings | Nonzero | Orbits with reflection | Direct integrals | Nonzero direct | Least raw common denominator |
|---:|---:|---:|---:|---:|---:|---:|
|1|2|2|1|1|1|2|
|2|36|28|4|2|2|24|
|3|1728|536|26|14|5|48|
|4|160000|89136|256|145|121|23040|
|[5](fifth/README.md)|24300000|8644192|3570|2185|1062|46080|

The [fifth-order table](fifth/weights.json) uses an additional phase-boundary reduction. Its [cycle-block argument](fifth/blocks.md) applies to every odd insertion order. The derivation below covers the first four orders.

The insertion order is the power of the star-product parameter. Counting both boundary vertices in a connected graph gives one fewer graph loop than this order. Only these two-observable boundary graphs in the harmonic gauge are covered here.

[weights.json](weights.json) lists the individual integrals and the coefficients in the star product. The latter have a separate entry for each nonzero orbit with the two boundary labels held fixed. For example, the raw values for 01, 0101, 0301, 1301 and 1302 are
\[
 \frac12,\quad\frac14,\quad\frac1{12},\quad-\frac1{12},\quad-\frac1{24}.
\]
This recovers the normalization \(1,1/2,1/3,-1/3,-1/6\) in [the earlier numerical check](../t4_psm.py). Higher examples include
\[
 I_{010202}=\frac1{24},\qquad I_{01012323}=\frac{17}{1440},
 \qquad I_{03143523}=-\frac{17}{23040},\qquad I_{03243513}=-\frac1{23040}.
\]

## Higher orders from the finite tables

The [cut theorem](articulation/README.md) determines the integrals for
an arbitrary odd number of Poisson vertices when the aerial graph
is connected and every cycle block with both grounds retained has
rank at most four. The [angular recursion](articulation/angles.md)
also treats polynomial insertions on rooted trees with monochromatic
branches, in the stated choice of angle lifts.

## Original integrals and graph coverage

The two targets 0 and 1 lie on the real axis at those coordinates. Put \(p_i=x_i+i y_i\) in the upper half-plane for aerial labels \(2,\ldots,n+1\), using \(i\) in the scalar term as the imaginary unit. The encoding reads the two successive targets at each aerial vertex, in order. The measure orientation is the product of \(dx_i\,dy_i\) in vertex order. For the edge \(p\to h\) the one-form in the ordered wedge is
\[
 \frac{d\arg(h-p)-d\arg(h-\bar p)}{2\pi}.
\]
Indeed each image has the positive heat multiplier \(e^{-|Z|^2/t}|Z|^2dt/t^2\) of total mass one on \(t>0\), with \(Z\) its own discrepancy. For any fixed image pattern the map to the \(2n\) unit directions has regular multiplicity at most one. Prescribing those directions gives affine linear collinearity equations, and at a regular preimage their coefficient matrix is invertible by the direction derivative. The change-of-variables formula with multiplicity thus bounds each absolute normalized image integral by one. This also proves absolute convergence with independent heat integrations before any cancellations.

Self-edges are excluded. Repeating a target gives zero. For sorted distinct targets the integral is unchanged by aerial relabeling and picks up one minus sign per reversed pair when sorting. Reflection through \(x=1/2\) exchanges 0 and 1 with sign \((-1)^n\), since all \(2n\) one-forms change sign and each upper half-plane reverses orientation. An odd stabilizer therefore forces zero. Omitting a ground label gives a common dilation fixing the other, annihilated by every angle. Distinct aerial connected components factor by absolute convergence. These are the reductions in [angular.py](angular.py) and [product.py](product.py).

For a fixed sorted labeled graph, direct one target derivative along each edge, acting on the tensor or observable at its head. Use the ordered tail indices on that Poisson bivector. Its weight in the product is \(2^n I_\Gamma/n!\), since reversing a pair changes both signs. For one representative of an aerial relabeling orbit multiply also by its number of distinct sorted labelings. This is the convention with first-order coefficient one. As a check, [product.py](product.py) expands on the plane with an arbitrary formal scalar times the constant area bivector. The two bracketings on three independent observables agree on respectively 6, 63, 312 and 2802 nonzero jet monomials. Omitting the outer operation of the tested positive order in each bracketing gives respectively 4, 42, 240 and 1960 unequal coefficients.

## The ordered-height transform

Use \(m\) for the number of edges with aerial head and \(B\) for the \(2n\)-by-\(n\) incidence, tail positive, discarding ground columns. In this section the subscript \(e\) selects an edge. Write \(p^s=x_p+i s y_p\) for \(s=\pm1\). The edge form is
\[
 (4\pi i)^{-1}\sum_{s,t=\pm1} s\,d\log(p^s-h^t).
\]
For a ground head the two \(t\)'s are identical. Work first at fixed positive pairwise distinct heights. With \(a=s y_p-t y_h\), \(\epsilon=\operatorname{sgn}a\),
\[
 (x+i a)^{-1}=-i\epsilon\int_0^\infty e^{i\epsilon k(x+i a)}\,dk.
\]
Absorb \(\epsilon\) into the derivative row. With \(D=\operatorname{diag}(\epsilon_e)\), the resulting rows are \([DB,i A]\). Here \(A_{e,p}=\epsilon_e s_e\) and \(A_{e,h}=-\epsilon_e t_e\) at aerial endpoints. The entry at the higher endpoint is one and that at the lower aerial endpoint is free in \(\{1,-1\}\). All other entries vanish. This parametrizes the image sum bijectively by all \(\epsilon\) and lower signs. The exterior coefficient still includes \(\prod_e s_e=\prod_e\epsilon_e A_{e,p}\).

Horizontal integration imposes \((DB)^{\mathsf T}k=0\) with factor \((2\pi)^n\). The two grounds are now identified for conservation. The phase is \(-i\sum_{h_e=1}\epsilon_e k_e\). To justify this inversion, the identified graph for any direct candidate is connected and has no bridge. Indeed a bridge would separate a nonempty set of \(r\) aerial points with at least \(2r-1\) internal outgoing edges. Their angular forms annihilate horizontal translation and common dilation, so their wedge vanishes. More explicitly, distinct outgoing targets exclude such a bridge for two or fewer vertices in the separated set. A set of all aerial vertices leaves at most one ground edge. The remaining possibility is three separated vertices out of four. The fourth then hits both grounds, and switching those two targets gives an odd stabilizer. The script also checks that every full-dimensional orientation has all edges in cycles. For a bridgeless graph the separate horizontal rational functions are absolutely integrable. To see this, order all real coordinates including the grounds, and order the gaps larger than 2 by decreasing size. Removing the largest \(j\) such gaps cuts the ordered list into \(j+1\) blocks. At least \(j+1\) edges cross between them, since the contracted connected graph remains bridgeless and the two grounds are in one block. Each denominator is bounded below by its largest crossed gap, or by a positive height-dependent constant. Summing dyadic bands of gaps in this order converges by the strict prefix counts. Bounded gaps contribute finite volume, with one gap fixed by the ground separation. Now use Gaussian damping tending to one in the horizontal coordinates. The dual Gaussian tends to the delta measure in the \(n\) divergence coordinates. Solve those coordinates by a grounded spanning tree \(T\), with absolute determinant one. In the remaining chord coordinates each edge frequency on the zero-divergence fibre is a nonzero linear function, by absence of bridges. The orthant boundaries have fibre measure zero, and the exponential damping on the chords dominates uniformly. The fibre integral is continuous at zero, proving the formula.

At given \(\epsilon\) this orthant section is the nonnegative circulation cone in the oriented graph. Its rays are directed simple cycles by successive subtraction of a smallest edge flow around a directed cycle. Ignore cones of dimension below \(n\). Triangulate a full cone by picking its first ray and coning over the facets missing it, recursively. Each such facet is a coordinate-zero section deleting an edge of this ray. The dimension on a union of cycles is its edge count minus its vertex count plus its component count, including isolated vertices, since summing the cycles is strictly positive on that support. This proves the enumeration used by the function cones. Opposite orientations use the same order of cycle edge sets.

Let \(M\) have the \(n\) cycle vectors of one simplex as rows, \(W\) be the ordered chords, and \(b_j=-\sum_{h_e=1}M_{je}\epsilon_e\). Each \(b_j\) is \(0,\pm1\) and some entry is nonzero since the original graph connects the two grounds. The chord Jacobian is \(|\det M_W|\). Using \(MDB=0\) gives
\[
 |\det M_W|\,\det[DB,A]
 =\operatorname{sgn}(T,W)\det((DB)_T)\operatorname{sgn}(\det M_W)\det(MA).
\]
Integration on the cycle rays now gives the reciprocal linear forms with real parts \(MAy\) and imaginary parts \(-b\).

Order the heights by \(y_{\rho_1}>\cdots>y_{\rho_n}>0\), and let \(u_j=2(y_{\rho_j}-y_{\rho_{j+1}})\), using zero as the last lower height. Then \(MAy=Hu\), where \(H_{kj}=\frac12\sum_{l\le j}(MA)_{k,\rho_l}\). Nonnegativity follows from the higher endpoint rule. Integrality follows from even cycle degree at each vertex. Discard zero determinants. The signed coefficient is
\[
 C=\left(\prod_e\epsilon_e A_{e,p}\right)
 \operatorname{sgn}(T,W)\det((DB)_T)\operatorname{sgn}(\det M_W)
 \operatorname{sgn}(\rho)\det H .
\]
Combining the grouped-coordinate sign, the \(2^{2n-m}\) repeated ground factors, and the Fourier constants, we obtain
\[
 I_\Gamma=
 \frac{i^n(-1)^{n(n-1)/2}}{2^m(2\pi)^n}
 \int_{u>0}\sum C\,\prod_{j=1}^n(H_j u-i b_j)^{-1}\,d^nu.
\]
In particular the phase prefactor is one at even \(n\) and \(i\) at odd \(n\). The integral is absolutely convergent **after summation**. Individual summands can diverge.

## Removing the phases

[prepare.py](prepare.py) separates the opposite shifts by
\[
 \frac1{(U-i)(V+i)}=\frac1{U+V}
 \left(\frac1{U-i}+\frac1{V+i}\right).
\]
This preserves invertibility of the real matrix by row addition. Once only one sign remains, fold terms with \(+i\) onto those with \(-i\), multiplying by \((-1)^n\). This gives the same real part for even \(n\) or imaginary part for odd \(n\). The original sum has exactly that parity by orientation reversal. In the folded sum \(b_j\) is zero or one.

For fixed \(x>0\), \(\sum x_j=1\), write \(u=r x\). With a complex shift \(z\) in place of \(-i\), the radial integrand against \(dr/r\) is
\[
 f(r/z)=\prod_j\frac{r}{r H_jx+z b_j}.
\]
It vanishes at zero and tends to \(c=\prod_j(H_j x)^{-1}\) at infinity. Subtract \(c\,r/(r+z)\). The resulting integral is independent of \(z\) from 1 to \(-i\) by contour rotation, with both end arcs vanishing. The subtracted term integrates up to \(R\) to \(c(\log(R+z)-\log z)\). Thus the imaginary part at \(-i\) gives \(c\pi/2\). For odd \(n\) the answer is therefore the integral over the simplex of the folded unshifted sum multiplied by \(-\pi/2\) and by \(1/(2^m(2\pi)^n)\). Absolute convergence of the simplex sum follows from the original absolute integral by doing the radial integral first. For even \(n\), the real part has the same radial finite part as the positive shift \(z=1\). The logarithmic coefficient of the sum vanishes by absolute convergence.

Here is a convergence check for the positive shift in the even case, needed when changing the cutoff. Homogenize by a further positive coordinate \(t\), making each term, relative to logarithmic projective measure,
\[
 \frac{\prod_i u_i}{\prod_j(H_j u+z b_j t)}.
\]
Order all \(n+1\) coordinates by size and take successive smaller-to-larger ratios. The measure becomes the product of logarithmic differentials of the ratios. Factor each denominator by its largest supported coordinate. The remaining expression is analytic on the closed ratio cube for \(z=1,-i\), since its leading terms cannot cancel. All powers left in the numerator are nonnegative. Indeed for a split into large and small coordinates, the number of rows seeing the large coordinates is at least the number of large \(u\)'s, by the independent large columns of \(H\).

On a generic ratio-zero face, a term can survive only at equality in that count. Every leading denominator then contains a real \(u\) contribution. If \(t\) is large, the rows seeing the large \(u\)'s already exhaust the count, so no row can lead with \(t\) alone. If \(t\) is small each small row still has nonempty \(H\) support. Consequently the sum restricted to the face is a real rational function of \(z\), bounded at zero and infinity, with possible poles only on the negative real axis. Its real part vanishes at \(-i\) by original integrability. Rescaling \(t\) by a positive factor close to one keeps the same generic face and gives vanishing real part on an interval of the imaginary axis. The rational function must be odd. It has no possible pole left and hence is zero. By continuity this holds on all ratio-zero faces, so the sum contains every required ratio factor at \(z=1\). This proves absolute convergence of the positive sum, including at corners.

At even order adjoin the row \((0,\ldots,0,1)\) to the rows \((H_j,b_j)\). At odd order retain just \(H\). The resulting square matrices and the scalar normalization above are the input to [the logarithmic volume evaluation](volumes.md).

## Lattice and replay

[Banks, Panzer and Pym, Theorem 1.2 and Table 1](https://arxiv.org/pdf/1812.11649) give the real lattice denominators \(2,24,48,5760\) in orders one through four for absolutely integrable top forms on \(C_{n,2}\) in the integral algebra of normalized logarithmic cross-ratio forms. The fixed third boundary point is infinity. Each aerial edge, doubled, is the sum of the normalized logarithmic differentials of \((h-p)/(h-\bar p)\) and \((\bar h-p)/(\bar h-\bar p)\), cross ratios using infinity. For a real target they coincide, so no doubling is needed. Thus multiplying the integral by \(2^m\) puts it in the indicated lattice. [certify.py](certify.py) verifies the enclosure for each such lattice coordinate lies within \(1/10000\) of a unique integer, using rational bounds for \(\pi\) by the alternating arctangent series in Machin's formula.

Run from this directory with Python 3.10 or higher and GNU C++17. The first command regenerates the integration from scratch and compares both archived files. The second verifies the lattice and product arithmetic from [the fixed-point integers](volumes.txt) alone.

~~~sh
python3 -B check.py
python3 -B check.py --arithmetic
~~~
