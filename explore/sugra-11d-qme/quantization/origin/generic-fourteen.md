# Generic restrictions through order fourteen

Let $T=2k-3$, $7\le k\le14$. Restrict any global supported class of ordinary degree $T+12$ and principal weight $5T$ to invertible three-space pencils. **At every positive number $h$ of nonlinear normal vector ghosts the generic restriction vanishes.** The $h=1$ restriction also vanishes on every cyclic chart by [absence of spectral torsion](cyclic-leading.md#a-transverse-section-for-the-incoming-rank).

For $k=12,13,14$ the only possible first generic scalar component has $R=1$, with respective physical plane weights $40,44,48$ and degree at most eight. This last assertion follows from [the scalar multiplicity bound](scalar-multiplicity.md), since at $R\ge2$ it would require $T\ge33$. The [conserving wave ranks](../planar-chains.md) give zero relative cohomology through degree eight in all three weights. Adjoining the planar linear fields preserves this vanishing since each coefficient in that range has relative degree at most eight. At order eleven the same argument uses weight $36$.

Thus for $11\le k\le14$ the restriction of every global supported class is zero on the **entire nonresonant open** of [distinct spectra](generic.md), with the Taylor cutoff $5T+50$. Indeed index zero vanishes by the [planar calculation](planar-low.md). At positive index the [comparison after forgetting the plane support](generic.md#forgetting-the-plane-support-in-positive-index) embeds the answer on the ordered cover into ordinary cohomology at $b=0$. On that cover the nonlinear diagonal variables are free, the frame and plane differential is independent of the spectrum, and the coefficient ring is an affine localization. Hence a coefficient zero over the function field is zero over the cover, and trace gives the assertion before ordering. Scalar chart coefficients also vanish at resonances by torsion freeness. This leaves possible torsion at $h\ge2$.

## A uniform degree test

Take a frame component and fix $h\ge1$. For a first nonzero generic coefficient of index $R$ and nonlinear length $m$, the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) and [radial identities](vertical.md#the-leading-scalar) give
$$
  R\le(T-1)/2,\quad m\ge h+1,\quad R\ge m+\binom{h+1}{2}.
$$
Evaluate a nonzero tensor component on the diagonal directions, and remove the area factor from each slot as in the latter calculation. The remaining scalar $\Phi$ is homogeneous of degree $T-2R+h-2m$ and permutation sign $\operatorname{sgn}^{R-m}$. Its poles occur only on the three determinant lines. By permutation the pole orders agree, say $q$ with negative values allowed.

Write $s=m-h-q$. By the [vertical puncture calculation](vertical.md#the-vertical-puncture) we have $s\ge0$, since $R\ge3$ and $T-R>0$. The first vertical algebra must have nonzero **ordinary** cohomology with $h+2$ exterior slots, $s$ symmetric slots and vertical label sum $R$. The polynomial $(\det M)^q\Phi$ has degree
$$
                         T-2R-2h+m-3s .
$$
Here $M$ is the normal linear matrix. By [the cyclic leading equation](cyclic-leading.md#an-equation-on-the-first-toric-coefficient) the polynomial vanishes on the six lines of primitive spectrum $(2,-3,1)$. At $h=1$, $R>2m-1$ it also vanishes on the six lines of spectrum $(3,-4,1)$ by [the higher resonance inequality](cyclic-leading.md#higher-cyclic-spectra) at $d=1$. The product of the line equations for either spectrum is symmetric up to a constant normalization. Indeed its permutation character can only be the trivial or sign character and it is nonzero at a generic repeated root.

At $h=1$ choose the exterior position with smaller index among two nonzero placements in the same occupation list. There are two such placements by $\delta\Gamma=0$. The [commuting powers bound](cyclic-leading.md#one-exterior-ghost) gives multiplicity at least $2m-3$ on each repeated-root line. At larger $h$ use just multiplicity zero as a lower bound. Let $v$ be the smallest integer at least that lower bound with $v\equiv R-m$ modulo two. This multiplicity holds since interchanging the equal roots acts by reflection. Removing the stated factors leaves a symmetric polynomial of degree
$$
 T-2R-2h+m-3s-3v-6-6\,{\bf1}_{\{h=1,\ R>2m-1\}} .              \tag{1}
$$
Hence (1) must be nonnegative and different from one. These conditions apply also if $q<0$. At fixed $T$ they give finite ranges without any plane ranks.

Through $T=25$ the [complete enumeration](generic-fourteen.log) leaves
$$
 \begin{array}{c|c|c}
 h&R&s\\ \hline
 1&3&0,1,2\\
 1&4&0,1\\
 1&5&0\\
 2&6,8&0,1\\
 2&7,9,11&0
 \end{array}
$$
The first row vanishes by [the earlier ordinary ranks](vertical.md#ordinary-ranks-and-the-pole-bound). We treat the rest together.

## Keeping a single vertical translation

Use the fields $D_{ij}$ with bracket
$$
 [D_{ij},D_{kl}]=((j+1)k-(l+1)i)D_{i+k-1,j+l}.
$$
The chains have $d$ exterior slots and $s$ symmetric slots with $\sum j=R$, $\sum i=R+d+s$. Write $A_d$ for those with the exterior translation $D_{00}$ and $B_d$ for those without. Since the positive fields form a subalgebra, $B$ is a subcomplex. The projection of the boundary from $A_d$ to $B_{d-1}$ is the translation action on all the remaining slots. It is onto at $R>0$: its dual multiplies by the sum of the momenta in the vertical variable after using the derivative basis. In the exterior slots of second label zero a positive power of the corresponding momentum is mandatory. This subspace is preserved by multiplication, which is injective because there is at least one slot. Alternation and symmetrization preserve the injection.

Call the kernel $K_d$. It is a subcomplex by the square-zero boundary. Its inclusion is a comparison since the quotient fits into the short exact sequence with subcomplex $B$ and quotient $A/K$, whose connecting map is the isomorphism induced by translation. In particular
$$
             \dim K_d=\dim A_d-\dim B_{d-1}.
$$
For $s=0$ we take the full boundary on $A_d$ and subtract $\dim B_{d-1}$ from its rank to obtain the boundary rank on $K_d$. This is the rank of projection to $B_{d-1}$ restricted to the image.

For $s=1$ there is a smaller matrix. Use the first label $i$ on the single symmetric slot and keep only
$$
 \text{source } A_d^{i\le1},\qquad
 \text{target } B_{d-1}^{i=0}\oplus A_{d-1}^{i=0}.
$$
Subtract $\dim B_{d-1}^{i=0}$ from this rank. To see equality with the rank on $K_d$, the translation acting on that slot lowers $i$ by one with coefficient $\pm i$. On any other slot it preserves $i$. Thus the omitted source with $i\ge2$ maps isomorphically to the omitted $B$ rows with $i\ge1$, by triangularity with nonzero diagonal. Every kernel vector of the retained $B$ rows on the retained source lifts uniquely to $K_d$. The omitted columns cannot enter the retained $A$ rows since any bracket lowers the symmetric first label by at most one. Moreover projection to $i=0$ is injective on $K_{d-1}$ by the same triangularity, starting with $i=1$. The retained $B$ rows have full rank. This proves the smaller formula over the rationals.

## Ranks

Using [the signed vertical boundary](vertical.py) the [modular elimination](generic-fourteen.py) at $1009$ yields the following results. The ranks are lower bounds in characteristic zero by the integral matrices and the rational dimension subtractions just proved. They are listed in cochain order at $d=h+2$.
$$
\begin{array}{ccc|rrr}
 h&R&s&\dim K_d&\text{incoming}&\text{outgoing}\\ \hline
 1&4&0&3&0&3\\
 1&4&1&61&5&56\\
 1&5&0&3&0&3\\
 2&6&0&46&4&42\\
 2&6&1&883&138&745\\
 2&7&0&68&4&64\\
 2&8&0&91&5&86\\
 2&8&1&2494&272&2222\\
 2&9&0&123&5&118\\
 2&11&0&202&6&196
\end{array}
$$
Each rank sum exhausts the middle dimension. Thus all the possible first positive-exterior generic components are excluded. Run the [Python replay](generic-fourteen.py) in this directory and compare standard output with [the transcript](generic-fourteen.log).
