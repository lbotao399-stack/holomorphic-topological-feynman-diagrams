# Vanishing on the nonresonant open at order eighteen

Take the [absolute supported class](README.md) at $T=2k-3=33$, degree $45$, principal weight $165$. On the full [nonresonant open](generic.md) of invertible three-space pencils the following restrictions of every global class vanish.

* Every component with at least two nonlinear normal vector ghosts.
* The entire scalar component, including index one.
* Every one-ghost component, including index three.

Here $h$ counts these ghosts, $R$ is the sum of the nonlinear indices and $m$ the nonlinear length, in the [toric restriction](toric.md). At one ghost we first prove injectivity of the index-three projection on the global image, then remove its plane factor.

## Possible indices

For $h=0$ the [scalar inequality](scalar-multiplicity.md) rules out a first index $R\ge3$ since $12R+9>33$. The [coupled axis test](scalar-axis.md) rules out $R=2$. Index zero vanishes by [the linear calculation](planar-low.md).

For $h>0$ choose the first pair $(R,m)$ in a fixed frame component. Apply the [repeated-root equations](generic-seventeen.md) to this pair. The [enumeration](generic-eighteen.py) uses
$$
  h+1\le m,\qquad m+\binom{h+1}2\le R\le16 .
$$
Let $v$ start at the least integer of parity $R-m$ at least $2m-3$ for $h=1$, or at least zero for $h>1$. A value of zero increases to two by the double-root value equation. In every case with $v=1$ the two-length matrix has full column rank by the [rational calculations](generic-eighteen.log), so it increases to three. The cubic first-derivative test at $(h,R,m)=(1,4,3)$ also applies. For $s$ the [symmetric count](generic-fourteen.md#a-uniform-degree-test), the remaining invariant polynomial has degree
$$
  33-2R-2h+m-3s-3v-6
   -6\mathbf1_{h=1,\ R>2m-1}
   -6\mathbf1_{(h,R,m)=(1,4,3)}.
$$
This must be nonnegative and different from one. The resulting cases before the vertical tests are
$$
\begin{array}{c|c|c}
 h&R&s\\ \hline
 1&3&0,1,2,3,4\\
 1&4,6&0,1\\
 1&5&0,1,2\\
 1&7&0\\
 2&6,8,10&0,1\\
 2&7&0,1,2\\
 2&9,11,13&0
\end{array}
$$

## Vertical ranks

Use the [translation kernel](generic-fourteen.md#keeping-a-single-vertical-translation) $K_d$ in exterior degree $d=h+2$. At $s>0$ sort the symmetric labels by $(j,i)$, with $D_{ij}$ as in the [axis algebra](vertical.md#the-axis-and-two-horizontal-variables). A word in $A_d$ is a pivot when the largest symmetric label is unique and has $i>0$. Remove the translation and lower that last $i$ by one. The resulting $B_{d-1}$ word determines the pivot uniquely, by raising the last $i$ and restoring the translation. Its coefficient is $\pm i$. Acting instead on any other slot leaves the largest symmetric label unchanged. The last $i$ of the resulting $B$ word is then strictly higher than in the pivot output. This gives a triangular isomorphism to $B_{d-1}$ and proves that the nonpivot coordinates identify $K_d$ with a coordinate space. After solving the $B$ rows, use the same projection on the target since the boundary preserves $K$. At $s=0$ use the full projected boundary and subtract $\dim B_{d-1}$ from its rank by the [translation surjection](generic-fourteen.md#keeping-a-single-vertical-translation).

Besides the [first ranks](vertical.md#ordinary-ranks-and-the-pole-bound) and the [previous kernel ranks](generic-fourteen.md#ranks), the [two consecutive boundaries](generic-eighteen.cpp) give
$$
\begin{array}{ccc|rrr}
 h&R&s&\dim K_d&\text{incoming}&\text{outgoing}\\ \hline
 1&5&1&99&6&93\\
 1&5&2&810&99&711\\
 1&6&0&4&0&4\\
 1&6&1&145&7&138\\
 1&7&0&4&0&4\\
 2&7&1&1527&200&1327\\
 2&7&2&11857&2290&9567\\
 2&10&0&157&6&151\\
 2&10&1&5823&470&5353\\
 2&13&0&308&7&301
\end{array}
$$
The columns use the exterior signs and all symmetric multiplicities of the [vertical differential](vertical.py). The ranks are lower bounds at prime $251$. The pivot divisors are positive integers below $64$. The [sparse stage](../quadratic/regular/pivot.hpp) uses modular operations and the [dense panels](../odd/mixed/panels.hpp) reduce between products with $L\cdot250^2<2^{24}$ for panel width $L=160$. The rank sums equal the rational dimensions. This excludes every first index at $h\ge2$ and every first index $R>3$ at $h=1$.

## Removing the scalar and isolating the one-ghost coefficient

The [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) gives plane weight $2(T-R)$ and degree $6+2R-a-h$ at ambient frame degree $a$. Thus $h=0,R=1$ has weight $64$ and degree at most eight. The [conserving wave ranks](../planar-chains.md#conserving-waves) give the exact relative dimension differences in degrees five through eight,
$$
 0,\qquad 31-31=0,\qquad1609-31-1578=0,\qquad37601-1578-36023=0.
$$
Lower degrees have no translation-row invariants. Taking cohomology of the linear fields first adds possible terms from three degrees lower, which also vanish. Hence the index-one projection is zero in every frame. Its kernel is zero by the scalar calculation above.

For $h=1,R=3$ the weight is $60$ and the degree is $11-a$. At positive frame degree $a\ge3$, the [plane calculation](../planar-later.log) removes it, including the absolute linear-field contribution. The remaining test in that sector is frame degree zero and plane degree eleven. Its first length must be two. The only symmetric count left is four, since $s=3$ has odd $R+T-2R-s$ under the [axis interchange](scalar-axis.md#keep-the-horizontal-difference-field), also for an exterior nonlinear slot.

The [remaining normal tensor](normal-eighteen.md) is nonzero in normal cohomology. It has a global lift, including the nilpotent spectral locus, with $[b^{11}cx^8y]I^3=1934917632$ in the gluing test. In the [planar filtration](plane-witt.md) the degree-eleven group is detected by at most four inputs of $q$-degree at least two. The [alternating calculation](plane-witt-blocks.md) bounds its dimension by $61+481=542$. The [quadratic transverse argument](plane-witt-mark.md) excludes the single-position components of positive Witt degree after translation, reducing the bound to $(61-43)+(481-438)=61$. The [two-position map](plane-witt-pair.md) includes exchange at a singleton and reduces the bound to $(18-9)+(43-22)=30$. The [incoming transverse differential](plane-witt-incoming.md) has ranks three and twenty-one. This leaves at most six dimensions, all at one position with six tails. The [marked map on four or more tails](plane-witt-six/) gives
$$
    (18-1)+24-38=3 .
$$
The three incoming classes exhaust this bound. Thus the degree-eleven plane cohomology is zero in weight sixty. This kills the product with the normal tensor even where that tensor itself survives.

These assertions hold on the whole nonresonant open. As in [the descent through seventeen](generic-seventeen.md#degree-and-descent), on the normalized ordered cover the plane and frame differentials are independent of the spectrum. Every tested coefficient is torsion-free there, and trace descends zero from the cover. The [finite cutoff](generic.md) is $5T+50=215$. The restriction at special spectra remains open.

Run `bash generic-eighteen.sh | cmp - generic-eighteen.log` and `python3 -IB scalar-axis.py | cmp - scalar-axis.log` here. Run `python3 -IB plane-witt-six/replay.py | cmp - plane-witt-six/replay.log` here for the last one-ghost coefficient. For the scalar rank run `python3 -IB planar-chains.py --eighteen | cmp - planar-eighteen.log` in the parent directory.
