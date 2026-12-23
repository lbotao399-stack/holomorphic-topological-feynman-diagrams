# Relative vanishing before passage to the mixed orbit

Keep support at $F_0=0$ and let $O$ be the [open of transverse ranks three and four](regular/puncture.md). Write $\mathcal R$ for the $\mathfrak{sl}_5$-basic complex. At the two weights of the [fifth insertion](mixed-relative.md),
$$
                    H^{T+6}(O,\mathcal R)_{5T}=0,\qquad T=7,9 .
                                                        \tag{1}
$$
Here the support is implicit in the complex. Thus a closed relative **pair** in degrees $13,15$ with differential $Q+\epsilon V_J$ modulo $\epsilon^2$ has a relative pair primitive on $O$, by the two-step filtration.

## The regular term

Use the two triangles in the [three-square calculation](regular/puncture.md#a-common-frame-for-the-triangle) in the relative setting, retaining both first-jet parameters in the lower middle. The comparison with support on transverse rank three is an isomorphism by the [relative slice](cone.md#descending-from-the-regular-frame). We first show vanishing in the lower middle term.

After removing the supported pairs keep the [radial levels](regular/radial.md#the-supported-curvature) $v_m$, of degree $-3-4m$, and omit the group generators. For exterior count $n$ and degree $T+6$ the [scalar weights](regular/pairs.md#weight-bounds-and-filtrations) are
$$
        h=3-4m,\qquad n=0\bmod 4,\qquad
        M=(2T-2+n)/4-m .
$$
The normalized words contain a translation, so $n>0$. Their nontranslation exterior letters have total cost $\sum(i+2j)\le T+n+2M-1$. For $n=16$ the fourteen cheapest distinct nontranslation letters cost $1+4\cdot2+4\cdot3+5\cdot4=41$, exceeding the upper bound $40$. Every further letter costs at least four against growth $3/2$ in the bound. The total first index is $(3n-2)/2-b-2m$, with $b$ the number of letters of species $D$. Either $b\ge1$ or the mandatory $l$ contributes first index one. This excludes $M<0$ at $n=4,8$. At $n=12$ and $M<0$ the upper cost bound is at most 18 whereas ten letters cost at least 25. Thus the [script](mixed-levels.sh) covers all levels. The adjacent spaces have the same $M$ and the [signed count and pole bounds](regular/ranks.md#finite-ranges) put them inside $-20\le L\le20$ and pole at most 40.

The [two consecutive ranks](mixed-levels.log), computed modulo $251$ with the [signed-length transfer](regular/seventh-transfer.md), exhaust every nonzero middle dimension. For the largest block
$$
                  T=9,\quad n=8,\quad m=0,\qquad
                  877045+494401=1371446.
$$
These lower bounds give exactness over the rationals by composition. At each radial level the leading scalar differential increases exterior count by one. Remove leading components using the full differential of their primitives in increasing count at each level, starting at the largest level. Curvature terms with positive powers of the quadratic invariant lower the level. This proves vanishing in the lower middle term.

## Restriction between the two punctured terms

On the nondegenerate orbit use the connected rotation group $SO_4$ first. Write $H$ for the first-jet stabilizer, whose other component [exchanges the two Hodge factors](../hessian.md#the-two-local-complexes). In the lower punctured frame, remove the torus by the fourth-root cover and the affine parameter by its de Rham contraction as in [the relative frame comparison](cone.md#descending-from-the-regular-frame). The connected group is then $SO_3$ fixing the fourth axis. The restriction on the punctured terms is passage from $SO_4$-basic cochains to $SO_3$-basic cochains followed by the deck condition. Indeed at constant root and zero affine parameter the two fixed jets and normal complements agree up to the formal change of normal coordinates. The remaining linear frame change has just these two stabilizers. The deck generator acts on the four primed horizontal coordinates by $(-\mathrm i,-\mathrm i,-\mathrm i,\mathrm i)$ and negates the vertical coordinate. Its square lies in $SO_4$ and it represents the other component of $H$.

We claim injectivity on cohomology in degree $d=T+6$. The comparison of the two connected basic complexes has only two rows, in fibre degrees zero and three. To see this directly, split off the six rotation connection letters in the common fixed jets, keeping the horizontal terms, including the Laurent coefficients. Before imposing $SO_3$ basicness, the three directions of $SO_4/SO_3$ complement the three rotations of the first axes. Filter by degree outside these three complementary letters. The preserving differential is the relative Lie algebra differential for $(\mathfrak{so}_4,\mathfrak{so}_3)$ with horizontal coefficients. Curvature substitutions strictly raise outside degree. Its cohomology is the $SO_4$-invariant horizontal coefficients times the de Rham cohomology of the real compact quotient $SO(4)/SO(3)=S^3$. Indeed the relative cochains identify with invariant forms there with values in the constant representation, by transporting the value at the base point. Averaging is exact and the connected group acts trivially on the scalar cohomology. Apply this on each finite representation and pass to the union. The next differential is the $SO_4$-basic differential on coefficients. The width in complementary letters is three. The degree-three fibre line changes sign under the deck generator since it negates the three mixed rotation directions.

Consequently the only possible kernel in degree $d$ after the deck condition comes from the **opposite** component character in connected basic cohomology of degree $d-4=T+2$. In the [Hodge calculation](../hessian.md#the-first-differential) before taking the disconnected invariants, the Pfaffian differential removes the missing vertical translation. Its kernel at horizontal polynomial degree $b=2m$ is the reflection-even radial polynomial $H_m$. With $v$ the number of distinct positive vertical powers, the remaining entries have
$$
               3v=(T+2)-T-5+2b=-3+4m .
$$
Thus $v$ is odd and the remaining character is $(-1)^{T+v}=1$. There is no opposite-character entry even before the later differentials. This proves injectivity. In particular it would be insufficient to discard the upper punctured term by degree alone.

Finally the lower punctured group in degree $T+5$ vanishes. The [count on this frame](cone.md#descending-from-the-regular-frame) uses distinct nonnegative vertical powers summing to $T$, with count $n$ and degree $T+5+3n-4m$. Hence $n$ is divisible by four. The deck character of every such word is $(-1)^{T+n}=-1$, since the remaining three curvature coordinates and the paired residues are invariant.

## The two triangles

A relative class of degree $T+6$ on $O$ maps to zero in the regular term. Its upper punctured restriction is therefore zero by injectivity. Lift it to support at transverse rank three. The resulting class in the lower left term comes from degree $T+5$ of the lower punctured term, which vanishes. The left comparison is an isomorphism, proving (1).

Run `bash mixed-levels.sh | cmp - mixed-levels.log` from this directory.
