# Ninth order and the plane class of weight twenty-two

At $k=9$, $T=15$, consider $H^{27}_{f=0}(E(5|10))_{75}$. **Its global image on the invertible three-space pencils vanishes away from the two spectra**
$$
                              (1,1,-2),\qquad (2,1,-3)
$$
up to scale and permutation. On the entire open the global image has dimension at most two. The tests use the [same integral normal cycles](two-cycles.md) as at order seven, with the physical plane class of weight twenty-two in place of the Metoki class of weight fourteen. This result does not assume that lower quantum corrections have been chosen through order eight.

## Elimination

Use the [uniform restriction on the charts](eight-pencil.md#the-normal-projection-at-arbitrary-weight). For positive normal index $R$ only $1\le R\le7$ needs testing. Index zero is excluded by the [low planar theorem](planar-low.md). Keep frame degree $a$, planar degree $n$ and number $h$ of exterior nonlinear normal fields before applying $H$. Then
$$
                  n=6+2R-a-h,\qquad w_{\rm plane}=2(15-R).
$$
At $R=1$ the weight is twenty-eight and $n\le8$. At $R=2$ the weight is twenty-six and $n\le10$. Both ranges vanish by the [integrated planar ranks](../planar-chains.md), also after including scalar linear degree three. At $R=3,5,6,7$ the weights are $24,20,18,16$, with zero [relative](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) and [absolute](toric.log) groups.

At $R=4$ the [weight-twenty-two calculation](../../further-twist/coherence/translations/area.md) leaves relative degree nine only. A possible absolute degree-twelve class is detected from degree nine by [varying the planar frame](toric.md#two-consequences-of-the-moving-frame). Thus $a+h=5$. The positive-index test needs $h+1$ distinct exterior modes of total normal weight eight, so $h=5$ is impossible. The only possibilities are $(h,a)=(0,5),(2,3)$.

For $h=0$, apply the [companion selection rule](companion.md#resonant-spectra) after taking the ambient degree-five frame coefficient. This use with a lower ambient degree leaves the total degree in the normal forms unchanged by the two weight equations. At smaller indices the same projection is already zero by the planar ranks. A first nonzero term at $R=4$ of nonlinear length $m$ has cleared degree $10-2m$. If a normal slot has index at least two, the degree must be at least twelve. If all indices are one, $m=4$ and the required minimum is six. Neither is possible, so the fixed-form family vanishes. On a spectral chart the $h=0$ cohomology embeds in the free degree-zero normal module. Its generic vanishing therefore extends across the exceptional point as well.

For $h=2$ the three required distinct indices on diagonal modes would add to at least six. This excludes the entire generic open. The normal calculation at special points is exactly the weight-eight, degree-three test of [the distinct resonances](resonances.md#torsion-and-the-special-ranks) and [the collision](doubles.md#the-remaining-ranks). The outgoing maps from degree two have full generic ranks $4,1,0$ for $N=4,5,6$ and larger $N$ have no charged pair of the required weight. The other two maps have one nonunit elementary divisor of exponent one, at $N=2,3$ respectively.

Apply [the ordered gluing](resonances.md#gluing-on-the-ordered-curve) and [the double-root descent](doubles.md#descent-across-the-double-root) now in preceding degree twenty-six. The conditions checked at [eighth order](eight-pencil.md#the-remaining-indices-at-t13) are unchanged. The index-zero planar bound is five, positive indices are bounded by sixteen, and the finite modules and leading changes of diagonal direction have the same interpolation properties. Thus the calculation gives the asserted vanishing on the open and the bound on the full image, with the formal and nonsemisimple directions retained.

## The two tests

Choose a generator $\beta$ of $H^9(\mathfrak{ham}_2,\mathfrak{sl}_2)_{22}$. By [the translation area map](../../further-twist/coherence/translations/area.md) it admits a representative containing both planar translations. Use this $\beta$ with the two normal cocycles $\gamma_N$ and chains $C_N$ of [the order-seven computation](two-cycles.md#the-normal-chains). After the shift residue the classes on the open are represented on their respective charts by
$$
                       \eta_3\,\beta\,\frac{\gamma_N}{b}.
$$
Here $b$ is the plane constant and $D\eta_3=p_2+b^2c_2(M)$. The product $p_2\beta$ vanishes by repeated translations. The block weight and excess are
$$
                     24+3\cdot22=90,\qquad
                -6+1+21-3+(44-9)=48 .
$$
These are precisely $6T$ and $4T-12$. The same [specialization and finite descent](two-cycles.md#passage-to-the-supported-jet-complex) give two independent classes on the open. For a global class use the two substitutions and normal pairings in the [direct evaluation](two-cycles.md#direct-evaluation-on-a-global-class), projecting onto degree nine at planar weight twenty-two. The respective local generators give absolute pairings $8\cdot28=224$ and $8\cdot7=56$. Those values establish nonzero open classes. Whether any prescribed global residual hits the two lines remains to be checked.

Run `python3 -IB nine-pencil.py | cmp - nine-pencil.log` for the [index and special-rank checks](nine-pencil.log).
