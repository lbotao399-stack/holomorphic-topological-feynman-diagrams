# Tenth order on the invertible three-space pencils

At $T=17$ the image of $H^{29}_{f=0}(E(5|10))_{85}$ on the invertible three-space pencils has **dimension at most five**. It is zero outside the following spectra up to scale and permutation:
$$
                   (1,1,-2),\qquad (2,1,-3),\qquad (3,1,-4).
$$
All five tests use the degree-seven frame primitive and the planar class of degree nine and weight twenty-two. At the middle spectrum one needs the first derivative in the spectral parameter as well as the value. The corresponding five local classes exist independently on the full open. Whether any global obstruction hits them is a separate question.

## Local indices

Use the [uniform upper bound](eight-pencil.md#the-normal-projection-at-arbitrary-weight). The positive normal indices are $1\le R\le8$ and index zero vanishes. With ambient frame degree $a$ and exterior normal degree $h$ before contraction, the planar weight and degree are
$$
                      2(17-R),\qquad n=6+2R-a-h .
$$
At $R=1$ the [planar ranks](../planar-chains.md) at weight thirty-two vanish through degree eight. At $R=2$ weight thirty vanishes through degree eight, so allow arbitrary groups in degrees nine and ten. At $R=3$ the weight-twenty-eight relative groups leave only degree eleven, of dimension one. Its possible absolute partner in degree fourteen is out of range. At $R=4,5,7,8$ the weights $26,24,20,18$ give zero by those ranks and [the lower planar calculations](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation).

At $R=6$ the planar weight is twenty-two. The relative group occurs only in degree nine and has dimension one. Any absolute degree-twelve term is detected from degree nine by [the planar frame map](toric.md#two-consequences-of-the-moving-frame), since the relative groups in degrees twelve and five vanish. At $R=2$ the same relative-to-absolute comparison through degree ten requires only the vanishing through degree eight.

The [enumeration](ten-pencil.log) uses $a$ a subset sum of $3,5,7,9$ and the cost of $h+1$ distinct positive normal labels in the detecting complex $\ker H$. In the chart of spectrum $(N-l,l,-N)$ the cost of the label $(i,j)$ is $i+j-2$ with $i-j$ divisible by $N$ and $i+j\ge3$. A pair of opposite nonzero charges costs at least $2(N-2)$, so for $N>R+2$ only the diagonal labels occur. The full list to test is

| $R$ | $n$ | $h$ | $a$ | Generic exclusion |
|---:|---:|---:|---:|---|
| 2 | 9 | 1 | 0 | Two distinct indices cost at least three |
| 2 | 10 | 0 | 0 | Rank-two limit |
| 3 | 11 | 1 | 0 | Rank-two limit |
| 6 | 9 | 0 | 9 | Companion bound |
| 6 | 9 | 1 | 8 | Rank-two limit |
| 6 | 9 | 2 | 7 | Rank-two limit |
| 6 | 9 | 4 | 5 | Five distinct indices cost at least fifteen |

For the companion row, [the nonlinear bound](companion.md#resonant-spectra) requires $8-2m\ge12$ if any slot has index at least two, or $8-2m\ge6$ when $m=6$. The same fixed-form argument applies after taking the ambient frame coefficient, since the normal form degree is still $17-2R$. The [rank-two limits](vertical.md) exclude the other indicated rows at a first nonzero pair of index and nonlinear length. Taking the least such pair over the commuting restriction therefore proves generic vanishing. In exterior degree zero the normal cohomology embeds in the free cochains, so both $h=0$ vanishings already extend over the spectral charts.

## The torsion calculation

Use [the ordered resonant chart](resonances.md#torsion-and-the-special-ranks) for $N\ge3$ and [the full two-by-two block](doubles.md#equivariant-coefficients-at-the-collision) for $N=2$. In the latter the special fibre of equivariant coefficients is evaluated at a **nonzero nilpotent**. Keep all normal jets in these comparisons with cutoff $5T+50$. Test the differential of $\ker H$ from exterior degree $h$ to $h+1$. Generic ranks follow from comparing with the diagonal words. In the following entries the lower bound at the special point, modulo $1009$, equals that generic rank. A dash means no calculation in this table.

| $(R,h)$ | $N=2$ | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $(2,1)$ | 2 | 4 | 1 | — | — | — | — |
| $(3,1)$ | 8 | 13 | 3 | 1 | — | — | — |
| $(6,1)$ | 202 | 216 | 43 | 15 | 7 | 3 | 1 |
| $(6,4)$ | 6 | 10 | 0 | 0 | 0 | 0 | 0 |
| $(6,2)$ | — | — | — | 11 | 4 | 1 | 0 |

For $N=2,h=1$ these are the stacked ranks on highest vectors. The full expected dimensions of the highest spaces hold modulo the prime. At $N=2,h=4$ the bracket lower bound on charge zero suffices by complete reducibility and the triangularity of the nilpotent term. Thus in all indicated entries the image is a direct summand locally. The cohomology has no torsion, excluding any class vanishing generically.

Only $R=6,h=2$ at $N=2,3,4$ remain. Use the local parameter $v$ in [the first-order calculation](doubles.md#the-remaining-ranks), the quadratic invariant of the two-by-two traceless block for $N=2$, or the coefficient of $\operatorname{diag}(1,0,-1)$ in the ordered resonance frame for $N=3,4$. In the latter two cases take the negative eigenvalue second. Up to the common scalar unit the differential is $A+vB$. For a quotient by $v^p$ the block columns place $A$ at power $j$ and $B$ at power $j+1$, omitting the latter at $j=p-1$. At the double root stack the action of $Z(v)$ above the differential and subtract its rank $4070p$ from the total. Here all charges are included in the $4530$ columns before the powers of $v$ are added. The grade equal to charge plus length plus twice the power of $v$ increases by one in both stacked maps. This permits separate elimination in each grade.

The [exact rational ranks](ten-pencil.py) on the invariant modules are

| $N$ | Generic rank | Modulo $v$ | Modulo $v^2$ | Modulo $v^3$ | Positive exponents |
|---:|---:|---:|---:|---:|---|
| 2 | 250 | 248 | 498 | | $1,1$ |
| 3 | 301 | 300 | 600 | 901 | $2$ |
| 4 | 39 | 38 | 77 | | $1$ |

Indeed if the nonunit nonzero elementary divisors have exponents $e_i$, the loss at power $p$ from $p$ times the generic rank is $\sum_i\min(p,e_i)$. The successive losses are $(2,2),(1,2,2),(1,1)$. Since the next image lies in a free module, the cokernel torsion is exactly the cohomology torsion. At $N=3$ the module of length two would lose a dimension if one tested just the special fibre.

Apply the [ordered interpolation](resonances.md#gluing-on-the-ordered-curve) and [descent at the collision](doubles.md#descent-across-the-double-root) in preceding degree twenty-eight. The index-zero plane degree is at most five. The earlier-degree positive-index groups on the generic overlap again have finite filtrations by $(R,m)$ with $R\le18$ and changes by units on each quotient. Localization of the finite chart modules and interpolation of simultaneous finite jets therefore give the same surjective difference maps in that degree. In degree twenty-nine the restrictions to the spectral charts detect the full image. At each of $N=2,3,4$ there is just one unordered spectrum up to scale, with the finite choices acting transitively above it. The normal torsion lengths $2,2,1$, each multiplied by a single planar class and a single degree-seven primitive, give the asserted upper bound.

## Independent classes on the open

For each local cyclic summand take a torsion cocycle $\gamma$ in exterior degree three of $\ker H$. It can be represented on the corresponding chart by localization of the finite modules, shrinking away from the chosen point as needed. At $N=3$ take also $v\gamma$. Let $\beta$ represent the [weight-twenty-two planar class](../../further-twist/coherence/translations/area.md) and let $b$ be the plane constant. The degree-seven transgression of the fourth Chern polynomial on the two blocks has differential $b^2c_2(M)p_2$, with $p_2$ the planar second Chern polynomial, by the [equivariant block curvature](generic.md#index-zero). Thus after the shift residue the expression
$$
                         \eta_7\,\beta\,\frac{\gamma}{b}
$$
is closed in the negative Laurent row. The differential on $\gamma$ is $b\delta\gamma$ since its ordinary differential vanishes. The block scaling weight and excess are
$$
             36+3\cdot22=102,\qquad
             -6+1+(36-3)-7+(44-9)=56.
$$
These give weight $85$ and degree $29$. Forgetting the $b$ support and reducing modulo $b$ gives $\eta_7\beta\,\delta\gamma$ up to the common connecting sign. Taking the pure frame primitive and applying $H$ recovers $12\beta\gamma$ since $H\gamma=0$ and $[H,\delta]=12$. This detects all five independent normal classes, including $v\gamma$ at $N=3$.

Each class vanishes on the generic overlap and therefore extends with zero restriction on the complementary charts. The [finite descent argument](two-cycles.md#passage-to-the-supported-jet-complex) applies: distinct orders of the simple eigenvalues and distinct cube-root choices move to distinct points, and the repeated-root interchange is already included in block invariance. Taking all translates and descending preserves independence. These five classes live on the invertible open. The argument gives no extension across singular pencils.

Run `python3 -IB ten-pencil.py | cmp - ten-pencil.log` here for the enumeration, the special ranks and the rational local-parameter calculations.
