# The high frame components at eighth order

In the [global frame map](mixed-frame-image.md#the-order-of-restriction) on
$H^{25}_{f=0}(E(5|10))_{65}$, with $f=F_0$, **all coefficients containing either pair of frame generators of degrees $(5,9)$ or $(7,9)$ vanish**. Thus the tests of the global image on the map-rank-four open are complete in frame degrees fourteen, sixteen and twenty-one. No eighth-order solution is assumed.

First use the [ordinary calculation through degree eleven](origin/toric.md#lower-global-groups-at-weight-fifty-five) with $T=13$ in place of eleven. For $w$ form slots the determinant exponent before removing translations is $(13+w)/2$. At most four positive slots cannot supply this pole. With at least five slots the translation differential leaves five translations, and the five-slot test after conservation fails the same pole bound with exponent $(15+w)/2$. At six slots use the [signed seven-wave test](frame-insertion.md#four-and-six-inputs) for $T=13$. The ranks for $w=1,3,5$ are $29,116,39$, exhausting the possible tensors. This proves relative and hence absolute ordinary vanishing through degree eleven.

For frame degree $h$ the exact sequence reads
$$
 H^{24-h}_{f\ne0}(E)_{65}\longrightarrow H^{25-h}_{f=0}(E)_{65}
                 \longrightarrow H^{25-h}(E)_{65},
 \qquad E=E(5|10).
$$
By the [planar frame theorem](origin/frame.md) the first term uses relative planar weight $26$, with planar degree $37-h-a$ for group degree $a=0,7,9,16$. The lists are
$$
\begin{array}{c|c|rrrr}
h &25-h& a=0&7&9&16\\ \hline
14&11&23&16&14&7\\
16&9&21&14&12&5
\end{array}
$$
The [planar calculation](../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) already gives zero in degrees at least thirteen. In the other three degrees the [same chain evaluator](../further-twist/coherence/translations/ranks.cpp) gives the following lower bounds at the prime $251$.

| Degree | Dimension | Outgoing rank | Incoming rank |
|---:|---:|---:|---:|
| 5 | 2414 | 313 | 2101 |
| 7 | 24132 | 7460 | 16672 |
| 12 | 7259 | 5888 | 1371 |

The dimensions come independently from the exterior characters. Every nonzero modular minor lifts by the [invariant functional construction](../further-twist/coherence/translations/area.md#rank-certificates). Since the two consecutive boundaries compose to zero, the rank sums prove exactness over the rationals. Both outer terms vanish in each row of the sequence. This proves
$$
                H^{11}_{f=0}(E)_{65}=H^9_{f=0}(E)_{65}=0 .
$$

Finally the ambient action composes by group multiplication. As in [the product argument](origin/doubles.md#removing-the-larger-frame-degrees), the coefficient of any exterior monomial is the composition of the operations for its factors, up to ordering sign. In particular the coefficient of the product of degrees $5,7,9$ is zero already by taking the pair $5,9$ first. This avoids assuming any additional vanishing in degree nine of the **planar** complex.

The [frame congruence](mixed-low.md) leaves only degree fourteen for exterior counts four and eight. At counts two and six it removes degree sixteen, leaving zero and twelve. At count five it removes degree twenty-one, leaving five and nine.

Run `python3 -IB eight-frame.py | cmp - eight-frame.log` for the [rank sums and puncture lists](eight-frame.log). The ordinary six-slot comparison is included in [the insertion replay](frame-insertion.log).
