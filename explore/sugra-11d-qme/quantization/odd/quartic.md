# The term with four field strengths

After removing the first two components of the [power-seven interaction](through-seven.md#the-physical-equations), its next term $A'_4$ has six vector slots, four closed two-forms and determinant order five. The equation $QA'=0$ gives
$$
                 d_0 A'_4=0,\qquad d_2 A'_4=-d_0 A'_6 .
$$
The [transport calculation](quartic/) gives $A'_4=d_0Z_4$. Apply the same flow with $Z_4$, changing $A'_6$ by $-d_2Z_4$. It preserves the physical primitive through five field strengths, since the first possible bracket with $Z_4$ has count $4+4-1=7$.

## Strict vector orders

The [translation comparison](../wall/branch.md#translation-comparison-at-fixed-count) gives ordinary vector degree eleven at principal weight twenty. In its relative version use the bound $5(5+h)>5+5h$ for $h$ strict vector slots. The positive degrees of the cohomology of $\mathfrak{sl}_5$ start at three. In the filtration by slots outside the linear fields, every contribution with positive linear degree therefore has relative vector degree at most eight. The [fixed-count vanishing](../wall/extension.md) applies since $w=4$, $P=20$ and $p=4$. The zero linear-degree row surjects onto absolute cohomology. Thus one may take all six vector orders at least two by a positive $d_0$ primitive.

Let $e$ be the sum of the vector Taylor orders minus one per slot, and $u$ the sum of the Taylor orders on the four field strengths. Counting the eight covector labels on these forms gives
$$
                        e+8+u=25,\qquad e=17-u.
$$
Filter by increasing $u$. A total derivative on the four forms is equivalent after integration by parts to derivatives on the vectors, decreasing $u$ by one. The leading space is the tensor of strict vector symbols with four-form coefficients modulo total translations on the forms alone. Indeed the [translation Koszul complex](../wall/current.md#integration-and-gradient-shifts) on four closed two-form modules has no positive homology, since the sum of the syzygy orders is eight in dimension five. The symmetric projection is exact. Applying this comparison first in the filtered translation resolution gives the stated leading space.

The differential at unchanged $u$ is the strict vector bracket. Transport of the forms by a strict vector consumes at least one Taylor derivative from the forms. Write $K_h$ for the kernel of the alternating bracket map on the exterior power of $h$ divergence-free quadratic fields. At $e=h$ the bracket cohomology is the dual of $K_h$ paired with the form coefficients. To restrict a cycle to $K_h$ requires only the evaluation on $h$ quadratic arguments. A value zero there factors through the alternating bracket and can be subtracted by a primitive with a single cubic argument.

## Dimensions before transport

Let $E$ denote the spatial derivative representation, $H_j=\operatorname{Sym}^j E$ and $H_1^*$ its linear dual at $j=1$. A vector of excess $a\ge1$ contributes the character $H_{a+1} H_1^*-H_a$. A two-form at order $j\ge0$ contributes $H_{j+1} H_1-H_{j+2}$. Take the fourth symmetric power of the graded sum of form characters, then multiply the series by
$$
                    \sum_{\substack{0\le i\le5\\\text{exterior degrees}}}
                    (-1)^i t^i \Lambda^i E
$$
to impose total translations, with $t$ counting form derivatives in this series. Take exterior powers of the graded vector sum.

For vector highest weight $\lambda$ the complementary form type is $(5-\lambda_5,\ldots,5-\lambda_1)$. Thus $\lambda_1\le5$ and the negative part has size at most the number of vector slots. The [character calculation](quartic.py) pairs the two multiplicities and independently tests their product against the determinant. The order-nineteen Weyl grid is exact. After the shift $(4,3,2,1,0)$ the least possible vector exponent is $-7$ and the greatest target exponent is nine. For the form test the least exponent is zero and the greatest target exponent is sixteen. In either case no coordinate can differ by a negative multiple of nineteen, and the exponent sums agree.

| $e$ | Two vectors | Three | Four | Five | Six | Seven |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 1 | 0 | 0 | 0 | 0 |
| 4 | 3 | 52 | 179 | 0 | 0 | 0 |
| 5 | 12 | 341 | 2221 | 3558 | 0 | 0 |
| 6 | 27 | 1129 | 11527 | 37270 | 34706 | 0 |
| 7 | 22 | 2203 | 35310 | 183339 | 353379 | 216342 |

There are no one-vector entries here. Use the [strict bracket through four slots](../wall/paths/four-spin/passive.md) and its [fifth-degree calculation](../wall/paths/four-spin/fifth.md). Their indexing at determinant nine reads the same $\lambda$ by complementing their coefficient in width nine. At excess six the fifth-degree cohomology contributes one after pairing with the four forms. Thus the quadratic tests at five and six vectors have dimensions
$$
 \begin{aligned}
 3558-2221+341-12&=1666,\\
 34706-37270+11527-1129+27+1&=7862 .
 \end{aligned}
$$
At excess seven the fifth-degree contribution is zero. Taking the signed difference of the seventh and sixth bracket cohomologies in each type separately gives a positive part of 13291 and a negative part of 118 after pairing. These are lower bounds on the respective dimensions.

For $A'_4$ the leading class on $K_6$ must vanish after the alternating quadratic action on $K_7$, modulo the same action on $K_5$ for changes of representative. The [action](quartic/transport.md) is induced by lifting the symbol to an integrated expression and taking the next filtration component of $d_0$. It is independent of the lift modulo the strict bracket. In particular the 7862 coordinates are measured **before** this action and before higher transport conditions.

~~~sh
python3 -IB quartic.py | cmp - quartic.log
~~~
