# Sharp period span at every positive order on four original graphs

In the same [bulk3 source and sign convention](README.md), the following
bare coefficients multiply $\det(\lambda_8,\lambda_9,\lambda_{10})^5$.
The index is zero-based. Each linked receipt contains the original
edge list, the sparse determinant tree, two exact density checks, the
terminal slot map, all boundary and simple-pole sums and an exact sign
certificate in the unit frame.

| Index | Centers | Original terms | Terminal scalar terms | Plane terms | Bare sign |
|---|---|---:|---:|---:|---|
| [236](bare_236.json) | 0 | 3,262 | 4,858 | 8,819 | $+$ |
| [286](bare_286.json) | 0, 4 | 1,200 | 1,278 | 15,671 | $-$ |
| [288](bare_288.json) | 0, 5 | 2,497 | 2,087 | 13,186 | $+$ |
| [307](direct_307.json) | 0, 6 | 3,933 | 3,328 | 9,967 | $-$ |

For 236 the scalar terminal is V7_3. It is V7_2 after duality for
the other three graphs. The [integration code](direct.py) uses level
eight for every bare coefficient. The order of operations, inclusion
of the position factors and sign certificates are as in the
[full calculation of 307](direct_307.md).

$$
\begin{aligned}
 K_{236}
 &=\frac{20695689244169}{217275125760000}
  -\frac{749512808909}{905313024000}\zeta(3)
  -\frac{27895303537}{37721376000}\zeta(5)\\
 &\qquad+\frac{1739}{23814000}\zeta(3)^2
  +\frac{392717}{237600}\zeta(7),\\
 K_{286}
 &=-\frac{3221587421089}{1466607098880000}
  -\frac{11896387}{2204496000}\zeta(3)
  +\frac{1079647}{336798000}\zeta(5)
  +\frac{221}{41580}\zeta(7),\\
 K_{288}
 &=-\frac{33277992186869}{195547613184000}
  +\frac{20083660851059}{13579695360000}\zeta(3)
  +\frac{16624970977}{12573792000}\zeta(5)\\
 &\qquad-\frac{109}{523908000}\zeta(3)^2
  -\frac{935813}{316800}\zeta(7).
\end{aligned}
$$

Here $K_i$ is the bare value in the unit frame. For 307 the
[displayed answer](direct_307.md) has zero coefficient at weight seven.

## Ordered current words

Fix the unit source frame. For any **fixed positive length** and **any
fixed ordered list of holomorphic directions**, the rational span of
positive current words, varying their original edges and choosing among
these four graphs, is exactly
$$
 \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
 +\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7).
$$
The same equality holds for the union of all 180 angular routes. This
concerns the span of values and requires no arithmetic independence.

The upper inclusion is the [angular theorem](README.md). For the reverse
inclusion take the four bare rows in table order and as fifth row the
first-current coefficient on edge $0\to2$ of graph 307. Take the
columns in the displayed order. In direction $a=0,1,2$, respectively,
the [exact determinants](direct_rank.json) are
$$
 (1,1,2)\,
 \frac{706166458271248690868877346547}
 {18514572123101448867256621023495192576000000000000000}.
$$
Therefore each displayed generator is a rational linear combination of
these five values for any choice of the direction. To realize the rows
at the prescribed length, use Kirchhoff conservation at vertex $8+a$.
The signed sum of its two incident currents in direction $a$ equals
one, taking outgoing currents positively. Multiply the bare integrand
by this identity at every position. For the fifth row use the fixed
edge in the first position and the same identity at every later position.
Expanding these products realizes the five rows by words with the
required list of directions. The [replay](direct_rank.py) supplies every
signed pair of incident edges, checks the corresponding coefficient
identities for 307 and computes all three determinants by permutations.

## Reproduction

With NetworkX and python-flint run the following from this directory.

~~~sh
for i in 236 286 288
do
    SV_WMAX=9 python -B direct.py "$i" --bare | cmp - "bare_$i.json"
done
SV_WMAX=9 python -B direct.py 307 | cmp - direct_307.json
python -B direct_rank.py | cmp - direct_rank.json
~~~
