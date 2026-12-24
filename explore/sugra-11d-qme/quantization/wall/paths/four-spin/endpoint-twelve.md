# The last pure differential at eight vectors

Work at determinant twelve with the [pure kernel](../twelve/)
$K$ and the [two-spinor kernel](../spin-eleven/) $K_S$ at
determinant eleven, the latter modulo $m-l\ge7$. Let $d=d_g+d_X$
be the sum of gauge and transport variations on pure skew
coefficients. As in the [preceding endpoint](../spin-ten/endpoint.md)
let $B$ be the hexagon taking a spinor pair to a pure coefficient
with five additional skew inputs and no additional vector.

Suppose $R$ is a degree-twenty-nine cochain of $K$ through eight
vectors with $60+h$ derivatives at vector count $h$. Assume
$$
           (dR)_{h<8}=0,\qquad(dR)_8=B(U)
$$
for a gauge cocycle $U$ in $K_S$ with eight vectors, seventeen
skew inputs and $63$ derivatives. Then $R$ can be corrected in
$K$ at seven and eight vectors to be closed through eight.
The correction at seven has zero projection to eleven metric
factors.

## The transport image

The gauge degrees have not changed. Use the same point image
$$
                  I=\operatorname{im}
    \left(B:H^{17}(K_S)\longrightarrow H^{22}(K)\right).
$$
The [half-density calculation](../spin-ten/endpoint.md#the-image-at-a-point)
shows that this image is a transport submodule, free over
translations. Its inclusion stays injective after integrating with
arbitrary vector slots. By the [generator calculation](../spin-ten/endpoint.md#translation-generators-of-the-image)
there are three upper bounds on the types modulo translations.
Write $w$ for the spatial type before a possible remaining
symmetric momentum strip. Use exponent $N=11$ on two-spinor
types because $B$ supplies one determinant, and $N=12$ on the
pure two-form term. On a final type $v$ the required vector
weight is $(N-v_5,\ldots,N-v_1)$.

* The free high grades at seventeen letters have one full column
  and four triple columns, then one strip. Thus $\lambda_1\le10$
  and $\lambda_4\ge6$ by interlacing.
* The single two-form case starts with a pure degree-twenty
  generator. Its width before the strip, including the potential
  box, is at most six and its fifth row at least three. Hence
  $\lambda_1\le9$ and $\lambda_4\ge6$.
* The first family without a strip gives the same $3+104$
  [types](endpoint-twelve.log) as at the preceding endpoint.
  All have $w_1\le7$, $w_3\le6$. For $w_5=0$ the four types
  all have $w_1\le6$. They give $\lambda_1\le11$ and
  $\lambda_5\ge5$. Otherwise $\lambda_1\le10$,
  $\lambda_3\ge5$ and $\lambda_5\ge4$.

The first two cases are excluded by the
[eight-vector calculation](../spin-ten/upper/#seven-vectors)
and the $w_5=0$ case by its [extension](../twelve/transport.md#six-through-eight-vectors).
In the remaining case mark twice. At six vectors one needs a
weight $\nu$ with $\nu_1\le12$, $\nu_1\ge5$ and $\nu_3\ge4$.
The [marked test at six](eight-four.md#a-marked-vector-test)
leaves only weights with first row four. Positive linear
cohomology leaves at most five strict arguments, excluded
by the same lower lists. These tests apply to every subquotient
of the indicated linear types. Filtering by translation
generator degree proves the vanishing of transport cohomology
on $I$ at degree eight.

## Correction

Extend $R$ by zero above eight. Then
$d_X B(U)=-d_g(dR)_9$. The integrated inclusion at nine makes
$[B(U)]$ transport closed in $I$. Lift a transport primitive at
seven to $B(Y)$ for a gauge cocycle $Y$ in $K_S$. Thus
$B(U)-d_X B(Y)=d_g Z$ at eight for a cochain $Z$ of $K$.
The corrected cochain is $R-B(Y)-Z$.

The earlier [projection argument](../spin-ten/endpoint.md#the-five-vector-projection)
uses only gauge degrees seventeen and eighteen with vector
arguments as spectators. In degree eighteen the discarded
classes have $2a+m+l\le13$, where $a$ counts old closed
cycles. At seventeen the singleton reduction leaves
$2a+m+l\le15$. Eleven metric factors would require at least
seventeen, so the projected contact is a gauge boundary
from twenty-one skew letters, and hence zero. This proves
the assertion at seven. The [pure comparison](../twelve/)
now applies through seven without any eighth-vector primitive
in the spinor kernel.

Run `python3 -IB endpoint-twelve.py | cmp - endpoint-twelve.log` here.
