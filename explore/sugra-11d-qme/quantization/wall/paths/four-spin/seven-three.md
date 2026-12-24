# Seven vector arguments and three exterior triples

For the strict Lie algebra $\mathfrak n$ of positive nonlinear
divergence-free jets in five dimensions, write $\lambda$ for
a signed highest weight. The following test supplements the
[marked-vector calculation](../spin-ten/upper/#marking-a-vector):
$$
 H^7(\mathfrak n)_\lambda=0
 \qquad
     \big(\lambda_1\le9,\ \lambda_2\ge6,\ \lambda_3=4\big).
$$
The first three entries use at least sixteen positive boxes.
Thus the quadratic row is absent, since it has at most fourteen
such boxes. On the [absolute point complex](source-types.md#which-types-are-needed)
positive linear degrees leave at most four strict arguments
and no higher-excess contribution at this width. The same
vanishing therefore holds there. This gives the additional
test needed for the [three triples at seven](six-free.md#removing-the-three-paths-from-the-two-spinor-coefficient).

## One more six-vector range

Use the Euler derivation to mark a vector as in the cited calculation.
Let $K_j^*$ be the quadratic row of strict cohomology and $L_m$ the
divergence-free fields of homogeneous degree $m$. For a strict
$j$-class of excess $e=|\lambda|>j$ the first marked test is
$$
 K_{j-2}^*\otimes L_{m+1}^*
   \longrightarrow K_{j-1}^*\otimes L_m^*
   \longrightarrow K_j^*\otimes L_{m-1}^*,
                    \qquad m=e-j+2 .
$$
An unmarked type $\nu$ must have
$\nu_i\ge\lambda_{i+1}$ for $i=1,\ldots,4$,
$\nu_1\le\lambda_1+1$ and $m\le\lambda_1+1-\nu_5$.
At seven the unmarked six-vector weight thus has
$6\le\nu_1\le10$ and $\nu_2\ge4$. At $\nu_2\ge5$ the
[higher-excess vanishing](../spin-ten/upper/#six-vectors)
already applies. It remains to prove
$$
 H^6(\mathfrak n)_\nu=0
 \quad(6\le\nu_1\le10,\ \nu_2=4,\ |\nu|>6).
$$

The [rational reconstruction and modular ranks](seven-three.py)
use the same [quadratic products](../../../odd/quartic/bracket.md)
and prime $1009$. In degree seven it suffices to retain the product
targets with first row at least six and second row at least four,
by interlacing. The order of the marked argument is enumerated
through $12-\nu_5$ for unmarked weight $\nu$, covering the bound in
both degrees. The displayed ranks sum over distinct highest types,
with the composition and both ranks tested on each individual type.

| Vector test | Weights | Incoming | Middle | Outgoing |
|---|---:|---:|---:|---:|
| Six, second row four | 652 | 6186 | 45548 | 39362 |
| Seven, third row four | 186 | 56 | 2706 | 2650 |

## Higher unmarked rows

In the six-vector test the remaining unmarked fifth cohomology
has first row between four and eleven. The
[degree-five list](fifth.log) and the
[higher-width bounds](../spin-ten/upper/#six-vectors)
leave only excesses $s=6,8,9$. Marking in degree five detects
each class on $K_4$ and one argument of order $s-3$, modulo the
incoming image from $K_3$. This uses vanishing above the
quadratic row in degree four. Multiplication by a quadratic
can be tested on $K_5$ and that same distinguished argument,
modulo the image from $K_4$. The quadratic vanishes on the
distinguished slot.

The replay lifts at $s=6$ from the cochain with one cubic using
the [exterior comparison](../../../odd/quartic/cup.py).
The outgoing rank exhausts the difference between the exterior
multiplicity and the quadratic quotient. This includes the
two-dimensional type $(4,1,1,1,-1)$ newly needed here.
Above $s=6$ one may use the marked kernel as an upper bound.
For each input, the incoming image is saturated at the test prime
by the preceding rank plus its rank. This makes reduction of the
rational kernel inject into the tested kernel on that quotient.
On an output quotient omit any test without the corresponding
incoming certificate. After the product test on these quotients
apply the marked bracket on the sixth argument. The
[record](seven-three.log) gives

| $s$ | Unmarked types | Weights | Middle | Product detections | Further detections |
|---:|---:|---:|---:|---:|---:|
| 6 | 13 | 136 | 771 | 770 | 1 |
| 8 | 1 | 9 | 11 | 11 | 0 |
| 9 | 1 | 3 | 3 | 3 | 0 |

The one line left by the products at $s=6$ is at
$(10,4,-1,-1,-1)$ on the first embedding of
$(11,-1,-1,-1,-2)$. The
[direct six-slot product](../spin-ten/upper/high.py)
at $(11,1,-1,-1,-3)$ has rank four with the three incoming
boundaries. The marked bracket coefficient on this embedding
is $10$ modulo $1009$. It detects the remaining line, completing
the six-vector proof. Consequently all unmarked groups at
seven have only the quadratic row, and the second primary rank
calculation proves the asserted vanishing.

Run with Python 3.11 or newer and python-flint:
~~~sh
python3 -IB seven-three.py | cmp - seven-three.log
~~~
