# Pure trace relations at determinant twelve

Let $K$ be the [dimension-sixteen orthogonal trace kernel](../), $d_g$ the skew gauge differential and $d_X$ positive vector transport. At $h$ vector arguments take spatial derivative degree $60+h$. For any integrated cochain $R$ of total degree twenty-nine in $K$,
$$
 (d_g+d_X)R=0\quad(h\le8)
 \quad\Longrightarrow\quad
 R=(d_g+d_X)Y\quad(h\le7)
$$
with $Y$ of degree twenty-eight in the same kernel. The outgoing equation at eight is essential in this proof.

In particular suppose $W$ is a closed formal lift of the pure joint insertion through eight, and that the lower bulk terms at determinant twelve have been removed. Let $\Phi_D$ substitute the [metric two-form current](../../projection.md#returning-to-the-bulk). If $d\widetilde H+W+\Phi_D(R_{12,7})$ is in $K$ and closed in this range, one may correct $\widetilde H$ by a kernel term to obtain
$$
                 d\widetilde H+W+\Phi_D(R_{12,7})=0\qquad(h\le7).
$$
The eleven-metric projection has at least twenty-two gauge inputs, so this includes its whole degree-twenty-nine equation. Lifting the joint insertion and calculating its projection are separate requirements.

With a two-spinor source the [joint correction](joint.md) uses closure through seven and a separate outgoing equation on the eleven-current projection. An [eight-vector endpoint](../four-spin/endpoint-twelve.md) also suffices when the exceptional term is a single hexagon on a spinor gauge cocycle. Both reductions require the indicated identities on the source.

## The 54 transport tests

Use the [two copies of the cycles](../higher/cycles.md#a-resolution-with-two-copies-of-the-cycles), with $G$ the first complex and $V$ the cyclic complex. Filter first by the number of factors in the second copy and then by vector count, as in the [determinant-eleven comparison](../eleven-gluing.md#order-of-the-filtrations). At count $b_2+b_4$ the gauge cohomology terms have coefficient
$$
 H^Q(G)\otimes\operatorname{Sym}^{b_2}H^2(V)
       \otimes\operatorname{Sym}^{b_4}H^4(V),\qquad
 Q+h+2b_2+4b_4=29,\quad Q\ge19 .
$$
All tensor products precede integration. The two currents are closed two- and four-forms, respectively. Positive translation homology vanishes in the indicated weight by the same projective estimate, since the kernel alone has at least seventeen derivatives. The [translation on the no-cycle resolution](../higher/translation.md#range-of-the-comparison) applies up to degree 32 by lifting in translation exterior degree zero. Its proof therefore applies also at $Q=29$. In particular no comparison through degree $29+5$ is needed.

For each $h$ include every pair $b_2,b_4$ allowed by this equation. The table counts the positions separately. A generator type means a highest weight of the first coefficient modulo translations.

| $h$ | $Q$ | Positions |
|---:|---|---:|
| 0 | 29, 27, 25, 23, 21, 19 | 12 |
| 1 | 28, 26, 24, 22, 20 | 9 |
| 2 | 27, 25, 23, 21, 19 | 9 |
| 3 | 26, 24, 22, 20 | 6 |
| 4 | 25, 23, 21, 19 | 6 |
| 5 | 24, 22, 20 | 4 |
| 6 | 23, 21, 19 | 4 |
| 7 | 22, 20 | 2 |
| 8 | 21, 19 | 2 |

The [transport tests](transport.md) eliminate all positions except for specified generator types. The [rectangular calculation](rectangular.md) eliminates those types except for one possible scalar line. Its last equation is the [creation of a mark](creation.md) from two unmarked variables. These tests give zero transport cohomology at each position on the gauge page, before imposing a vector cutoff.

## Closing at eight

Lift the class to the two-copy resolution in the quotient through eight. Augmentation changes $R$ by at most a boundary there, by the translation comparison and the vector filtration. Write $d_0$ for the resolution gauge differential preserving the second-copy count and $\delta$ for multiplication into the second copy with its total sign.

At count zero remove every vector degree through seven. At the lowest remaining degree $h$ the equation at $h+1$ makes the $d_0$-class transport closed. Take its transport primitive, lift by a $d_0$-cocycle and subtract the full differential. Remove the resulting $d_0$-boundary as well. This leaves a $d_0$-closed term $A$ at eight. At count one the same steps through six leave $B$ at seven with
$$
                d_0 B=0,\qquad d_X[B]=-\delta[A] .
$$
Only the point coefficient map
$$
             \delta\colon H^{21}(G)\longrightarrow
                        H^{20}(G)\otimes H^2(V)
$$
enters since $H^{17}(G)=0$. Its image is free over the polynomial ring of translations. Indeed both translation and its adjoint projective action preserve the image and its orthogonal complement, [also with integrated vector arguments](../eleven-gluing.md#closure-through-six-gives-exactness-through-five). In particular the integrated inclusion with nine vector slots is injective. Its generator types are a subset of those at $Q=21$ without a current. The [eight-vector calculation](transport.md#six-through-eight-vectors) applies to every such type.

Hence $\delta[A]$ is transport closed in the image by the equation on $[B]$. Lift a transport primitive in that image to a seven-vector class $D$ in the source with $d_X\delta D=d_X[B]$. Subtract the total differential of a $d_0$-closed representative at count zero. Now $[B]-\delta D$ is transport closed and removable by the seven-vector result. At all counts at least two the seven-vector term is already a gauge boundary since $29-7-4=18<19$. In each count use the equation through seven to remove all lower vector degrees first. Augmentation proves the assertion.

## Verification

Use Python 3.11 or newer, NumPy, python-flint and a C++20 compiler. The [driver](replay.py) reconstructs the [record](ranks.log) in a temporary directory. The short check tests the recorded arithmetic only.

~~~sh
python3 -IB replay.py --check
python3 -IB replay.py
~~~
