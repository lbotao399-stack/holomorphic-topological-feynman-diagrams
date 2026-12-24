# The six-vector cohomology above excess seven

Use the [strict vector algebra and highest components](bracket.md). Throughout this calculation retain only highest weights $\lambda$ pairing with the four closed forms at determinant five. In particular $\lambda_1\le5$. We prove that, above excess seven, exactly three coefficients occur. They all have excess eight.

## A marked vector

For a trivial-coefficient alternating cochain $f$ of degree $j$ define its coadjoint cochain by
$$
 (\iota f)(x_1,\ldots,x_{j-1})(y)=f(x_1,\ldots,x_{j-1},y).
$$
This is a chain map with degree shifted by one. The terms involving $y$ in the differential are precisely the dual action $x\cdot\ell(y)=-\ell([x,y])$. The Euler derivation $D$ acts by $m-1$ on $L_m$. Since $[L_m,L_n]\subset L_{m+n-1}$ it is an adjoint one-cocycle. Pair the cup product of $\iota f$ and $D$ by evaluation. On homogeneous inputs of total excess $e$ it is
$$
 \sum_{\substack{i=1,\ldots,j\\\mathrm{marked\ slots}}}
 (-1)^{j-i} f(x_1,\ldots,\widehat x_i,\ldots,x_j,Dx_i)=e f(x_1,\ldots,x_j).
$$
Thus $H^6(\mathfrak n)_e$ injects into $H^5(\mathfrak n,\mathfrak n^*)_e$ for $e>0$. This argument works at any degree and commutes with the linear coordinate action.

Filter by the excess $s$ on unmarked arguments. The bracket on those arguments preserves $s$. The marked action by a field of order $a+1$ raises it by $a$. At degree five the first page is
$$
 H^5(\mathfrak n)_s\otimes L_{e-s+1}^* .
$$
In any contributing unmarked type $\nu$, the first row is at most six, since the single marked polarization can shorten it by at most one. The [degree-five theorem](../../wall/paths/four-spin/fifth.md) allows only $s=5,6,7$. At the next differential one multiplies by a quadratic class on the unmarked factor and brackets that quadratic with the marked vector. Concretely, on a coefficient on $L_m$ use
$$
 (p+q,\ q(u)v-p(v)u)
$$
for waves $(p,u),(q,v)$, taking bidegree $(2,m-1)$. Decompose in the order unmarked class, quadratic, marked field by the [highest-component calculation](bracket.md#highest-components). Then multiply the first two factors.

## The row with five quadratics

For $s=5$ the two maps are
$$
 K_4^*\otimes L_{e-3}^*
 \longrightarrow K_5^*\otimes L_{e-4}^*
 \longrightarrow K_6^*\otimes L_{e-5}^* .
$$
The [marked tests](active.py) give the dimensions and upper bounds below after pairing. The rows are checked separately in every type in the [transcript](active.log).

| $e$ | Middle | Upper bound |
|---:|---:|---:|
| 7 | 134281 | 188 |
| 8 | 143228 | 3 |
| 9 | 104635 | 1 |
| 10 | 52270 | 0 |
| 11 | 17378 | 0 |
| 12 | 3616 | 0 |
| 13 | 431 | 0 |
| 14 | 21 | 0 |
| 15 through 17 | 0 | 0 |

Above seven only $(4,2,1,1,0)$ at eight and $(5,1,1,1,1)$ at nine remain. Their two ranks are $39+100$ on $142$ and $10+13$ on $24$ respectively. The [Pieri checks](tails.py) include all higher empty ranges.

## The two higher rows

At $s=6$ every class in degree five has four quadratic arguments and a cubic. Restrict to $K_4$ on the quadratics. On a boundary the bracket of two of them drops out, leaving just the action on the cubic. Test the image in
$$
 \frac{K_4^*\otimes L_3^*}
      {\operatorname{im}(K_3^*\otimes L_4^*)}.
$$
For each allowed weight the [exterior calculation](cup.py) takes the kernel on $\Lambda^4 X\otimes Y$ and projects to this quotient. Here $X=L_2^*$ and $Y=L_3^*$. The ranks of the outgoing maps on $\Lambda^4 X\otimes Y$ equal the exterior multiplicities at six minus the corresponding $K_6^*$ multiplicities. The marked incoming ranks are certified by the preceding maps, since their ranks add to the dimensions of $K_3^*\otimes L_4^*$ in the required types. The projected classes have dimensions
$$
\begin{array}{c|rrrrrrr}
\nu &(2,1,1,1,1)&(2,2,1,1,0)&(2,2,2,0,0)&(4,1,1,1,-1)&
 (5,1,1,1,-2)&(6,1,1,-1,-1)&(6,1,1,1,-3)\\\hline
\dim&5&1&1&2&1&1&1 .
\end{array}
$$
These exhaust the multiplicities in degree five.

At $s=7$ there are three classes of type $(2,2,1,1,1)$. Restrict them to $K_4$ and a quartic. This detects all three. Indeed a restriction trivial modulo the marked incoming action factors through the alternating quadratic bracket after subtracting that action. The quartic argument is distinct from the resulting cubic, so the subtraction and the [removal of the lower restrictions](../../wall/paths/four-spin/fifth.md#fewer-quadratic-fields) apply even in this exceptional weight. The marked space has dimension five, incoming rank zero and a quadratic action of rank at least two. Its remaining dimension is therefore exactly three.

For $s=6,7$ multiply the detected restrictions by a quadratic class. Test the result on $K_5$ and the same marked input, modulo the action from $K_4$ with the marked order raised by one. This gives a lower bound on the outgoing rank because restriction sends every boundary to the indicated image. In each output type the incoming action has its rank certified by the preceding action. The only deficit is three in type $(2,2,1,1,1)$ for the quartic source just treated. Thus all quotients used for the tests have the stated dimensions over the rationals. Decompose the two orders of appending the marked input and the quadratic by the [same Pieri rule](bracket.md#highest-components), retaining all multiplicities.

Using these products in the marked differential gives the [following bounds](secondary.log), with the [calculation](secondary.py) performed before any projection onto form copies.

| $e$ | $s=6$ dimension | Upper bound | $s=7$ dimension | Upper bound |
|---:|---:|---:|---:|---:|
| 8 | 270 | 0 | 3 | 3 |
| 9 | 290 | 1 | 9 | 0 |
| 10 | 124 | 0 | 6 | 0 |
| 11 | 46 | 0 | 0 | 0 |
| 12 | 6 | 0 | 0 | 0 |
| 13 | 1 | 0 | 0 | 0 |
| 14 through 17 | 0 | 0 | 0 | 0 |

The only deficit at nine is again in $(5,1,1,1,1)$.

## Excess eight

The three classes at $s=7$ with marked quadratic multiply into type $(4,2,1,1,0)$. On five quadratics and one quartic the [cup test](secondary.log) has rank three modulo the incoming rank $39$ on $142$ coordinates. Thus these products give three independent classes in $H^6_8$.

Conversely suppose a six-class restricts to zero on this same quotient. Its coadjoint image can be moved past $s=5$ by subtracting the marked boundary. The $s=6$ test moves it past six. Only $s=7$ remains, with marked order two. There can be no higher term, so pairing with the Euler derivation writes eight times the original class as a sum of the same products. Their restriction is injective. The original class therefore vanishes. This counts the three products only once.

## Excess nine

In the last type $(5,1,1,1,1)$ the cochain dimensions are
$$
             0\ \longrightarrow\ 235\ \longrightarrow\ 1142\
                     \longrightarrow\ 2005
$$
in degrees four through seven. The incoming rank at six is $235$ by degree-five vanishing. The [direct test](ninth.cpp) reaches outgoing rank $907$.

For this test the three source profiles of Taylor orders are $(2^5,5),(2^4,3,4),(2^3,3^3)$ with dimensions $79,580,483$. The two target profiles $(2^6,4),(2^5,3^2)$ have dimensions $414,1591$. These are [independent character calculations](characters.py). Use a determinant of five selected momenta, four further first-coordinate entries and one momentum pairing with each vector polarization. Impose the six orders and alternate, retaining those orders. At the target, for each bracket pair $x<y$ substitute
$$
        p_x+t p_y,\qquad -p_x(u_y)u_x+t p_y(u_x)u_y .
$$
Take the coefficient of $t^{m_y}$ where $m_y$ is the order at $y$. The total degree in $t$ is at most $m_x+m_y$, and the root filter has order strictly greater than both $m_x,m_y$. Include the sign of moving the bracket to its place. These are evaluations of actual highest tensors, so the lower bound does not require a spanning assumption. Since $235+907=1142$, the last type is absent.
