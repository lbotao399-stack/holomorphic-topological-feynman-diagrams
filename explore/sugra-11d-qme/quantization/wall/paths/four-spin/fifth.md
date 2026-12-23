# The first passive classes beyond quadratic order

Use the [passive coefficient](passive.md) at determinant nine. Write $L_m$ for the divergence-free fields of Taylor order $m$, $Q=L_2$ and $K_j$ for the alternating bracket kernel in $\Lambda^jQ$. On a polynomial spatial type $S_\mu E$ put $\lambda=(9-\mu_5,\ldots,9-\mu_1)$ and $e=45-|\mu|$. For nonlinear fields relative to $\mathfrak{sl}_5$, the entire passive cohomology in degree five is
$$
\begin{array}{c|r|r|r}
e&|\mu|&\text{types}&\text{multiplicity}\\ \hline
5&40&109&283\\
6&39&14&19\\
7&38&1&3 .
\end{array}
$$
The individual $\mu$ and multiplicities are in [the quadratic list](passive.log) and [the higher list](fifth.log). The last type is $(8,8,8,7,7)$. In particular every type in this table has $\mu_3\ge6$. At $e=5$ this follows from $\sum_{\lambda_i>0}\lambda_i\le10$, and at $e=6,7$ the list gives $\mu_3\ge7$.

The higher rows affect the **fourth** transport calculation for a nonlinear coefficient. Filter it by spatial degree as in the [quadratic calculation](passive.md#consequence-for-nonlinear-coefficients). After the alternating quadratic action the only possible further differentials out of relative degree four have spatial drops two and three and target the last two rows respectively. Higher incoming differentials are already excluded. If these two rows have zero coefficient, the quadratic calculation in degree four is exact.

## Four quadratic fields

Take $e\ge7$. A cocycle has no restriction to five quadratics. On four quadratics write $J$ for its restriction with the remaining vector of order $m=e-3\ge4$. On $K_j$ let $D_j$ denote the alternating action on this vector, restricted to $K_{j+1}$. Thus $D_{j+1}D_j=0$. Closure gives $D_4 J=0$ on $K_5$. We first solve
$$
                         J=D_3 F\quad\text{on }K_4                 \tag{1}
$$
except at two weights dealt with by the direct calculation below.

Use the [highest vector chart](../coupled-nine/unrestricted-triple.md#highest-weights-at-one-active-vector). In the direction order $5,1,2,3,4$ the increasing argument weight is $(-d,v)=-\lambda$. Thus
$$
       2\le d\le9,\qquad d\ge -v_1,\qquad
       m=d-3-\sum_{i=1}^4v_i\ge4 .
$$
Here the sum runs through the four horizontal directions. The lower bound follows from $5d\ge e$. The field order at $K_j$ is $m+4-j$. For momentum $p=(x_1,x_2,x_3,x_4,t)$ the polarization $u$ satisfies $p(u)=0$. A highest array of order $l$ on fields $Z$ is determined by
$$
 A(Z;p,u)=t^l A(gZ;e^5,u_{\rm hor}),\qquad
          g=1+\sum_{i=1}^4 (x_i/t)E_{5i},
$$
where $E_{5i}$ sends horizontal basis vector $i$ to the fifth one. At $t=1$, $x_i=0$, the horizontal array is arbitrary subject to the horizontal highest equations if rational continuation is allowed. Use the [leading matrices](../coupled-nine/five.hpp), here with just one moving vector. They give $D_j$ on precisely these arrays.

Let $k_j$ be the multiplicity of $v$ on the restriction of $K_j$ to the horizontal linear group tensored with the horizontal vector polarization. The simultaneous rank targets are
$$
 r_0=k_0=\mathbf1_{v=(0,0,0,1)},\qquad r_j=k_j-r_{j-1},
                 \quad 1\le j\le4 .
$$
At $k_0=1$ the active highest polynomial on the single vector is nonzero and its action is nonzero by generation. For $-v_1\ge2$, $d-v_1\ge7$ use the [four-insertion ranks](../coupled-nine/four.md#rank-verification). For the complementary range the [frame calculation](fifth-frame.cpp) gives the required lower bounds apart from
$$
               \lambda=(2,2,1,1,1),\qquad(9,1,-1,-1,-1).
$$
Since $r_3+r_4=k_4$, this proves rational exactness at $K_4$ outside those two cases.

In detail, [branching](fifth-weights.py) starts from the character of $\Lambda^4Q$ and enumerates every horizontal type after interlacing and adding the vector. There are 1444 allowed highest weights with nonzero polynomial $K_4$ multiplicity, 122 in the complementary range. All torus weights of $\Lambda^5Q$ can be used in the complementary test. Their bracket-kernel dimensions are known from the [degree-four theorem](passive.md#the-quadratic-calculation) at $e=5$. The same is true at smaller degrees. For each torus weight the modular bracket rank reaches the characteristic-zero rank, so the modular cycles lift. On large systems the code retains independent sparse rows, adds coordinate equations to reduce the free dimension to at most the missing rank plus 112 and reaches that missing rank on the restricted system. The added equations count for zero in the rank bound. Every sampled cycle is checked on all original rows. The dimensions of horizontal highest arrays on the exterior powers are checked independently by branching. Complete reducibility allows extension from $K_j$ before testing the action on $K_{j+1}$. This uses only restriction of cycles and rank lower bounds.

## Polynomial continuation

For $j=3,4$ the genuine polynomial multiplicity is the multiplicity of $(-d,v)$ in
$$
 K_j\otimes L_l,\qquad
 [L_l]=[V\otimes\operatorname{Sym}^l V^*]-[\operatorname{Sym}^{l-1} V^*],
 \qquad l=m+4-j ,
$$
where $V$ is the five-dimensional vector representation. Interlacing a horizontal strip after adding a single box, then subtracting the trace, gives the [two multiplicities](fifth-weights.py). Whenever the polynomial target is nonzero the polynomial source has dimension $k_3$ except at seven listed weights. There it has dimension $k_3-1$, and $d=-v_1$.

At this equality the opposite shear $E_{15}$ annihilates a polynomial highest vector by the two-direction $\mathfrak{sl}_2$ string of length zero. At $p=e^5$ it fixes $p$ and $u_{\rm hor}$. Thus a polynomial $D_3 F$ vanishes on $E_{15} K_4$ at this frame. For all seven weights [the shear test](fifth-frame.cpp) gives a nonzero row of $D_3$ on this subspace. It acts by $E_{15}$ on certified four-cycles before the same evaluation. The inverse image under $D_3$ of the polynomial target therefore has codimension at least one. It contains the polynomial source of codimension one and equals it. This makes (1) polynomial in all the required types.

Extend $F$ equivariantly on the quadratic placements and alternate, with its other slot of order $m+1\ge5$. Subtract its boundary. The remaining fourfold value factors through the alternating bracket, so choose a section on its image in $L_3\otimes\Lambda^2 Q$. The additional ordinary slot has order $m\ge4$ and is distinct from the inserted cubic. This defines a second alternating primitive and removes the fourfold value. Neither subtraction reintroduces a fivefold value.

## Fewer quadratic fields

For the triple restriction use [the one-active-vector proof](../coupled-nine/unrestricted-triple.md). The other ordinary vector and $S_\mu E$ are frozen in the leading equation. The passive factor has only lower labels and no nonlinear action. Thus the active weight still satisfies $2\le d\le10$, and on a constant argument $2\le d\le9$. The augmented kernels, linear and quadratic overlaps and cubic exchanges use all field weights and apply unchanged. There are at most two ordinary vectors, as required by the cubic-placement argument.

For the double restriction [extract three passive symmetric rows](transport.md#the-passive-coefficient) from $\mu$, leaving the other rows as a finite tensor. Use the [ordered solution](../coupled-nine/unrestricted-last.md#the-ordered-solution) with one frozen vector and two moving vectors, one of them row five. There are three passive momentum rows, with no potential or gradient condition. The fifth weight is in $[1,11]$ by active order at least three and the two quadratic outputs. The upper bound allows the frozen outputs. On a constant argument the remaining two vectors still move, with $1\le d\le10$.

For clarity, on the determinant divisor the [second derivative calculation](../eight-transport/descent.md#removing-poles-modulo-a-bracket) now gives
$$
         \ell_X=\beta(X(v)),\qquad
            \beta=c_4^2p_4+c_5^2p_5 ,
$$
where $v,c$ are right and left null vectors of the momentum matrix and $p_4,p_5$ are the moving vector momenta. The divisor remains irreducible and normal by the same incidence argument, with three unconstrained passive covectors. Dependence of rows four and five has codimension at least three there. Otherwise $\beta=0$ requires $c_4=c_5=0$, of codimension two in the left null lines. Thus there is no common divisor of the coefficients of $\ell$. The term of degree one in row five is generically nonzero. For the logarithmic pole test take the transverse perturbation in the first passive row. The horizontal generation argument still uses only the lowest order in row five. This proves polynomiality. The constant-argument and overlap arguments in [the last two contractions](../coupled-nine/unrestricted-last.md) retain exactly two nonactive vector placements before alternation. Descend in the frozen vector order and project onto the original passive tensor.

For the single restriction use the four remaining vectors and one passive momentum. The range is $2\le d\le12$, the moving sum in the pole test is generically nonzero, and the [constant argument](../eight-transport/descent.md#the-last-contraction) uses only the active vector at lowest order. Projection and generation complete the proof.

## Direct ranks in weights six and seven

For $e=6$ enumerate all decreasing signed weights with $\lambda_1\le9$, negative part of size at most five and signed sum six. For $e=7$ test the two excluded weights above. Let $c_j$ be the highest multiplicity in the $j$-th cochain space from the [Weyl character test](../../compatibility.md#dimension-independent-of-the-differential). By [exactness through four](passive.md) the incoming rank is $i=c_4-c_3+c_2-c_1$. Hence the outgoing rank is at most $\min(c_6,c_5-i)$.

Use [alternating highest polynomials](fifth-brackets.cpp) consisting of leading momentum minors, trailing polarization minors and internal contractions. These are genuine highest vectors whatever their span. The ordered input degrees are $(2,2,2,2,3)$ for $e=6$ and $(2,2,2,2,4)$ or $(2,2,2,3,3)$ for $e=7$. For $e=6$ all six output slots are quadratic. For $e=7$ just the last output is cubic. Evaluate on pairs $(p_j,u_j)$ with $p_j(u_j)=0$. To insert the bracket of slots $x<y$ use momentum and polarization
$$
       p_x+t p_y,\qquad -p_x(u_y)u_x+t p_y(u_x)u_y .
$$
Take the coefficient of $t^{m_y}$, where $m_y$ is the Taylor order in slot $y$. This is the bracket in the divided-power convention, directly from two exponential vector fields. Alternate the chosen pair and the remaining slots, with the additional sign from moving the bracket to its chosen position. The two primes both give the upper bound except at
$$
\begin{array}{c|r|r|r|r|r}
 \lambda &c_5&c_6&i&\operatorname{rank}d_5&\dim H^5\\\hline
 (6,1,1,1,-3)&27&20&7&19&1\\
 (7,1,1,-1,-2)&68&41&27&40&1\\
 (2,2,1,1,1)&22&45&0&19&3 .
\end{array}
$$
Here we select $c_5$ highest polynomials by a full-rank evaluation on the five inputs. Independently, select $c_6$ output evaluations by testing on highest polynomials in the six inputs, again with full modular rank. Thus the former span the source over the rationals and the latter separate the entire target. Recompute the differential between them over the integers. The [driver](fifth.py) uses fraction-free elimination with common factors removed to give the ranks in the table. Coordinates in the tests have $\|p_j\|<9$, $\|u_j\|<65$. By the minor bound a bracket evaluation before cancellation is bounded by $720\cdot 32\cdot128\cdot 9^{12}65^5<2^{100}$, within the signed 128-bit accumulator. The output conversion to 64 bits is checked on every entry. Subtracting the two ranks weight by weight gives exactly the higher rows claimed.

Run
~~~sh
python3 -IB fifth.py | cmp - fifth.log
~~~
