# Two rows of lengths ten and four

Use the free Lie algebra $L$ on the input letters and the cyclic coinvariants $C_q$ of the [fourth-order calculation](fourth.md). The diagonal adjoint coinvariants
$$
                         (S_{(10,4)}L)_L
$$
admit an injective evaluation on the exceptional algebra in lengths fourteen and fifteen. The component detecting this evaluation is the product of cyclic degrees ten and four in the reflection-even restriction to sixteen-dimensional rotations.

## The cyclic projection

Write $P_8(X)=\operatorname{Tr}_{\rm ad}(\operatorname{ad}_X^8)$ and use the same kinetic form $B=\operatorname{Tr}_{\rm ad}/30$. Polarize
$$
                         B^{-1}(dP_8(X),dP_8(Y))
$$
in the two sets of seven arguments and take its $(10,4)$ component. This component has multiplicity one in the tensor product of two seventh symmetric powers, by Pieri's rule. Invariance gives a well-defined evaluation on adjoint coinvariants after substituting Lie words.

On $\mathfrak{so}_{16}$ the form $B$ is the vector trace pairing. The gradient has no component in the half-spin summand. Indeed the involution of the decomposition into rotations and spinors fixes all rotation inputs and negates the spin summand. Write $t_j(X)=\operatorname{tr}_{16}X^j$. In the reflection-even part of $P_8$ the coefficient of $t_8$ is $-180$. That of $t_4^2$ is
$$
    \tfrac12\binom84+\tfrac{128\cdot 8!}{2}
       \left(\tfrac12[t^4]\log\cosh(t/2)\right)^2=\tfrac{105}{2}.
$$
These follow from the [rotation and half-spin character](fourth.md#restriction-to-sixteen-dimensional-rotations). On Cartan coordinates $x_i$ with vector eigenvalues $\pm x_i$, the reflection-odd part is
$$
                 \frac{128\cdot8!}{2^8}\prod_{i=1}^8 x_i
                     =20160\prod_{i=1}^8 x_i
$$
up to the common orientation sign.

Use $A_j$ for the symmetrized vector trace of ten inputs with $j$ copies of $Y$ and the rest $X$. Use $B_j$ for the corresponding trace of four inputs. Symmetrization here averages the orders, so on commuting inputs these are ordinary traces. The even-even pairing contributes to $C_{10} C_4$ by
$$
           (8\cdot(-180))(8\cdot105/2)(A_3 B_4+A_7 B_0).
$$
Indeed one derivative of a single eighth trace must contract with one derivative of a pair of fourth traces. Differentiating any other product cannot leave a lone fourth trace beside a trace of length ten.

The odd-odd pairing on commuting inputs contributes
$$
           \frac{20160^2}{2}\,e_7(x_1y_1,\ldots,x_8y_8),
$$
where $e_7$ is the elementary symmetric polynomial of degree seven. The factor $1/2$ comes from $B$ on the Cartan. The coefficient of the product of power sums of orders five and two in $e_7$ is $-1/(5\cdot2)$, by expanding the logarithm of the generating product. The power sums are $A_5/2$ and $B_2/2$. Thus the reflection-even projection onto these cyclic degrees is
$$
               -604800(A_3 B_4+A_7 B_0)-5080320 A_5 B_2 .
$$

Here commuting inputs suffice to read the top cyclic degrees. The two alternating volume tensors of the Pfaffian derivatives expand into metric contractions by the determinant identity. This gives products of vector traces. In total letter length fourteen, passing to commuting inputs drops all terms of lower total cyclic degree, since such terms contain a Lie bracket. The remaining products of symmetrized even traces are independent on the Cartan. Each is a product of at most seven power sums of the eight coordinate pairs. The terms using separate coordinate pairs in each factor give distinct monomial orbits for distinct multisets of exponents. Descending in the number of factors proves independence.

To extract the two-row component, identify the two symmetric traces with binary words in separate variable pairs $(u,v)$ and $(s,t)$. Thus $A_j B_{7-j}$ corresponds to $u^{10-j}v^j s^{j-3}t^{7-j}$. Apply
$$
                 (\partial_u\partial_t-\partial_v\partial_s)^4
$$
and identify $(s,t)$ with $(u,v)$. This is an equivariant projection up to scale onto $\operatorname{Sym}^6\otimes\det^4$ on the two letters. For $j=3,7,5$ the coefficients of $u^3v^3$ are $20160,20160,9600$. The result is
$$
          -604800\cdot40320-5080320\cdot9600=-73156608000 .
$$
Consequently the projection is a nonzero multiple of the ordinary inclusion $S_{(10,4)}L\to\operatorname{Sym}^{10}L\otimes\operatorname{Sym}^4 L$ followed by separate adjoint coinvariants. This identification holds after substituting Lie words since the top cyclic-degree calculation is made before substitution.

## A single bracket

The following argument applies to two rows of lengths $a\ge b\ge1$. At their minimum length the map to $C_a\otimes C_b$ is injective for $a,b\ge2$. At one bracket the map is still injective after taking diagonal adjoint coinvariants.

Use commuting variables $x,y$ for the two symmetric rows and exterior variables $\theta$ for a bracket pair of input labels. On these polynomials write $d_x$ for the derivation sending each $x_i$ to $\theta_i$ and killing the other variables. Write $i_x$ for its reverse, sending $\theta_i$ to $x_i$. Use $d_y,i_y$ for the second row. Give commuting monomials squared norm the product of their factorials and exterior monomials in increasing order squared norm one, taking distinct monomials orthogonal. Then $d_x^*=i_x$ and $d_y^*=i_y$.

A tensor with one bracket is a pair $A,B'$ of exterior degree two, with commuting bidegrees $(a-1,b),(a,b-1)$, respectively. The highest condition on the two rows is
$$
                 EA+B'=0,\qquad EB'=0,
$$
where $E$ sends $y_i$ to $x_i$ as a derivation. The extra $B'$ occurs because the bracket in row two also moves to row one. These are the usual two-row equations from the upper triangular action on the two copies of $L$.

If the image vanishes in the two independent cyclic quotients, the first component is in the image of $d_x$ and the second in that of $d_y$. Indeed acting by one distinguished letter brackets it with each row letter in turn, giving exactly these maps up to common sign. Hence
$$
                  d_x A=d_y B'=0,\qquad d_y A+d_x B'=0,
$$
the last equality following from $[d_x,E]=d_y$.

The diagonal relations are the pairs $(d_x F,d_y F)$ for $F$ of exterior degree one and bidegree $(a,b)$ with $EF=0$. Take a representative in the orthogonal complement of these relations. The adjoint applied to it is
$$
                      F_0=i_x A+i_y B',\qquad EF_0=0
$$
by $[E,i_y]=i_x$. Thus $F_0=0$. On the other hand the contraction identities give
$$
 \begin{aligned}
 d_x F_0&=(a+1)A+i_y d_y A,\\
 d_y F_0&=(b+1)B'+i_x d_x B',\\
 \|F_0\|^2&=(a+1)\|A\|^2+(b+1)\|B'\|^2
                     +\|d_y A\|^2+\|d_x B'\|^2 .
 \end{aligned}
$$
Both components vanish. This proves the required injection.

## Separation

The fourteen-slot cyclic generator $C_{14}$ has single vector trace coefficient
$$
            16-2^{13}+64\cdot14!\,[t^{14}]\log\cosh(t/2)=79200 .
$$
The two-row tensor has no $C_{14}$ component before substitution by its shape, so the single cyclic generator separates first. A factor of the metric contributes cyclic degree two. Products of lower generators with a metric therefore do not enter the pair of degrees ten and four. Generators of initial length at most twelve have total cyclic degree at most twelve even after Lie substitution. At length fifteen the additional shape $(5,5,5)$ is distinct from every shape of the one-bracket source. Indeed the latter lies in
$$
           (S_{(9,4)}\oplus S_{(10,3)})\otimes\Lambda^2
$$
on the label space, by removing the bracket slot. The [disjoint rotation test](three.md#injectivity) makes these formal even cyclic projections valid through length fifteen.

Run `python3 -IB pair104.py | cmp - pair104.log` for the [exact coefficients](pair104.log) and the independent gradient evaluations on the 240 roots.
