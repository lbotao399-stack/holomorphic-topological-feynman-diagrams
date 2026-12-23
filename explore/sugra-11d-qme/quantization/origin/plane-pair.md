# Two Hamiltonian outputs in the plane complex

The [order-eleven comparison](prefix-cubic.md) uses operators on cochains of the formal Hamiltonian vector fields $L=\mathfrak{ham}_2$. Let $A$ be the formal Hamiltonian functions, **including constants**, so $L=A/\mathbb C$. As in the [area calculation](../../further-twist/coherence/translations/area.md), polynomial degree $m$ has weight $m-2$. A coefficient cochain has weight $W$ if the input weight minus the output weight is $W$. On scalar cochains the operator it defines raises weight by $W$. Write $Q_P$ for the scalar Chevalley–Eilenberg differential.

Consider differential operators in the odd cochain coordinates with differential $[Q_P,-]$. Use normal ordering with all derivatives on the right. The order-$q$ symbol of an operator raising cochain degree by $r$ is in
$$
                     C^{r+q}(L,\widehat\Lambda^q L)_W.
$$
Use a product over output degrees. For each prescribed tuple of output degrees the input cochain space is finite, since there are only two independent translations. On symbols the commutator acts by the coefficient differential. Indeed differentiating a coordinate of $Q_P$ once gives the adjoint term on a differentiated slot. Differentiating it twice gives, from order two to order one, insertion of the bracket of the two outputs, up to the common sign from ordering the slots. There is no further term since $Q_P$ is quadratic.

For $W=8,12,16$ put $b=31-W$. In order two discard pure second-order operators whose skew symbols lift to functions of the two planar points $x,y$ vanishing to order **greater than** $b$ along $x=y$. No part of order one or zero is discarded. Then
$$
 \begin{aligned}
 H^3(\text{operators of order at most one})_W&=0,\\
 H^3(\text{operators of order at most two modulo the discarded terms})_W&=0 .
 \end{aligned}                                                     \tag{1}
$$
In the second assertion, the discarded subspace is a subcomplex. Diagonal transport by a vector field preserves each power of the diagonal ideal. Bracket contraction uses only two derivatives at the diagonal. Also a skew lift maps to zero in $\widehat\Lambda^2 L$ precisely when it is $a(y)-a(x)$ for some $a\in A$. Such a difference cannot vanish to second order unless it is zero.

## Reduction to the stabilizer at one point

Write $X$ for the odd universal Hamiltonian vector field. With a coefficient in $A$ at point $s$ the differential is $Q_P+X(s)\cdot\partial_s$. Use $s,ds=X(s)$ and the coefficients of
$$
                         \chi(t)=X(s+t)-X(s)
$$
as coordinates. This is an invertible Taylor translation. With $t$ fixed the differential on $\chi$ is $-\chi\cdot\partial_t\chi$ by $Q_P X=-X\cdot\partial X$. The pair $s,ds$ contracts by formal de Rham exactness. Thus the cohomology for $A$ at weight $W$ is the scalar cohomology of the stabilizer $L^0$ at weight $W-2$. The subtraction of two comes from the output constant.

For two points set $x=s$, $y=s+t$. Then $dt=\chi(t)$. On the quotient of diagonal vanishing orders $\ell,\ldots,h$ the same contraction leaves the stabilizer acting on polynomials in $t$ of these degrees, with higher degrees discarded. In degree $m$ the required stabilizer input weight is
$$
                               W+m-4.                              \tag{2}
$$
The quadratic Hamiltonians form the linear subalgebra $\mathfrak{sl}_2$, split off from the ideal of positive weights. Taking linear cohomology first gives the relative positive complex and its copy shifted up three degrees. Equivalently extend invariant positive cochains by zero on linear inputs and multiply by the pullback of the scalar degree-three class of the split quotient. This accounts for both rows and rules out a further differential.

Use (2) on skew functions modulo order $b+1$. In the filtration by vanishing order, interchanging the points acts on a single graded piece by $(-1)^m$. Only odd pieces remain. Keep two intervals together before taking skew parts, namely $9,\ldots,13$ at $W=8$ and $1,\ldots,5$ at $W=16$. In each interval use the **whole** polynomial module, retaining the action mixing its degrees. The skew part is a direct summand since interchange commutes with the full differential. For every single odd degree outside these intervals, and for each whole interval, the relative groups in degrees two and five are zero by the calculation below. Consequently
$$
 H^5\!\left(L,\ \text{skew functions modulo order }b+1\right)_W=0. \tag{3}
$$

## Rank calculation

In the [relative evaluator](plane-pair.cpp) append one separate binary form of degree $m$ to the positive exterior slots. Multiplicity of the trivial representation is the weight-zero dimension minus the weight-two dimension for the diagonal linear action. Use the invariant pairing of the monomial with first exponent $i$ with that of first exponent $m-i$, in that order, of value $(-1)^i/\binom mi$. The exterior boundary uses the [usual fusion sign](../../further-twist/coherence/translations/area.md#relative-chains).

For the additional action term let exterior position $j$ from zero carry $p^a q^{D-a}$. It raises polynomial degree $k=m-D+2$ to $m$. Against the test of first exponent $i$ at degree $m$, the degree-$k$ coefficient can contribute only with first exponent $u=m+1-a-i$. Delete position $j$ and put the last test at degree $k$, first exponent $k-u$, with factor
$$
             (-1)^j(ak-Du)
                 \frac{(-1)^i/\binom mi}{(-1)^{k-u}/\binom k{k-u}} .
$$
Drop terms outside the retained degrees or the ranges of the monomials. This is the transpose of the coefficient action by the Poisson bracket. All denominators are units modulo $251$.

The invariant tests and elimination use [the chain evaluator](../planar-chains.md#the-higher-boundaries). Source words with $i=0$ suffice by the checked rank equal to the full character dimension in each block. A column has at most $\binom62+6=21$ summands, each bounded in the accumulator by $250^2$. The panel arithmetic has the same integer bounds as there. Modular minors give rational rank lower bounds. Write $d_n$ for the rank of the boundary from degree $n$ and $c_n$ for the dimension there. The [full calculation](plane-pair.log) gives $d_3=c_2$ and $d_5+d_6=c_5$ throughout. For example,
$$
 \begin{array}{c|c|r|r|r|r}
 W & [\ell,h]&c_2=d_3&d_5&d_6&c_5\\ \hline
 8 &[9,13]&29&1112&1544&2656\\
 8 &[23,23]&12&2147&8121&10268\\
 12 &[19,19]&10&2827&12128&14955\\
 16 &[1,5]&9&774&1363&2137\\
 16 &[15,15]&8&3101&14710&17811
 \end{array}
$$
The same replay on positive exterior slots alone gives
$$
 \begin{aligned}
 H^1_{\rm rel}(L^0)_{W-2}=H^4_{\rm rel}(L^0)_{W-2}&=0,\\
 H^3_{\rm rel}(L^0)_{W-4}=H^6_{\rm rel}(L^0)_{W-4}&=0 .
 \end{aligned}                                                     \tag{4}
$$
Here and below a missing coefficient means scalar cohomology. The [scalar plane ranks](toric.log) give $H^5(L)_{W-2}=H^3(L)_W=0$ by the [linear filtration](toric.md#two-consequences-of-the-moving-frame). Since the kernel of $A\to L$ is the constants of weight $-2$, (4) and one-point reduction yield
$$
                     H^4(L,L)_W=0,\qquad H^6(L,A)_{W-2}=0 .         \tag{5}
$$
In particular order one in (1) follows, by reducing first the symbol and then the multiplication operator.

## Lifting the two outputs

There is a further issue in using (3) for $L$-valued outputs. Write $d$ for the coefficient differential and lift the degree-five symbol of a closed operator of degree three to a skew function $B(x,y)$. Then
$$
                  dB=a(y)-a(x)\pmod{\text{order }b+1}
$$
for some degree-six cochain $a$ with values in $A$, of weight $W-2$. Thus $da$ is constant in its spatial variable, by applying $d$ again. The possible scalar class has degree seven and weight $W$, so scalar vanishing alone would fail at $W=8$.

Contract the bracket before quotienting out constants. Put
$$
         \beta(s)=
         \left.(\partial_{x^1}\partial_{y^2}-\partial_{x^2}\partial_{y^1})
                                      B(x,y)\right|_{x=y=s}.
$$
This is a closed $A$-valued cochain since the bracket is equivariant and kills the difference and the discarded terms. Its projection to $L$ is exact by the **order-one equation** for the operator, using the product rule preceding (1). The pairing here sends $(f\otimes g-g\otimes f)/2$ to $\{f,g\}$. The vanishing $H^5(L)_{W-2}=0$ gives $\beta=d\gamma$ with values in $A$.

Let $\tau^i=X^i(0)$ and $b_i=(\partial_{y^i}B)(0,0)$. Differentiate the equation for $B$ once at zero. With $i,j$ the two planar component labels this gives
$$
 \begin{aligned}
 (\partial_i a)(0)
  &=Q_P b_i+(\partial_iX^j)(0)b_j
           +\tau^j(\partial_{x^j}\partial_{y^i}
                              +\partial_{y^j}\partial_{y^i})B(0,0),\\
 (da)(0)&=Q_P a(0)+\tau^i(\partial_i a)(0)\\
        &=Q_P\big(a(0)-\tau^i b_i\big)-\tau^1\tau^2\beta(0).
 \end{aligned}
$$
Here $Q_P\tau^j=-\tau^i(\partial_i X^j)(0)$. The last product is $Q_P(\tau^1\tau^2\gamma(0))$, since the translation area is closed by zero divergence and the extra transport term repeats a translation. Thus a scalar change of $a$ makes $da=0$ without changing the difference. By (5) write $a=dc$. Subtract $c(y)-c(x)$ from $B$ and apply (3). Lift a primitive to a pure order-two operator of degree two and subtract its commutator with $Q_P$. What remains modulo the discarded terms has order at most one. The first line of (1) now proves the second.

## Bounds under composition

For the [first two Moyal derivations](plane-transfer.md#restriction-to-a-plane-with-fixed-linear-background), the term of perturbative order $i=1,2$ differentiates a Hamiltonian $2i+1$ times in its bracket. In a commutator with a discarded operator, action on either output lowers diagonal vanishing by at most $2i+1\le4i$. Contraction of both outputs uses $4i+2$ derivatives at the diagonal and vanishes for the cutoffs used here. Hence the resulting commutator is discarded at bound $b-4i$ when the new weight is among $8,12,16$.

On a relative plane cochain of degree nine and weight $w$, the seven untouched slots have weight at least $5-2=3$ since there are at most two translations and no quadratics. The two differentiated slots then have total polynomial degree at most $w+1$. Every discarded operator therefore vanishes on this cochain if $b\ge w+1$.

For use at smaller weights, scalar absolute cohomology at $2,4,6$ vanishes by [the scalar ranks](toric.log). At weight zero the relative words are the unit and the two translations with two cubics. The latter line is generated by the second curvature polynomial. On $p,q,p^3,q^3$ the pair of quadratic brackets $3q^2,-3p^2$ has nonzero trace pairing and the other pairings vanish. The linear degree-three transgression therefore leaves only degrees zero and seven in absolute cohomology. By the same exact sequence for $A$, plane **derivations** of degrees $-1$ through $3$ have zero cohomology at weight six and at weight two except possibly degree two. At six use the positive ranks at four in [the replay](plane-pair.log), with no positive-weight scalar of degree zero. At two the stabilizer weight is zero, with its degree-three linear class. Derivation degree $-1$ vanishes because the center of $L$ is zero.

Run `python3 -IB plane-pair.py | cmp - plane-pair.log` for the [rank checks](plane-pair.py), using the compiler and BLAS settings of [the scalar calculation](../planar-chains.md#the-higher-boundaries).
