# The constant top polyvector on the exceptional pair

Let $B_0$ be the scalar dual to the primary rank-five polyvector. It is odd, holomorphically constant, of weight zero and length $-1$. No closed propagator ends on it. Every invariant first disk on $B_0$ extends the [fifth-order solution](order5.md), preserving its full restriction to $B_0=0$. The construction works at any order through which the solution on the vector and trivector is known.

## The sextic

The disk has six gauge slots and five derivatives. On conserved momenta each nonzero determinant uses five different slots. The determinant of any five, with the sign of the omitted slot, is alternating in all six. The slots are odd, so the colour of the disk is symmetric.

Use the [Cartan coordinates](fourth.md#two-cartan-tests) of one factor. Rotation-root reflections allow permutations and even sign changes. Through degree six all exponents are therefore even. Write $p_j$ for the sum of the $j$th powers of the eight coordinates. Reflection in the half-root with all signs positive subtracts one fourth of their sum from each coordinate. It preserves $p_2$. At $e_1$ and $e_1+e_2$ the differences in $(p_2p_4,p_6)$ give
$$
 \begin{pmatrix}-21/32&-105/128\\-3&-15/8\end{pmatrix},
 \qquad \det=-315/256 .
$$
Thus the only degree-six invariant is a multiple of $p_2^3$, and the only quartic a multiple of $p_2^2$. Restriction is injective by density of the regular semisimple elements. With $a_i=B_i(X_i,X_i)/2$ for a colour $X_i$ of factor $i$, the pair has four sextics, the cubics in $a_1,a_2$.

Use the [currents and actual disk constants](columns.md#passing-to-the-integrated-equation)
$$
 D_i=\tfrac12 B_i(dA_i\wedge dA_i),\quad
 P=D_1+D_2,\quad R=D_1-D_2,\quad
 \delta b=\lambda P,\qquad \delta B_\mu=\tau(P^2+3R^2).
$$
Here $b=B_\eta$ and $B_\mu$ are the odd closed two-form and four-form. In colour polynomials $P,R$ denote the corresponding quadratic forms. For a symmetric invariant tensor $T$ of degree $r+1$ write $J_r(T)=T(A,dA,\ldots,dA)$ with $r$ differentiated slots, in coefficient order. Then $dJ_r(T)=T(dA,\ldots,dA)$. With $Q_0 A=A^2$ and coefficientwise exterior differentiation, invariance gives
$$
 \begin{aligned}
 rT(A,[A,dA],(dA)^{r-1})&=2T(A^2,(dA)^r),\\
 Q_0 J_r(T)&=-T(A^2,(dA)^r)\\
   &=-\frac{r}{r+2}\,dT(A,A^2,(dA)^{r-1}).
 \end{aligned}
$$
Indeed $d(A^2)=[A,dA]$ with the coefficient sign, and moving the first $dA$ past $A^2$ gives a plus. [Cyclic sign check](review/degree5/sign.log).

For a quadratic $L$ and quartic $T$, the symmetric product gives
$$
   J_5(LT)=\tfrac26 J_1(L)\wedge dJ_3(T)
              +\tfrac46 dJ_1(L)\wedge J_3(T).
$$
The two unweighted terms have equal integrals against $B_0$ by the derivative of $J_1(L)\wedge J_3(T)$. Every exchange-even sextic is $PT$ for an exchange-even quartic $T$. Even without exchange symmetry every sextic has the form $PT+cR^3$ for a scalar $c$. Use
$$
           PT+cR^3=P(T-cPR/3)+\tfrac c3 R(P^2+3R^2).
$$
The following even density defines an integrated generator of weight five and length four,
$$
 G=-\int B_0\left[
       \lambda^{-1} b\wedge J_3(T-cPR/3)
          +\frac{c}{3\tau}B_\mu\wedge J_1(R)\right].
$$
Both $Q_0$ terms integrate to zero by closedness. The odd left variation of the second slot passes $B_0$ with a minus sign. Hence
$$
              (Q_0+\delta)G=\int B_0 J_5(PT+cR^3).
$$
The coefficient of the disk is included in its sextic tensor. Taking $c=0$ gives the exchange-symmetric result.

## The correction at higher orders

Let $I$ be the interaction independent of $B_0$, $\mathcal O(I)$ its integrated curvature and $\mathbf Q_I$ the [sum of contacts with one distinguished input](../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation), here integrated as well. Use
$$
                           I'=I+\mathbf Q_I G.
$$
The correction has odd density. Every term with two distinguished generators has two copies of the same constant odd scalar in the local product, hence vanishes. The linear term in the curvature is the marked operation, with its factorial supplied by the choices of the marked position. In dimension five the signed quadratic identity gives
$$
 \mathcal O(I')=\mathcal O(I)+\mathbf Q_I^2G
                =\mathcal O(I)+\{\mathcal O(I),G\}_I .
$$
This uses the forward identity with the [endpoint derivatives](third.md#the-three-loop-obstruction), with no inverse divergence.

Here is an order check that also applies to unrestricted descendants. Count $G$ at order one. For sites of orders $n_i$, loop number $l$ and $c_{\rm cl}$ internal closed edges, the output order is
$$
 n=\sum_{\substack{i\\\mathrm{sites}}} n_i+l-c_{\rm cl},
 \qquad 6c_{\rm cl}\le 5\sum_{\substack{i\\\mathrm{sites}}} n_i .
$$
The inequality counts form weights two and four on each contracted pair. In particular $l\le n$. Fix a site $i$ and let $m_j$ count only contractible closed flags of each other site. Sites $j$ with $m_j>n_j$ have $n_j\ge2$ because the order-zero and order-one terms are fixed and $G$ has one such flag. If there are $h$ of these sites, the graph induced on them and $i$ has at most $l+h$ edges. Every other closed edge uses a flag of a remaining site. Consequently
$$
 n-n_i\ \ge\
  \sum_{\substack{j\ne i\\m_j>n_j}}(n_j-1)
     +\sum_{\substack{j\ne i\\m_j\le n_j}}(n_j-m_j)\ \ge\ h .
$$
For $h=0$ there is no self-edge at $i$, which gives $n-n_i\ge l$. In the curvature identity take $i$ to be the curvature site. An unresolved higher order cannot enter. In the correction take $i$ to be $G$. Only $Q_0G$ and the closed sewing to a first disk occur at order one.

At higher orders the gauge slots of the correction can all be differentiated. When a gauge flag on $G$ is internal, use it as the spectator of $J_r$ by parts, since $B_0 b$ and $B_0 B_\mu$ are closed. This always applies in a nonzero loop contact, since a single incident edge would be a bridge. In the tree with only the closed flag internal on $G$, divergence differentiates $J_r$. The opposite higher vertex already has differentiated gauge slots. For the remaining sites use the [zero-momentum and simultaneous positivity test](third.md#the-three-loop-obstruction). The bound on possible positive total-momentum homology is unchanged by a constant scalar. This proves existence without a vanishing assertion about the cohomology one length above the [order-five obstruction](order5.md).

Run `python3 -IB review/degree5/sign.py | cmp - review/degree5/sign.log` for the reflection and the three trace identities.
