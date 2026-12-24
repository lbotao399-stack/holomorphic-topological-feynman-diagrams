# Polynomial endpoint imbalance reduces to screened tetrahedron pairs

Use the graph, edge order and exact position-projective normalization of [weighted three-point factorization](WEIGHTED_SEPARATOR.md). Let \(\delta_v=2q-\sum_{e\ni v}\alpha_e\) for \(v=0,1\). This section gives a finite rational reduction for **arbitrary nonnegative integral deficits** whenever every surviving output graph meets the stated positivity and convergence checks. It is not a proof that these checks hold on the whole deficit orthant. It subsumes the [one-unit](ONE_UNIT.md) reduction.

## Finite angular contraction

Invert around right vertex 5. The position exponents at the two integration vertices are \(2q+\delta_0,2q+\delta_1\); the transformation therefore leaves precisely the numerator \(|y_0|^{2\delta_0}|y_1|^{2\delta_1}\). Set \(d=|y_4-y_3|^2\), \(U=(y_4-y_3)/\sqrt d\), \(W=y_3/\sqrt d\), and \(Z_v=(y_v-y_3)/\sqrt d\) for \(v=0,1\). The two anchors are now 0 and \(U\), with \(|U|=1\). Let
\[
 r=|W|^2,\quad t=|W+U|^2,\quad p=(t-r-1)/2=W\cdot U,\quad 
 L_v=(X_v+1-Y_v)/2=Z_v\cdot U
\]
where \(X_v=|Z_v|^2,\ Y_v=|Z_v-U|^2,\ C=|Z_0-Z_1|^2\). Write
\[
 G_{vv}=X_v-L_v^2,\qquad G_{01}=G_{10}=(X_0+X_1-C)/2-L_0L_1,\qquad
 D_v=X_v+r+2pL_v.
\]
Thus \(G\) is the Gram matrix of the transverse projections of \(Z_0,Z_1\). Average the two numerator factors over simultaneous \(O(2q-1)\) rotations fixing the anchor axis. The position denominators and measure are rotationally invariant. For \(a+b=2m\), the averaged monomial of the two transverse linear forms is
\[
 \left\langle(W^\perp\cdot RZ_0^\perp)^a(W^\perp\cdot RZ_1^\perp)^b\right\rangle
 =\frac{(r-p^2)^m}{(2q-1)(2q+1)\cdots(2q+2m-3)}
 \sum_{\text{pairings of }a\;0\text{ and }b\;1\text{ slots}}
 \prod_{\{u,v\}\text{ paired}}G_{uv}.
\]
Odd total degree gives zero; the empty moment is one. The formula follows by writing a standard Gaussian in dimension \(2q-1\) as length times an independent uniform direction, applying Gaussian Wick pairing, then dividing by the \(2m\)-th radial moment. Expand \((D_0+2W^\perp\cdot RZ_0^\perp)^{\delta_0}(D_1+2W^\perp\cdot RZ_1^\perp)^{\delta_1}\) and apply this finite rule. The result is a rational polynomial in \(r,t,C,X_0,Y_0,X_1,Y_1\).

## Scalar degree changes

Let \(w_i=b_{0i}+b_{1i}\), \(i=3,4,5\), and set \(h=2q+\delta_0+\delta_1-b_{01}-w_5\). For each monomial \(c\,r^i t^j(C,X_0,Y_0,X_1,Y_1)^\nu\) in the polynomial, the dimensionless inner integral is the position tetrahedron \(A\) with five old powers
\[
 (b_{01},b_{03},b_{04},b_{13},b_{14})-\nu,
\]
and dummy edge \(34\) of power \(q-h+|\nu|\). Both anchors remain at unit separation, so the dummy edge contributes identically one. The power \(h\) comes from the measure of two position variables after removing the edge factors touching vertex 5. The imbalance numerator scales as \(d^{\delta_0+\delta_1}\) before removing the common scale.

Return to the original right vertices. If \(v_{ij}=|x_i-x_j|^2\) then \(d=v_{34}/(v_{35}v_{45})\), \(r=(v_{35}d)^{-1}\) and \(t=(v_{45}d)^{-1}\). The outer tetrahedron \(B\)'s triangle position weights in order \(34,35,45\) are therefore
\[
 h',\qquad w_3-h'+i,\qquad w_4-h'+j,\qquad
 h'=h-\delta_0-\delta_1+i+j .
\]
The other three \(B\) powers, on \(23,24,25\), are unchanged. Both tetrahedra have total position exponent \(3q\). Therefore the monomial contributes \(c J_A J_B\). Add exact coefficients for duplicate \((A,B)\) pairs before testing them. For every nonzero pair require \(0<b'_e<q\) for both graphs and strict positive Schwinger power count on every proper nonempty edge subset. Then the finite sum equals \(J_G\), each separate Schwinger integral exists absolutely, and no regulator or subtraction of divergent terms is used. These checks justify the averaging and integration: on fixed exterior anchors the original density and its angular average are positive and nonnegative integration commutes with rotational averaging; after polynomial expansion the screened absolute integrability permits a finite sum. Cases where even one nonzero pair fails either test are not evaluated by the present proof. The final value is always in \(\mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(3)^2\) by the exact integer-index tetrahedron evaluation.

## An arithmetic pairing at \(q=4\)

The replay screens and evaluates these two exact examples in the fixed edge order \((01,03,13,23,04,05,14,15,24,25)\).

| Deficits | Original powers | Number of nonzero tetrahedron pairs | Exact scalar period |
| --- | --- | ---: | --- |
| \((2,0)\) | \((1,1,3,1,1,3,3,1,3,3)\) | 36 | \(16\zeta(3)^2/525+11\zeta(3)/3150+1787/151200\) |
| \((1,1)\) | \((1,2,2,1,2,2,2,2,3,3)\) | 60 | \(-16\zeta(3)^2/525+503\zeta(3)/6300-28673/604800\) |

Their sum is \(\zeta(3)/12-41/1152\), so it is irrational by [Apéry's theorem](https://www.numdam.org/item/AST_1979__61__11_0/). At least one of the two individual graph periods is therefore irrational. No claim is made for the individual arithmetic, for \(\zeta(3)^2\), or for \(\zeta(5)\). This is an exact coefficient cancellation, not integer-relation fitting. Both input graphs have every trivalent star sum strictly above \(q\), and both have total endpoint deficit 2, so neither earlier slice nor the one-unit reduction covers them.

At fixed anchors and endpoint labels the screened counts are:

| Pole order | \((1,0)\) | \((2,0)\) | \((1,1)\) | \((3,0)\) | \((2,1)\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 3 | 0 | 0 | 0 | 0 |
| 4 | 101 | 6 | 6 | 0 | 0 |
| 5 | 999 | 173 | 232 | 10 | 10 |

The q=3 one-unit witness also replays identically. Run python3 verify_moments.py with SymPy and companion verify_weighted.py.
