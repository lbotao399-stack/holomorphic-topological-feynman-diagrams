# A forced three-trivector interaction on the exceptional pair

Use the [eight-gauge calculation](eight.md). Keep odd coefficient variables on the left, with ordinary form indices in a separate exterior algebra. The two-form $b=B_\eta$ dual to the trivector is odd. The two-form currents are even, with
$$
  D_i=\tfrac12 B_i(dA\wedge dA),\qquad P=D_1+D_2,\qquad R=D_1-D_2 .
$$
Here $d$ is holomorphic exterior differentiation and $B_i$ is the invariant metric of factor $i$. The coefficient on ordered waves of momenta $p,p'$ and colours $X,X'$ in $D_i$ is $B_i(X,X')p\wedge p'$. All these currents are closed. They are annihilated by the gauge differential by invariance.

Use the [Hamiltonian convention](../README.md#signed-primary-bv-sewing) $Q_0 A=+A^2$ for the positive gauge cubic. Thus $Q_0$ on pure open coefficient functions is the negative of the ordinary Chevalley–Eilenberg differential $d_{\rm CE}$ in [the three rows](eight.md#three-seven-gauge-preimages). Write $\lambda,\kappa$ for the actual disk factors. The two-gauge variation is $\delta b=\lambda P$. The ordered linear disk on $(b,X_1,X_2,X_3,X_4)$ is
$$
              \kappa F_4(X_1,X_2,X_3,X_4)
               \operatorname{vol}(b\wedge p_2\wedge p_3\wedge p_4),
$$
where $F_4$ is the symmetric polarization of [the exceptional quartic](eight.md#graphs-and-the-quartic-colour-tensor) and $\operatorname{vol}$ takes the coefficient of the given holomorphic volume form.

The reduced one-loop units divide the physical heat answer by $-1/(2\pi i)^5$. The pure gauge heat coefficient is then $+C_6/2$ for the sixth adjoint trace $C_6$, with physical coefficient $-C_6/(2(2\pi i)^5)$. On six waves, insertion of $\delta b$ at the first pair replaces the disk determinant by
$$
           \det(p_0,p_1,p_3,p_4,p_5)=-\det(p_0,p_1,p_2,p_3,p_4).
$$
All fifteen unordered pairs have this sign after exterior reordering. As $C_6=15BF_4$ on identical colours, cancellation requires $\lambda\kappa=1/2$ in the reduced equation. This specifies only the product.

## Two external trivectors

For an even two-form $D$ let $U(b,D)$ be the vector dual by volume to $b\wedge D$, so that $p(U(b,D))=\operatorname{vol}(b\wedge D\wedge p)$. Put $U_D=U(b,D)$. Vary the four-gauge disk in its first open slot. The left derivative passes the odd $b$. On the three remaining labelled inputs, the metric pair in $F_4$ has coefficient $1/12$ for the same factor as the differentiated slot and $-1/24$ for the other factor. Hence the open gradients in the two Lie algebras are
$$
              J_{1,2}=-\frac{\kappa}{48}
                       (U_P\mathbin{\pm}3U_R)^a\partial_a A_{1,2}.
$$
Indeed $P+3R=4D_1-2D_2$ and $P-3R=4D_2-2D_1$. The three placements of the unpaired gauge input are exactly the terms of each product on polarization.

The half-bracket of the disk with itself gives
$$
 \tfrac12 B(J,J)=-\frac{\kappa^2}{4608}
   \big(P(U_P,U_P)+9P(U_R,U_R)+6R(U_P,U_R)\big).
$$
The minus comes from moving the second odd vector past the first odd gauge derivative. In this formula the vector arguments are in displayed coefficient order, so exchanging two odd vectors in a two-form gives a plus.

For ordinary two-forms $A',B',C'$ the polarized Pfaffian identity in dimension five reads
$$
 A'(U(B',C'),\cdot)+B'(U(C',A'),\cdot)+C'(U(A',B'),\cdot)=0 .
$$
It follows by contracting a vector into the vanishing exterior cube of a two-form, then polarizing. With one odd and two even entries the same order applies. In particular
$$
\begin{aligned}
 \lambda^{-1}\delta\big[b(U_D,U_D)\big]
 &=P(U_D,U_D)-2b(U(P,D),U_D)\\
 &=3P(U_D,U_D)+2D(U_P,U_D).
\end{aligned}
$$
At $D=P$ the multiplier is five. Therefore add the local interaction
$$
 \boxed{\displaystyle
      \frac{\kappa^2}{4608\lambda}\int
       \left(\frac15 b(U_P,U_P)+3 b(U_R,U_R)\right) .}
$$
Its three $b$ slots and four differentiated gauge slots have length seven and weight ten. Its gauge variation vanishes. Its closed variation cancels the entire half-bracket as a polynomial, before any Cartan restriction.

## A test forcing a nonzero correction

Use three mutually orthogonal Cartan colours, each repeated twice in order, with squared norms $1$ in the first factor and $t$ in the second, $t^2-t+1=0$. Such colours exist over the complex numbers. Thus $D_2=tD_1$. The independent pairs allow six alternating gauge waves. The quartic disk variation of the vector field vanishes because $D_1^2-D_1D_2+D_2^2=0$. Take the coordinate covectors $e^i$ and choose
$$
\begin{aligned}
(p_0,\ldots,p_5)&=(e^1,e^2,e^3,e^4,e^5,e^1),\\
 q&=e^2,\qquad q'=-2e^1-2e^2-e^3-e^4-e^5,\\
 b_1&=q\wedge e^3,\qquad b_2=q'\wedge e^4 .
\end{aligned}
$$
The total momentum is zero and each two-form is closed on its wave. The coefficient of $D_1(U_{D_1},U_{D_1})$ on these two closed and six gauge waves is $-2$. The parenthesis in the half-bracket has scalar multiplier
$$
          (1+t)\big((1+t)^2+15(1-t)^2\big)=-12t(1+t).
$$
The half-bracket evaluates to $\kappa^2(1-2t)/192\ne0$.

To see what can cancel this, every internal closed edge removes one vector and one trivector. A cubic vertex has excess of trivectors over vectors at most zero. The two-loop eight-input graphs are cubic. A one-loop graph has one quintic, whose excess is at most two by the derivative bound. Excess two would require $\eta^2 A^3$, zero as in [the graph inventory](eight.md#graphs-and-the-quartic-colour-tensor), or $\mu\eta^3 A$, which has no invariant linear colour. Thus the contribution is a tree. In the two-quintic case the other possible term uses $\mu\eta^2 A^2$ against $\eta A^4$ through a closed edge. It is zero on this test by the vanishing quartic variation. In the cubic-septic case an ordinary gauge boundary vanishes on the commuting inputs. The only remaining possibility is the two-gauge variation of an $\eta^3 A^4$ term. This forces a nonzero contribution in this sector. It does not fix a unique representative.

## One external trivector

Denote by $W$ the integer-weight [trivector hexagon](../README.md#one-external-primary-closed-field), with $F_4$ in place of the defining quartic trace. In the term pairing the two internal endpoints with each other the adjoint action gives a cyclic trace on the five gauge cubics. Summing its five cyclic rotations replaces the weighted momentum by $15(p_0+\cdots+p_4)$. This lies in the span of the closed momentum and the two spectator momenta, giving zero by transversality. The other two pairings are equal and have all colours in a single simple factor. With $w=5p_0+4p_1+3p_2+2p_3+p_4$, the result is
$$
  W=\tfrac16\operatorname{Alt}_7
     \det(p_0,\ldots,p_4)\,
     \operatorname{vol}(b\wedge p_5\wedge p_6\wedge w)\,
     B\big(X_6,[X_4,[X_3,[X_2,[X_1,[X_0,X_5]]]]]\big).
$$
The reduced ordered heat sign gives $-1/120$. With the odd closed coefficient first the Wick sign is positive. The disk with its two external and then its two internal gauge slots evaluates to minus the first three momenta in its alternating tensor by conservation. The arriving current is $-w/6$ modulo the three external momenta at this disk. Finally divide by two for the two external slots and two for reflection. The wheel is $-\kappa W/2880$ in reduced units.

For the closed-linear $H$ of [the eight-input lift](eight.md#graphs-and-the-quartic-colour-tensor), the polynomial identity is
$$
                  d_{\rm CE}H=-6W
$$
with the closed slot held fixed. [signed.py](signed.py) expands the commutators in a cyclic trace, compares the coefficient of the ordered word and hence all words by alternation. This is sufficient since $B$ is a multiple of an adjoint trace. Set $p_0,\ldots,p_4$ to a coordinate basis and keep $p_5,p_6$ and the potential $v$ of $b=q\wedge v$ arbitrary, with $q=-\sum_{\substack{i=0,\ldots,6\\\mathrm{gauge\ slots}}}p_i$. All 210 nonzero monomial coefficients agree. At nonzero $q$ the potentials cover every closed form. The identity extends to zero momentum by taking decomposable $b$ fixed as $q$ tends to zero on one of its factors and using linearity.

In the Hamiltonian convention the action uses the **positive** pure-open preimage of [the three rows](eight.md#three-seven-gauge-preimages) and $-H/(34560\lambda)$. The change of sign on the pure-open term converts from the ordinary Chevalley–Eilenberg differential. Since $b$ is first and odd, $Q_0H=d_{\rm CE}H$ on the gauge coefficients. The variation of the closed-linear term is therefore
$$
        -\frac{d_{\rm CE}H}{34560\lambda}
          =\frac{W}{5760\lambda}=\frac{\kappa W}{2880}.
$$
The original eight-gauge cancellation is preserved. Equivalently, once the other projections vanish, any residual one-trivector term supported on a single factor is detected by sewing a pair in the opposite factor. At fixed nonzero total momentum $q$ the resulting forms span $q\wedge v$.

## Vector projections at this order

The single-vector, five-gauge hexagon vanishes by the same five cyclic rotations, since its vector annihilates its own momentum. The two-vector, two-gauge tree is the identity $[\mathcal L_X,\mathcal L_Y]A=\mathcal L_{[X,Y]} A$ on gauge functions, for divergence-free $X,Y$. For one vector, one trivector and four gauge inputs the two sewings are the Lie derivative of the linear disk. Indeed $\mathcal L_X$ commutes with $d$, differentiates the product and preserves the fixed volume. Its integral vanishes. These are the standard cubic action and the $\eta\mu^2$ bracket of [Costello–Williams (38)–(43)](https://arxiv.org/pdf/2110.14616v1#page=12). In this representative take the separate $\mu\eta^2 A^2$ correction zero. The three-trivector interaction has no vector slot and cannot change either vector identity or the pure gauge primitive.

Run `python3 -IB pfaffian.py | cmp - pfaffian.log` and `python3 -IB signed.py | cmp - signed.log` with SymPy. [Polarization checks](pfaffian.log) and [signed descent](signed.log).

Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
