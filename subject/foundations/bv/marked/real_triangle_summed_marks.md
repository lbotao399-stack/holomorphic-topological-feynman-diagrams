# Summed real-derivative heat marks on the mixed triangle

Use the normalization, fixed positive heat-time ratios, and
Hadamard finite-part convention of
[the selected-mark calculation](real_triangle_contact.md).
Choose the same **fixed original edge** \(x\) for the one real
derivative acting on its propagator (or on its heat kernel if
that edge receives the heat mark). This time sum all three
possible heat-mark positions with exterior differentiation signs.
Let
\[
 F(p,q)=\delta_{p=0}\operatorname{fp}\frac{\bar z_q}{|q|^6}.
\]
In the real relative orientation of the preceding notes the
summed distributional limit is the nonzero distribution
\[
 \boxed{\displaystyle
  \frac{\pi^{5/2}}2
   \left[F(x,y)+F(y,x)-F(x-y,x)\right].}
 \tag{1}
\]
In particular the divergent total-diagonal derivatives of delta
cancel exactly between the oriented marks. No local total-diagonal
subtraction for this graph sum has been made.
The formula does not include a gauge-theory sum over vertices,
interaction monomials, or other graph types.

## A real derivative on the other edge in a marked chart

In a chart where \(x'\) is the heat-marked displacement, put
the unmarked differentiated edge on \(y'\), and temporarily drop
primes. With \(K=\pi^{5/2}/2\),
\(J=u_y\bar z_x-u_x\bar z_y\), this chart has density
\[
 \widetilde D_a =
 K G_a^{(3)}(x) R_{ca}(|x-y|)
   \left[(\bar z_x-\bar z_y)R_{ba}(|y|)
                 +J\,\partial_{u_y}R_{ba}(|y|)\right].
 \tag{2}
\]
The derivative here is on the single \(y\)-edge, not on the other
edge that also depends on \(y\). In particular differentiating the
explicit forms produces \(\bar z_x-\bar z_y\), not \(\bar z_x\).
Then, with \(c_a=4\pi^3/[3\sqrt{a(1+b+c)}]\),
\[
 \widetilde D_a-c_a\partial_{z_y}\delta_{x=y=0}
    \ \longrightarrow\ -K F(x,y).
 \tag{3}
\]

One verification uses the same Gaussian tests as for the selected
mark. For a test with exponent
\(A|x|^2+B|y|^2+C|x-y|^2\) denote by \(P_a(A,B,C)\) the
positive \(|J|^2\) Gaussian pairing after removing the
numerator \(J\) from the undecorated marked density.
With original Schwinger parameters \(U,V\) its per-real-coordinate
precision matrix is
\[
 M=\begin{pmatrix}A+(4a)^{-1}+C+V&-C-V\\
                  -C-V&B+U+C+V\end{pmatrix}.
\]
The test \(z_x\) in (2) contributes \(B P_a\):
the first term gives \(B+U\) and the radial derivative gives
\(-U\), after the common determinant factor has been removed.
The test \(z_y\) contributes \(-(A+(4a)^{-1}) P_a\);
its radial-derivative Wick contraction is zero.
For \(A=B=1,C=0\), the previous exact Schwinger result gives
\(P_a=O(\sqrt a)\) and
\(P_a/(4a)=c_a-4\pi^4/3+o(1)\).
This proves (3) on the only two candidate linear jets and
shows that its finite sign is opposite to that of the previous
mark. As there, rotation and real reflection eliminate every
other Taylor jet through degree two on tests times the
Gaussian bump.

For an order-three remainder one can prove (3) directly.
On \(|y|\lesssim|x|\), rescale \(x,y\) by \(\sqrt a\).
With the fixed positive width ratios, the differentiated edge
has bound \(C(|y|+\sqrt a)^{-3}\) and the other one has bound
\(C(|x-y|+\sqrt a)^{-2}\). After the order-three test
and the \(y\)-volume this gives \(O(\sqrt a)\) against the
normalized Gaussian. On \(|y|\gtrsim|x|\), take the cutoff
so that \(|x-y|\gtrsim|y|\). The explicit term
\(-\bar z_y R_{ba} R_{ca}\) in (2) tends to the indicated
ordinary integral against the order-three remainder by dominated
convergence (local majorant \(C|y|^{-2}\)).
The other terms carry \(|x|\) from either \(J\) or \(\bar z_x\)
and are bounded by \(C|x||y|^{-3}\) there after test insertion,
giving \(O(\sqrt a(1+|\log a|))\).
The Gaussian-calibrated first jet and these remainders establish (3).

## Oriented combination

Write the three original terms as
\(d'P_x\wedge P_y\wedge P_{x-y}\),
\(-P_x\wedge d'P_y\wedge P_{x-y}\), and
\(P_x\wedge P_y\wedge d'P_{x-y}\), with the common
\(dz_x\wedge dz_y\), and insert the derivative on the original
\(x\)-factor in each term.
For the second term use \((x',y')=(y,x)\). Exchanging the
holomorphic volume factors removes the explicit product-rule
sign, but the relative **real** orientation has determinant
\(-1\) (three real coordinates per vector). It therefore
contributes **minus** (2) in those coordinates.
For the third use \((x',y')=(x-y,x)\), whose relative holomorphic
and real orientation determinants are both \(+1\); the second
unmarked difference reverses sign as a vector, but \(P(-p)=P(p)\)
as a pulled-back form, so this term contributes **plus** (2).

With actual positive heat times \(a_x,a_y,a_{x-y}\), the
divergence magnitude of each chart is
\(4\pi^3/(3\sqrt{a_x+a_y+a_{x-y}})\), independently of which
edge is marked. Acting on a test in the original coordinates,
their first-jet signs and directions are
\[
 +\partial_{z_y},\qquad +\partial_{z_x},\qquad
   -(\partial_{z_x}+\partial_{z_y}).
\]
They sum to zero. Combining (3) and the corresponding selected-mark
limit proves (1). The three partial diagonals away from their
intersection are distinct, so the resulting distribution cannot
vanish.

## Replay

Run `python subject/foundations/bv/marked/verify_real_triangle_summed_marks.py`.
It checks the real relative orientation and the first-jet cancellation
exactly, as well as the Wick coefficients for a generic positive
Gaussian matrix. An independent Schwinger calculation of the
complete finite-time sum at three positive aspect ratios pairs it with
\(z_y e^{-A|x|^2-B|y|^2-C|x-y|^2}\), \(A=1,B=2,C=4\).
The limit predicted by (1) is
\(-4\pi^4(\sqrt{B+C}-\sqrt{A+B})/3\), which is nonzero.
