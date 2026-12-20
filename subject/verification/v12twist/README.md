# LLC component and spinor checks

Independent AI verification against [LLC](../../../sources/LLC_main.tex). The line numbers below refer to the source identified by the SHA-256 in [the log](checks.log). Weinberg equation numbers refer to *The Quantum Theory of Fields*, volumes I and III.

| MAP row | Result | Scope |
|---|---|---|
| A55 | Qualified | All four ratios follow from the primed coordinates and gauge transformations. The literal Weinberg scalar variation differs. |
| A56 | Reproduced | Oriented Jacobian and Euclidean norm. |
| A57 | Disagreement | With the printed component antibracket, the degree-one and degree-two free variations have opposite relative signs. |
| A58 | Reproduced | Left derivatives of the supplied combined generator. |
| A59 | Reproduced | Conversion of the four given expansions and independent field-strength expansion. |
| A60 | Reproduced | Restriction of all three degrees and the total derivative. |
| A61 | Qualified | The LLC antifield equations give both completions. The literal Weinberg Yukawa sign differs. |
| A62 | Reproduced | All symmetrized jet orders given the stated projection. |
| A63 | Reproduced | Ordered transfers with the LLC antifield equations as input. |
| A67 | Qualified | Both signed contractions and Green identity for the stripped form kernel. |
| B114 | Reproduced | Generator coefficient given the LLC projector. |
| B115 | Reproduced | Integrated coefficients modulo spacetime boundary terms. |

From this directory with SymPy 1.14, run

~~~sh
python3 -B spinor.py
python3 -B bv.py
python3 -B transfer.py
~~~

Concatenated stdout is [checks.log](checks.log). Assertions test the stated discrepancies as well as the equalities.

## A56. Frame and orientation

LLC 143–149, 1080, 1248–1251. In the chiral blocks of Weinberg (5.4.17), (5.4.28), the upper-right and lower-left blocks of $\gamma^\mu$ are $-i\sigma^\mu$ and $-i\bar\sigma^\mu$ with $\sigma^\mu=(1,\vec\sigma)$, $\bar\sigma^\mu=(1,-\vec\sigma)$ and $\vec\sigma$ the Pauli matrices. The raised dotted-first matrix printed as $\sigma^\mu$ in Chapter 26 is $-\bar\sigma^\mu$ in these names. For $x^0=ix_E^0$, lowering the Lorentz index with signature $(-,+,+,+)$ gives

$$
(x^{a\dot a})=
\begin{pmatrix}
-ix_E^0-x_E^3&-x_E^1-ix_E^2\\
-x_E^1+ix_E^2&-ix_E^0+x_E^3
\end{pmatrix}.
$$

$$
\begin{aligned}
x^-{}_{\dot a}x^{+\dot a}&=-\det(x^{a\dot a})=\delta_{\mu\nu}x_E^\mu x_E^\nu,\\
\partial_{a\dot a}x^{b\dot b}&=-2\delta_a{}^b\delta_{\dot a}{}^{\dot b},\\
\frac{\Omega\wedge dx^{-\dot+}\wedge dx^{-\dot-}}{d^4x_E}
&=2\det\begin{pmatrix}
-i&0&0&-1\\
0&-1&-i&0\\
0&-1&i&0\\
-i&0&0&1
\end{pmatrix}=-8.
\end{aligned}
$$

## A55. Doublets and component identification

LLC 1082–1089, 1114–1155, 1176–1201. Compare the coefficients of $\nabla_{+\dot a}c_{\rm gh}$, $gC^A{}_{BC}c_{\rm gh}^B\lambda_+^C$, $gc_{\rm gh}^At_A\phi$ and $gc_{\rm gh}^At_A\psi_+$ in $su$ and in the primed coordinates, as formal identities in the gauge coupling. For a trivial representation only the continuation of the universal identity applies.

$$
\left(\frac1{-1/2},\frac{-1}{1},
\frac{i}{-1/\sqrt2},\frac{i}{1/\sqrt2}\right)
=(-2,-1,-i\sqrt2,i\sqrt2).
$$

The right derivative of $av u^\ddagger$ gives $(S,u)=av$ and $(S,v^\ddagger)=-(-1)^{|v|}au^\ddagger=(-1)^{|u|}au^\ddagger$, where $|u|$ is parity. This fixes the ratios if the given coordinates are doublets.

For an independent check, use the literal Majorana column $(\psi_a,-\bar\psi^{\dot a})^{\rm T}$ of Weinberg (26.1.20), likewise for $\lambda$ and $\theta$. The matrix $e=i\sigma^2$ has $e_{12}=1$ in numerical matrix notation. Complexifying the parameter and retaining only $\alpha_+$ gives $\bar\alpha=(0,\alpha_+,0,0)$ by (26.A.4). In (26.1.18), $Q_-$ acts by $i$ times the left coefficient of $\alpha_+$ in the variation. Equations (27.8.3–4) give

$$
\begin{aligned}
Q_-V_{+\dot a}
&=-\sigma^\mu_{+\dot a}\sigma_{\mu,-\dot b}\bar\lambda^{\dot b}
=-2\bar\lambda_{\dot a},\\
Q_-\lambda_+
&=-D+\frac i2\sigma^\mu_{+\dot a}\bar\sigma^{\nu\dot a+}f_{\mu\nu}
=-D+if_{+-},\\
Q_-\phi&=+i\sqrt2\,\psi_-,&
Q_-\psi_+&=+i\sqrt2\,\mathcal F.
\end{aligned}
$$

LLC requires $Q_-\phi=-i\sqrt2\,\psi_-$. The two matter coefficients from (27.8.4) have equal signs, so a common phase of the supercharge cannot give the printed pair. Weinberg (26.3.22) at $\theta_L=0$ also gives

$$
\tilde\Phi=\bar\phi+\sqrt2\bar\theta_{\dot a}\bar\psi^{\dot a}
-\bar\theta_{\dot a}\bar\theta^{\dot a}\bar{\mathcal F}
$$

under the literal identification $\tilde\phi=\bar\phi$, $\tilde{\mathcal F}=\bar{\mathcal F}$. LLC 1233–1234 uses the opposite signs for both nonconstant terms. A separate matter component identification is unspecified. No sign change has been imposed.

## A57. Test with the printed BV bracket

LLC 1228–1273. Here $\bar\theta_{\dot+}=-\bar\theta^{\dot-}$, $\bar\theta_{\dot-}=\bar\theta^{\dot+}$ and $\bar\partial=-2\bar\theta^{\dot a}\partial_{-\dot a}$. Thus

$$
\bar\theta_{\dot a}\bar\theta^{\dot a}=2\bar\theta^{\dot+}\bar\theta^{\dot-},
\qquad
\Omega\wedge\bar\theta^{\dot+}\bar\theta^{\dot-}=-\frac12 d^4x_E.
$$

Use the lower-index canonical dual of $\bar\psi^{\dot a}$ specified at 1245. The two matter expansions give

$$
\begin{aligned}
\bar\partial\gamma
&=-2\bar\theta^{\dot a}\partial_{-\dot a}\bar\phi
-2\sqrt2\,\bar\theta^{\dot+}\bar\theta^{\dot-}
\partial_{-\dot a}\bar\psi^{\dot a},\\
\beta&=\bar{\mathcal F}^\ddagger
-\sqrt2\,\bar\theta^{\dot a}\bar\psi^\ddagger_{\dot a}
+2\bar\theta^{\dot+}\bar\theta^{\dot-}\bar\phi^\ddagger,\\
\Omega\wedge[(\bar\partial\gamma)\beta]_{(0,2)}
&=\sqrt2\,d^4x_E
\left[(\partial_-{}^{\dot a}\bar\phi)\bar\psi^\ddagger_{\dot a}
+(\partial_{-\dot a}\bar\psi^{\dot a})\bar{\mathcal F}^\ddagger\right].
\end{aligned}
$$

Consequently, taking the component measure $d^4x=d^4x_E$,

$$
\begin{aligned}
(S_{\rm free},\gamma)
&=-2\bar\theta^{\dot a}\partial_{-\dot a}\bar\phi
+2\sqrt2\,\bar\theta^{\dot+}\bar\theta^{\dot-}
\partial_{-\dot a}\bar\psi^{\dot a}.
\end{aligned}
$$

The degree-two term disagrees with $\bar\partial\gamma$. The vector density independently gives

$$
\Omega\wedge[b\bar\partial c]_{(0,2)}
=d^4x_E\left[
(\partial_{-\dot a}c_{\rm gh})V^{\ddagger-\dot a}
-i(\partial_{-\dot a}V_-^{\dot a})\lambda^{\ddagger-}
\right].
$$

The required $\lambda_-$ image from $\bar\partial c$ is $+i\partial_{-\dot a}V_-^{\dot a}$. Direct graded multiplication, right Euler differentiation and left differentiation of the observable give, for each of $c,b,\gamma,\beta$,

$$
(S_{\rm free},\,\cdot\,)^{(1)}=(\bar\partial\,\cdot\,)^{(1)},
\qquad
(S_{\rm free},\,\cdot\,)^{(2)}=-(\bar\partial\,\cdot\,)^{(2)}.
$$

Rescaling the measure multiplies both signs together. The interaction terms multiplying $c_{\rm gh}^\ddagger$ and $\bar\phi^\ddagger$ also acquire $-1$ from $\Omega\wedge\bar\theta_{\dot a}\bar\theta^{\dot a}$. This test concerns the passage from the component bracket to the form action. It uses no Weinberg identification of matter fields.

## A58–A60. Translations and field strength

LLC 1283–1362. In the given generator only the terms linear in $\bar{\mathcal F}_i$ and $\lambda_-^A$ contribute to the two translations,

$$
\begin{aligned}
\frac{\delta_L(\Psi+\Psi')}{\delta\bar{\mathcal F}_i}
&=-\frac i{\sqrt2}\psi_+^i,\\
-\frac i2\frac{\delta_L(\Psi+\Psi')}{\delta\lambda_-^A}
&=-\frac i2\frac i2\delta_{AB}f_{++}^B=\frac14\delta_{AB}f_{++}^B.
\end{aligned}
$$

With $dx^{-\dot a}=4\bar\theta^{\dot a}$ the linear and quadratic coefficients of $(c,\gamma,\beta,b)$ become

$$
\frac14(-2,-\sqrt2,\sqrt2,1),\qquad
\frac2{16}(2i,1,1,1).
$$

For Weinberg (27.2.12) with the covariantization of (27.3.16), take $\theta_R=-\bar\theta$, $\lambda_R=-\bar\lambda$ in upper dotted slots and $\bar W_{\dot a}=-\epsilon_{\dot a\dot b}(W_R)^{\dot b}$. The lower block of $\gamma^\mu\gamma^\nu$ is $-\bar\sigma^\mu\sigma^\nu$. Using $\epsilon_{\dot a\dot c}\bar\sigma^{\mu\dot c d}=\epsilon^{de}\sigma^\mu_{e\dot a}$ yields

$$
\bar W_{\dot a}
=\bar\lambda_{\dot a}+i\bar\theta_{\dot a}D
+\frac12\bar\theta^{\dot b}\epsilon^{de}
\sigma^\mu_{d\dot a}\sigma^\nu_{e\dot b}f_{\mu\nu}
-i\bar\theta_{\dot b}\bar\theta^{\dot b}\nabla^d{}_{\dot a}\lambda_d.
$$

At $\mathcal T=0$, the field-strength tensor in the linear term is $\partial_{+\dot a}V_{-\dot b}+\partial_{+\dot b}V_{-\dot a}$. With $D=\tfrac i2\partial_{+\dot c}V_-^{\dot c}$ this gives

$$
\begin{aligned}
&\frac18 dx^{-\dot b}
\left(\partial_{+\dot a}V_{-\dot b}+\partial_{+\dot b}V_{-\dot a}
-\epsilon_{\dot a\dot b}\partial_{+\dot c}V_-^{\dot c}\right)
=-\frac14 dx^-_{\dot b}\partial_{+\dot a}V_-^{\dot b},\\
&\nabla^d{}_{\dot a}\lambda_d=-\partial_{+\dot a}\lambda_-,
\qquad \bar\lambda_{\dot a}=\frac12\partial_{+\dot a}c_{\rm gh},\\
&w_{\dot a}=\frac12\partial_{+\dot a}c,\qquad
\partial_{+\dot a}\partial_+{}^{\dot a}=0,\\
&-\frac14\delta_{AB}w_{\dot a}^Aw^{B\dot a}
=-\frac1{16}\delta_{AB}\partial_{+\dot a}(c^A\partial_+{}^{\dot a}c^B).
\end{aligned}
$$

## A61–A62. Completed letters

LLC 1366–1424. With the literal Weinberg components, (27.1.27), (27.3.1) give $\bar\lambda_R\psi_L=-\lambda_-\psi_++\lambda_+\psi_-$. The right derivative crosses the odd $\psi_+$. Both Majorana kinetic halves contribute equally after integration by parts. Thus

$$
-\frac{\delta_R S_{\rm phys}}{\delta\lambda_-^A}
=i\delta_{AB}\nabla_{+\dot a}\bar\lambda^{B\dot a}
+i\sqrt2g\bar\phi_j(t_A)^j{}_i\psi_+^i.
$$

The last sign differs from LLC 1382 under this literal identification. The auxiliary term $\bar{\mathcal F}_i\mathcal F^i+\bar{\mathcal F}_i\partial\bar W/\partial\bar\phi_i$ gives exactly the non-gauge terms of 1378.

Using the LLC antifield equations as written, the shifts give $\psi_++i\sqrt2\bar{\mathcal F}_{\rm old}^\ddagger=i\sqrt2\beta^{(0)}$ and $f_{++}^A-2i\delta^{AB}\lambda_{B,\rm old}^{\ddagger-}=4\delta^{AB}b_B^{(0)}$. The non-gauge images are

$$
\begin{aligned}
&i\sqrt2\,\mathcal F^i
-i\sqrt2\left(\mathcal F^i+\frac{\partial\bar W}{\partial\bar\phi_i}\right)
=-i\sqrt2\frac{\partial\bar W}{\partial\bar\phi_i},\\
&(-2-2i^2)\nabla_{+\dot a}\bar\lambda^{A\dot a}
+(-2i)(-i\sqrt2)(i\sqrt2)g\delta^{AB}\bar\phi_j(t_B)^j{}_i\beta^{(0)i}
=-4ig\delta^{AB}\bar\phi_j(t_B)^j{}_i\beta^{(0)i}.
\end{aligned}
$$

The gauge parts act in the same representation on both summands of each completion, giving exactly 1398 and 1401. Every connection jet in $\nabla_{+\dot a}$ vanishes at $\mathcal T=0$. The $n!$ ordered terms in the normalized symmetrization coincide because the surviving partial derivatives commute. For the gaugino there are $(n+1)!$ terms and $2\cdot\tfrac12=1$.

## A63. Ordered jets

LLC 1426–1504. Write $\bar\phi$ as the source row, $V_{+\dot a}=V_{+\dot a}^At_A$, $\bar\lambda_{\dot a}=\bar\lambda_{\dot a}^At_A$ and $c_{\rm gh}=c_{\rm gh}^At_A$. From $\nabla_{+\dot a}\bar\phi=\partial_{+\dot a}\bar\phi+ig\bar\phi V_{+\dot a}$,

$$
\begin{aligned}
(S_{\rm BV},\nabla_{+\dot a}\nabla_+{}^{\dot b}\bar\phi)
={}&-ig(\nabla_{+\dot a}\nabla_+{}^{\dot b}\bar\phi)c_{\rm gh}\\
&-2ig\left[
\bar\phi\nabla_{+\dot a}\bar\lambda^{\dot b}
+(\nabla_+{}^{\dot b}\bar\phi)\bar\lambda_{\dot a}
+(\nabla_{+\dot a}\bar\phi)\bar\lambda^{\dot b}\right],\\
\nabla_{+\dot a}\bar\lambda^{\dot b}
-\nabla_+{}^{\dot b}\bar\lambda_{\dot a}
={}&\delta_{\dot a}{}^{\dot b}\nabla_{+\dot c}\bar\lambda^{\dot c},\\
[\nabla_{+\dot a},\nabla_+{}^{\dot b}]\bar\phi
={}&ig\delta_{\dot a}{}^{\dot b}\bar\phi f_{++}^At_A.
\end{aligned}
$$

The first trace contributes $-ig$ times the divergence. The complement at 1447 contributes $+ig$ times the same divergence. Its gauge terms combine by $-t_Ct_A+[t_C,t_A]=-t_At_C$, preserving 1450's order. The curvature and complement then enter with the coefficients

$$
\frac{ig}{2}\left(f_{++}^A-2i\delta^{AB}\lambda_{B,\rm old}^{\ddagger-}\right)
=2ig\delta^{AB}b_B^{(0)}.
$$

For the gaugino coboundary, multiply 1380–1383 by $-i/2$. The ghost, divergence and completed current coefficients are respectively $ig/2,1/2,-g/\sqrt2$. The bracketed representative therefore has the transferred coefficients $1/2$ and $(g/\sqrt2)i\sqrt2=ig$. The executable check expands all ordered products before comparing the two sides.

## A67. Stripped contractions

LLC 1554–1643. Apply the left derivatives of 1566–1574 rightmost first,

$$
\Delta_{12}(c_1^A b_{B,2})=\delta_B{}^A,\qquad
\Delta_{12}(\gamma_{i,1}\beta_2^j)=-\delta_i{}^j.
$$

Each pair occurs once in the linear term of $e^{\hbar\partial_P}$, giving $+\hbar\delta_B{}^A[P]_\Omega$ and $-\hbar\delta_i{}^j[P]_\Omega$. On the difference coordinate the top form is $\bar\partial$-closed, whence

$$
\begin{aligned}
\bar\partial[P_{\varepsilon,L}]_\Omega
&=\int_\varepsilon^L H[K_t]_\Omega\,dt
=-\int_\varepsilon^L\partial_t[K_t]_\Omega\,dt
=[K_\varepsilon]_\Omega-[K_L]_\Omega.
\end{aligned}
$$

For compactly supported tests the normalized Gaussian converges to the delta distribution at the lower endpoint and vanishes at the upper endpoint. The stripped kernel has degree one. Its simultaneous projection to degree zero at both endpoints vanishes, so the displayed nonzero formulas require retaining the edge form.

## B114–B115. Projectors

LLC 1090–1139, 5039–5110. For the stated chiral decomposition, $\nabla^2=\nabla_-\nabla_+-\nabla_+\nabla_-=2\nabla_-\nabla_+$. Exchanging the two pairs takes four odd interchanges. Mixed anticommutators on the gauge-invariant scalar and its superspace derivatives give spacetime derivatives. With vanishing boundary terms,

$$
\begin{aligned}
\delta S_{\rm phys}
&=\int d^4x\,\nabla_-\nabla_+\bar\nabla^2
\left(\frac12\frac14 K+\frac14\frac14\,2K^\dagger\right)\Big|\\
&=Q_-\left(\frac18\int d^4x\,\nabla_+\bar\nabla^2(K+K^\dagger)\Big|\right).
\end{aligned}
$$

Gauge invariance gives $s\delta\Psi=0$ and the antifield translation subtracts $(s+Q_-)\delta\Psi$. The external chiral-cohomology theorem at 5054 is an input.

Signed by canon_review, AI reviewer.
