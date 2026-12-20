# Component checks

Use the colour metric, left derivatives, spinor determinant and physical field dictionary of [LLC](../../../sources/LLC_main.tex), lines 4018–4089, 4142–4228 and 4771–4803. In the following coefficients $\partial_{+\dot\alpha}$ is the physical derivative used in (8.8). Adjoint colour indices are raised with the supplied metric. See the [component replay](components.py) and [log](components.log).

## B80–B81

At two loops the fan integral at zero displacement is
$$
\int_0^1 dr_1\,r_1\int_0^1 dr_2\,r_2
\int_0^1 dr_4\,r_4\int_0^{1-r_4}dr_3
=\frac14\left(\frac12-\frac13\right)=\frac1{24}.
$$
Each $\beta_I$ derivative contributes $-\theta_I\partial_L/\partial\beta_I$. The three combined operators are even and commute. Acting successively on the ordered product of $\beta_1,\beta_2,\beta_3$ gives $-\theta_1\theta_2\theta_3$ for each of the six orders. This forces the two endpoint fields to $ig\,c$. Thus before the sum over spoke orders the scalar factor is
$$
\frac{i^3}{2(32\pi^2)^2}\frac1{24}\,(-1)(ig)^2
=-\frac{ig^2}{48(32\pi^2)^2}.
$$
The endpoint tensor is
$$
(\partial_{+\dot\alpha}\partial_{+\dot\beta}c^D)
(\partial_+{}^{\dot\alpha}\partial_+{}^{\dot\beta}c^E).
$$
There is no residual scalar. The previous MAP transcription of (8.8) included an extra $\gamma$. The cancellation of all six units of input odd degree also excludes it.

On the source's physical Lagrangian subspace, $(\beta_I)^A$ corresponds to $-i\psi_+^{IA}/\sqrt2$ and $\partial_{+\dot\alpha}\partial_{+\dot\beta} c^D$ to $2\nabla_{+(\dot\alpha}\bar\lambda_{\dot\beta)}^D$. Hence the factor on the physical tensor with the same colour orders is
$$
-\frac{ig^2}{48(32\pi^2)^2}\frac{2^2}{(-i/\sqrt2)^3}
=-\frac{\sqrt2\,g^2}{6(32\pi^2)^2}.
$$
This uses the stated field identification. It is a component conversion in the twist.

## B86–B87 and B89–B91

In the example of (9.8) let $A=\delta^{XY}(\gamma^1)_X(\gamma^1)_Y$ and $B=(\gamma^2)_X(\beta_1)^X$. The superfield $C^A$ contains $-\theta_2\theta_3(\beta_1)^A$. In $\partial_L C^A/\partial\theta_2$ the constant and $\theta_3$ terms are $\delta^{AX}(\gamma^2)_X-\theta_3(\beta_1)^A$. Both differentiated fields are even, so
$$
[\theta_3]\,\delta_{AC}
\frac{\partial_L C^A}{\partial\theta_2}
\frac{\partial_L C^C}{\partial\theta_2}=-2B.
$$
This fixes the extraction factor $-1/2$. The $\gamma^1,\beta_1$ functional derivatives give $(-\theta_2\theta_3)(-\theta_1)=+\theta_1\theta_2\theta_3$ in both orders. The pair $\gamma^2,\beta_1$ repeats $\theta_1$ and vanishes. There are two choices of $\gamma^1$. With the minus from exchanging the last two indices in the first structure constant, (8.8)'s one-loop analogue gives
$$
\begin{aligned}
Q_1(AB)
&=\frac{(-1)i^2}{2(32\pi^2)}\frac12\,2\cdot2\,(ig)^2(-1)
 C^X{}_{RD} C^{YR}{}_E
 (\gamma^1)_X(\gamma^2)_Y
 (\partial_{+\dot\alpha}c^D)(\partial_+{}^{\dot\alpha}c^E)\\
&=\frac{g^2}{32\pi^2}
 C^X{}_{RD} C^{YR}{}_E
 (\gamma^1)_X(\gamma^2)_Y
 (\partial_{+\dot\alpha}c^D)(\partial_+{}^{\dot\alpha}c^E).
\end{aligned}
$$
In the marked triangle the surviving ghost crosses the odd triple. Including this last sign the scalar factor is $i(ig)(-2)(-1)(-1)/(64\pi^2)=g/(32\pi^2)$. The one-loop correction is
$$
\mathcal O_1=[\hbar](A\star B)
=\frac{g}{32\pi^2}C_D{}^{XY}
(\partial_{+\dot\alpha}c^D)
(\partial_+{}^{\dot\alpha}(\gamma^1)_X)(\gamma^2)_Y.
$$
Applying the tree variation, the three terms with a bare ghost are the adjoint action on the three slots of $C$, hence zero by Jacobi. The derivative on the gauge action of the first scalar leaves
$$
Q_0\mathcal O_1=\frac{g^2}{32\pi^2}
 C_D{}^{RY} C_{RE}{}^X
 (\gamma^1)_X(\gamma^2)_Y
 (\partial_{+\dot\alpha}c^D)(\partial_+{}^{\dot\alpha}c^E).
$$
Interchanging $D,E$ preserves the odd spinor pair. Invariance of the metric and alternation give $C_E{}^{RY} C_{RD}{}^X=-C^X{}_{RD} C^{YR}{}_E$. This proves $Q_0\mathcal O_1=-Q_1(AB)$. The test constructs the fundamental matrices and compares every tensor entry for $SU(2)$ and $SU(3)$ before imposing any scalar or ghost specialization.

The three odd-coordinate counts are $(2,2,1)$ for $AB$ and $(1,1,0)$ for $\mathcal O_1$, of total degrees $5,2$. Each loop costs $(1,1,1)$ by [vertex and edge counting](../chiral/selection.md). Thus $Q_{n\ge2}(AB)=Q_{n\ge1}\mathcal O_1=0$. Together with the [two-input bound](README.md) this is the all-order completion.
