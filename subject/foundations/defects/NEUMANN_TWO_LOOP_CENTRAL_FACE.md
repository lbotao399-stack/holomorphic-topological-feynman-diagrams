# Full Neumann image sum on one coupled two-loop UV face

This section evaluates the **whole half-space Neumann image sum on the central inward lower face** for the K4-minus-edge example. It does not sum the other four Schwinger faces. The absolute normalized sign below uses the row and time conventions of [the coherent channel calculation](COHERENT_IMAGE_TWO_LOOP_PERIOD.md) and [the incoherent channel calculation](INCOHERENT_SIGNED_TWO_LOOP_FACE.md). A fixed convention change multiplies the whole answer by one overall sign.

Use edge order 01,02,03,12,23, but orient them as \((0\to1,2\to0,0\to3,1\to2,3\to2)\); thus the second and fifth edges are reversed relative to those previous calculations. The anchor vertex 0 is at holomorphic position zero and real height A≥0; all other vertices are integrated. Take holomorphic divergence \((\lambda_1,\lambda_2,\lambda_3)\), no current word, and zero antiholomorphic source and real momentum. Write \(b=t_{02}=\varepsilon\), \(w=2A\), and let \(W_{0,L}\) and the normalized \(\pm\) image conventions be as in the incoherent face note. Define
\[
c_*=\frac23\left[\sqrt8-7\arctan(1/\sqrt8)\right]>0,\qquad
F_L(w)=\left[w\int_0^{2L}W_{0,L}(X)X^{-3/2}e^{-w^2/X}\,dX\right]^2\quad(w>0).
\]
Then, for this central face with the complete Neumann image sum,
\[
\lim_{\varepsilon\downarrow0}K^{\mathrm{Neu}}_{\varepsilon,L}(A)
=\begin{cases}
-\lambda_1\lambda_3\,[c_*+F_L(2A)],& A>0,\\
0,& A=0.
\end{cases}
\]
For A>0 the subsequent infinite-L value is \(-\lambda_1\lambda_3(c_*+\pi)\). At any fixed L, \(F_L(2A)\to\pi\) as A↓0, so the endpoint collision and UV limit do not commute for this whole image sum on the specified face. The mechanism is not the use of a single arbitrarily chosen incoherent image channel.

## Why the whole image sum is four signed representatives

A local real sign switch \(q_i=\pm1\) at integrated vertices changes each signed edge assignment \(s_{ij}\) to \(q_iq_j s_{ij}\), and its real heat factor transforms by \(q_i\) for an edge pointing out of i. Converting the coefficient of the ordered integrated spatial differentials contributes the inverse of \(\prod_i q_i\). In the selected orientation every integrated vertex has exactly one outgoing edge, hence the net exponent is zero for every switch. Zero normal momentum is unchanged and the Neumann weights are all +1. The summed differential coefficient is therefore the same on each of the eight spatial orthants up to the admissible switch permutation of its image signs. Folding divides the full-line signed sum by eight. The three image signs on edges adjacent to the anchor can all be set to +1 by a unique switch; the four remaining representatives have independent signs \(\sigma=s_{12}\), \(\tau=s_{23}\). Every orbit has size eight and equal integrated coefficient in this orientation. Thus their unweighted sum is exactly the Neumann result, with no residual multiplicity.

To reuse the earlier face formulas in the original orientation, reversing a signed real edge multiplies its heat form by \(-s_e\), and reversing a holomorphic edge gives the usual minus sign. For the two reversed edges, the holomorphic sign is +1 and the real product is \(\tau\) in the chosen representatives (edge 02 is direct). Thus each of the four original-orientation signed representatives enters with coefficient \(\tau\). The complementary integrated minors of the old representatives are the same on edges 01,02,03, namely \(-I\), so there is no further relative exterior sign between classes.

## The four central-face kernels

In the original orientation the real \(2\times2\) Gram matrix is
\[
M_R=\begin{pmatrix}X+b&-\sigma b\\-\sigma b&Y+b\end{pmatrix},
\]
with relative voltage \(((1-\sigma)A,(1-\tau)A)\). The real normalized covariance coefficient at fixed b is \(-\sigma b/(2\Delta^{3/2})\), where \(\Delta=XY+b(X+Y)\), and the mean coefficient is \(\ell_{R,1}\ell_{R,2}/\sqrt\Delta\), where \(\ell_R\) is the inverse-Gram voltage. The holomorphic split factor and time-chart sign are the same as before.

For \((\sigma,\tau)=(+,+)\) the real position current vanishes identically for all A. The central UV face integral is \(-\lambda_1\lambda_3c_*\): insert \(\sigma=+1\) in the zero-voltage covariance calculation of [the incoherent channel calculation](INCOHERENT_SIGNED_TWO_LOOP_FACE.md). For \((-,-)\) that note gives \(+\lambda_1\lambda_3F_L(w)\) when w>0.

For \((-,+)\), the voltage is \((w,0)\). On the cutoff support \(X,Y\ge2b\), the energy satisfies \(E=w^2(Y+b)/\Delta\ge w^2/(2X)\); also \(|\ell_{R,1}\ell_{R,2}|=w^2 b(Y+b)/\Delta^2\le(3/2)w^2 b/(X^2Y)\). Bound the holomorphic splitting factor \(XY/\Delta\) and widths by one. The absolute mean and covariance integrals are then bounded by \(3\sqrt\pi|\lambda_1\lambda_3|\sqrt b/w\) and \(\sqrt\pi|\lambda_1\lambda_3|\sqrt b/w\), respectively, by integrating \(Y^{-3/2}\) from 2b to infinity and the endpoint-damped X powers from zero to infinity. The \((+,-)\) bound follows by interchanging X,Y. Both thus vanish at each fixed w>0, uniformly in L. Their possible near-collision layers are not being set to zero at a fixed positive cutoff.

Combining the four limits with weight \(\tau\) proves the formula for A>0. At A=0 the two mean rows vanish, and the covariance in each original-orientation representative is independent of \(\tau\) with fixed \(\sigma\). Hence the \(\tau\)-weighted sum cancels pointwise already for positive cutoffs. This proves the zero value in the formula without applying the nonuniform separated estimate at w=0. In fact [the full five-face calculation](NEUMANN_TWO_LOOP_CHAIN_COMPENSATION.md) shows that the other lower faces compensate the discontinuity at zero normal momentum; the complete finite-L UV kernel tends continuously to zero as A decreases to zero.

## Replay

The independent dense-Gaussian check computes all ten real leftover covariance and mean slots, including the complementary exterior sign. It verifies 64 exact gauge comparisons and eight reversal comparisons at two heights, and the exact cancellation of all ten slots of the literal 32-pattern sum at A=0.

Run `python -B subject/foundations/defects/check_neumann_two_loop_central_face.py`.
