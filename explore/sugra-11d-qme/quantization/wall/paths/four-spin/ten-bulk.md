# The seven-vector bulk primitive at determinant eleven

Take the [changed tenth pair](ten-pure.md#the-closed-adjustment), including the one-gravitational-slot correction at auxiliary power fourteen. Use the [source primitive](ten-spin.md) only for computing the contact class. The [original formal lift](../../eleven-nine.md#the-joint-insertion-and-the-trace-error) remains a lift of the actual equation, with all changes of actual ninth and tenth inputs taken first.

## The last two cuts

For the remaining pure term at four vectors and the spinor term at three write, with the [wall conventions](five-source.md),
$$
             \int\alpha\wedge C_4,\qquad
                 -4\int\omega\wedge[Q,F,F,F]_4 .
$$
Here $F=\partial A$, $Q=[\Psi,\Psi]/2$, and the one-form $\alpha$ and two-form $\omega$ contain eight old metric currents. In these terms leave the currents independent and transported. The pure source has no contribution at nine cycles since $V$ has at most eight. At the level-seventeen triple the [remaining equation](ten-spin.md#returning-to-the-tenth-pair) therefore reads
$$
                          \nabla\omega=\partial\alpha .
$$
A derivative transferred off the fourth trace acts on its whole coefficient. No assumption that $\alpha$ itself is transport closed is needed. A cut also touching the old metric slots cannot give ten cycles, since it either keeps the fourth trace or joins two different traces.

Let $R,R_S$ be the skew and spinor tangent operators and $\mathcal W$ the [oriented wheel](../oriented.md#the-two-tangent-operators). Use $J_\omega$ for the variation of the skew field defined there by pairing with the exterior triple, and $M_\omega$ for its derivative in the three explicit skew letters. The [two cut identity](../oriented.md#the-primitive) gives
$$
 \mathcal W'_R(M_{\partial\alpha})+J_\omega\mathcal W(R_S)
       =d\mathcal W'_R(M_\omega)
                   +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big).
$$
The total wheel uses metric pairings by the initial cancellation. Moving the undifferentiated slot to the varied entry by momentum conservation pairs its triple with a skew first derivative. This is a polarized symmetric fourth trace, so the last term has zero $\pi_{10}$. Substituting the old metric currents commutes with the differential. The surviving right side is a boundary with all transport vertices included.

Together with the [direct second contact](ten-pure.md#direct-contact) and the [projected primitive of the source](ten-spin.md#ten-metric-currents-with-a-free-coefficient), this proves
$$
                 \pi_{10} W=dU_{10}\qquad (h\le7).
$$
Here $W=T^{[0]}(J_0,J_2)+T_2^{[0]}(P,Z)$ uses the common formal lift. The primitive includes the boundary differences from every formal change of the pair. In particular $J+J_*$ from the source calculation is not imposed as an actual tenth interaction. Its projected contact is exact, which suffices in the lifted equation.

## Back to the bulk

Write $\widetilde H$ for the corrected pure trace lift at eleven and $\Phi_D$ for substitution of the metric current alone. The [two projections](../../eleven-nine.md#the-two-metric-projections) give
$$
 d(\pi_{10}\widetilde H+U_{10})=-\Phi_D(R_{11,7}).
$$
Indeed lower vector defects are zero and higher ones have fewer than ten form slots. The output has total degree twenty-seven and ten cyclic factors, so seven vectors is the last possible count. The primitive has degree twenty-six with last count six. The [free-current comparison](../../projection.md#returning-to-the-bulk) gives the bulk primitive with the cancelling sign,
$$
        d_0\Delta I_{11,6}=-R_{11,7},\qquad
        (h,w,m)=(6,10,13),\qquad 2\cdot11=13+10-1 .
$$
Here $w$ counts free closed field strengths and $m$ is the auxiliary power. The comparison is on polynomial jets, including constant field strengths. Equivalently reduce the left primitive at successive vector counts by gauge boundaries until it is represented by ten free currents. Only vector transport then survives. The scalar multiple in $\Phi_D$ is fixed by the initial metric substitution.

At this determinant order the bulk differential of the change is only $d_0$. Thus it preserves $R_{11,1}=R_{11,3}=R_{11,5}=0$ and leaves the recomputed $R_{11,9}$ unchanged. Recompute the wall term using the full substitution
$$
       F_{\rm bulk}\ \longmapsto\
               t\big(D-\tfrac12\operatorname{tr}(\partial JX\wedge\partial JX)\big)
$$
with $JX$ the Jacobian of the vector. Besides the all-metric term at six, $\pi_9$ receives the sum over the ten choices of one gravitational replacement, at eight vectors, each with its minus sign and the same total power $t^{13+10}$. Two or more replacements lie above the nine-vector cutoff. Neither $W$ nor the tenth pair changes. The resulting equation is
$$
                  d\pi_9\widetilde H+\pi_9 W=-\Phi_D(R_{11,9}).
$$
The seven-vector correction alone does not prove that this last right side is exact.
