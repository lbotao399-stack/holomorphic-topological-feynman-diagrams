# Rigorous all-aspect negative sign for the finite physical δ⁷ collision coefficient

Let \(C_7^{\rm fin}\) denote the previously constructed finite local coefficient after removing \(128\sqrt\pi I_0\), for centered tangent disk radii \(1,\rho\) or \(\rho,1\), \(0<\rho\le1\). This is the finite coefficient irrespective of whether the logarithmic coefficient vanishes. The result is
\[
 \boxed{\frac{C_7^{\rm fin}}{\rho^2}\le-\frac{43\pi^2}{875}<0
    \quad(0<\rho\le1,\;\text{either site labeling}).}
\]
This does not alter the overall physical mixed-period enclosure.

## Identically scaled endpoint chart for the two orientations

Use the same radial ordering and exact common-radius integration as in the full finite proof. Let \(t\) be the ratio of the smaller point radius to the larger point radius, and \(c_\theta=\cos\theta\). Write
\[
 T=1+t,\quad d=\sqrt{(1-t)^2+2t(1-c_\theta)},\quad e=T+d,\quad \lambda=2d/e .
\]
For actual radii after removing the common radius, set \((Y,U)=(1,t)\) if the \(y\) point has larger point radius, \((t,1)\) otherwise. Define
\[
 P_3=\frac{T(3d^2+2T^2)}{96},\quad
 W=\frac{-835Y^2+29U^2+798t c_\theta}{2352},\quad
 A=P_3+WT/2,\quad
 B=e^3K+WeF-A(\log e-1/7),
\]
where \(K,F\) are the previously proved stable elementary functions.
After exact radial averaging the full kernel is \(B-A\log R+{\cal X}\), with \(R\) the common-radius endpoint and the true finite cross-distance correction \({\cal X}\le0\). Dropping only \({\cal X}\) yields an upper bound for the total. All site terms and the log term with its actual sign remain in \(A,B\). The exact weights before the common prefactor \(4\pi^2/7\) are \(tR^7dt\,d\theta/\pi\) on \(\theta\in[0,\pi]\).

To avoid poorly conditioned division by \(\rho^2\), split the radial order into three exact pieces:
1. Point of larger radius belongs to the smaller disk: \(t\in[0,1]\), \(R=\rho\). After removing \(\rho^2\) the weighted kernel is \(t[\rho^5B-\rho^5\log\rho\, A]\,dt\).
2. Point of larger radius belongs to the larger disk, and \(0\le t\le\rho\): set \(t=\rho w\), \(R=1\). The normalized kernel is \(w B\,dw\) for \(w\in[0,1]\).
3. Point of larger radius belongs to the larger disk, and \(\rho\le t\le1\): set \(v=\rho/t=\rho+(1-\rho)w\) with \(w\in[0,1]\), \(R=v\), \(t=\rho/v\). Since \(tR^7|dt|=\rho^2v^4\,dv\), the normalized kernel is
\((1-\rho)[v^4B-v^4\log v\,A]\,dw\).

Thus every possible endpoint log is confined to \(\rho^5\log\rho\) or \(v^4\log v\), both bounded continuously up to zero. On intervals touching zero, \(-x^{k-1}/2\le x^k\log x\le0\) follows from \(\sup_{0\le x\le1}(-x\log x)=1/e<1/2\). A ratio cell touching the degenerate \(v=0,\rho=0\) uses \(0\le t\le1\) rather than dividing uncertainly, and its exact \(v^4\) weight remains in the enclosure.

## Directed finite covering certificate

The companion replay partitions the aspect ratio into sixteen closed slabs and each common \(w\) (or \(t\)) and \(\theta\) interval into twelve bins. It uses the exact fixed-integer arithmetic, elementary log/cosine intervals and endpoints from the full balanced replay. Within each aspect slab:
- \(v=\rho+(1-\rho)w\) is bounded jointly by its monotone endpoints, \(\rho/v\) is clamped only to the proven range, and \(x^k\log x\) uses the endpoint-safe bound above.
- In the first two pieces, the \(t\,dt\) or \(w\,dw\) weights are integrated exactly; in the third piece the entire residual \(v^4\) and \(v^4\log v\) are separately bounded over the cell; the factor \(1-\rho\) remains exact as an interval.
- The label \(Y,U\) is assigned separately in each piece. Full \(A,B\), including the sign of \(W\), are enclosed before applying the appropriate positive or signed weights.
- The total is multiplied by the positive common prefactor \(4\pi^2/7\) only after summation. No cell of positive volume is omitted. This is a directed covering bound and not sampled quadrature.

The worst scaled upper across all slabs and both orderings is \(-86052538963\) at scale \(10^{12}\), before multiplying by \(4\pi^2/7\); it is at most \(-86/1000\). This gives the stated uniform bound. The independently checkable replay is
ht_mixed_K5_finite_delta7_normalized_aspect_sign_replay_20261221.py, SHA-256
db990e5ad72dbb9fa1553c293c818b9fea3c0e53889162d2321679b46a3cf022;
run with arguments 12 16. Exact integer uppers are printed for both labelings, one line per slab.

## Exact degenerate normalized coefficients

As \(\rho\to0\), one point is at the disk center in the scaled relative profile and the other has radial coordinate \(r\) in the unit disk. The exact normalized coefficient divided additionally by \(\pi^2\) converges as follows:
\[
 \begin{array}{ll}
 (y,u)=(\text{small},\text{large}):&
  (137/1960)\log2-313/1400,\\[2pt]
 (y,u)=(\text{large},\text{small}):&
  -(59/392)\log2-1/56 .
 \end{array}
\]
Indeed then \(T=d=r\), \(e=2r\), \(\lambda=1\), and the cross-distance correction is zero. The relative weight coefficient is \(w r^2\), with \(w=29/2352\) and \(-835/2352\), respectively. Using \(K(1)=5\log2/192-53/768\), \(F(1)=\log2-3/4\), and the \(r^3\)-weighted unit disk moments \(\mathbb E[r^3]=2/5\), weighted mean \(\log r=-1/5\), gives
\[
 \frac25\left[8K(1)+2wF(1)
                    -\left(\frac5{96}+\frac w2\right)
                          (\log2-\tfrac15)\right].
\]
These limits are exact; dominated convergence follows from the continuous homogeneous cubic and cubic-log integrands on bounded tangent disks, with the curvature cross term bounded by the regularized distance estimate. They do not extrapolate a numerical trend to the endpoint.

