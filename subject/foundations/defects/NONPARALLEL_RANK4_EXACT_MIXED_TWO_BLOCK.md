# Mixed two-block D/N labels: exact nonzero two-junction kernel

Keep the graph, orientation, normalization and holomorphic divergences of NONPARALLEL_RANK4_EXACT_THREE_WAVE_CORNER_SUM.md, with root height A>0. Write B and C for two distinct physical labels, either (D,N) or (N,D). Put B on b and on all four x/y segment edges, and C on c,e and both z segment edges. Use any bounded continuous compatible profiles F on u and G on w; leave x,y,z unsourced. Then
\[
\boxed{\quad K_{B,C}[F,G]=\frac{2\pi^2}{9}F(A)G(A).\quad}
\]
The compatibility conditions are odd F in both cases, G odd if C=N and even if C=D. In particular the mixed assignment B=D, C=N and \(F(u)=\sin(\pi u/(2A)), G(w)=\sin(\pi w/(2A))\) gives \(2\pi^2/9\). Both are nonzero Fourier site frequencies; with the complex odd-plane-wave convention there is an extra global \(i^2=-1\). At literal A=0 the result is zero for bounded continuous compatible profiles (and the limit at fixed profiles as A decreases to zero is zero). The theorem is about the normalized boundary Schwinger chain, not an untwisted counterterm.

## Structural classifier for contracted parallel swaps

Label the nine edges in order \((b,a_1,d_1,a_2,d_2,c,e,a_3,d_3)\). Fixed profiles must obey the per-vertex parity selection in NONPARALLEL_RANK4_EXACT_NEUMANN_THREE_WAVE.md. In the table \(\ell(\cdot)\) is the physical label. The listed rule tests whether the **specified simple spectator edge exchange** preserves the complete contracted image sum. A failed condition is a loss of this label-preserving argument, not a proof that the group is nonzero.

| Low group | Parallel detector in quotient | Label-preserving iff |
|---|---|---|
| singleton \(a_i\) | surviving \(d_i\) vs central edge \(h_i\) | \(\ell(d_i)=\ell(h_i)\) |
| singleton \(d_i\) | surviving \(a_i\) vs \(h_i\) | \(\ell(a_i)=\ell(h_i)\) |
| singleton b | c vs e | \(\ell(c)=\ell(e)\) |
| singleton e | b vs c | \(\ell(b)=\ell(c)\) |
| cluster \(S_1\) | c vs e | \(\ell(c)=\ell(e)\) |

Here \(h_1=h_2=b,h_3=c\), and all listed spectator pairs are oriented in the same forward direction after the contraction. For a singleton choose a rooted tree containing that edge. Its direct heat normal identifies its two endpoints with no parity sign on the substituted profile. The other edge retains its own physical label, not the product of the two labels read without switching the source. Pullback of the unfolded remaining image sum by the exchange gives equality when the two labels agree; the odd reversal of its spectator-time orientation then gives zero. Switching to a different tree after an exchange gives the same result by the parity selection rule. For S1 take a low spanning tree and repeat this argument after collapse to the anchor. When labels differ, the two edge characters on their independent signed image channels are exchanged rather than preserved; no claim is made about cancellations after additional integration or different symmetries. All table conditions simultaneously require uniform labels.

For our mixed family all six ear singletons, b, and S1 pass this test. Singleton e fails it and must be computed by a different argument below.

## Actual exact sum, including both central singletons

The fixed profiles are bounded; the joint affine ratio exhaustion applies unchanged to arbitrary image weights of unit absolute value, so only the earlier classified singletons, four five-edge clusters and total collapse can survive. All uses of absolute quotient integration or midpoint averaging below are after this uniform exhaustion, not an interchange of an unverified density limit with the original box. Choose a direct rooted tree in each normal model.

* **Total collapse.** The single compatible balanced representative at A>0 is completely direct in its adapted tree. Its low period remains \(-\pi^2/9\), multiplied by \(F(A)G(A)\).
* **S2 and S3.** The low five-edge cluster remains entirely direct. Of its two outer return bubbles one has label B and one label C; hence just one of their reflected weights flips relative to all D. The all-D \(-\pi^2/3\) for each becomes \(+\pi^2/3\), with both profiles at A. The effective linear hol source of the low cluster averages over each identical unit split mass and is unaffected by the label-dependent overall reflection sign.
* **S4.** The two outer return bubbles both have label B, so their common reflection sign changes the two-bubble product by +1. The contribution remains \(-\pi^2/3\) times the profiles at A.
* **Singleton e.** Put e and b direct in the normal-adapted tree, so the junctions merge and the profile becomes \(F(u)G(u)\); no reflection sign enters the normal. Convolve all three unsourced ears at their fixed totals before integrating their split fractions; this is valid first in compact positive spectator-time coordinates, then by absolute quotient integration. All three real effective time/space factors are independent of the splits, whether their image labels are N or D. Hol cycles consist of three split rows and one final residual row comparing the central edges b,c. Once the three split slots are filled, the residual row is linear in the merged effective divergence \(\lambda_u+\lambda_w+s_x\lambda_x+s_y\lambda_y+s_z\lambda_z=-3/2+s_x+s_y+s_z\). Integrating each s over its unit interval gives precisely zero. This vanishes in **each** outer image alternative, no b/c swap or equivalence of labels is assumed. The split-unrestricted averaging can be performed on a compact total-time chart with the full split cube by first cutting off endpoints symmetrically and then exhausting; midpoint is already exactly 1/2 at each truncation.
* **Singleton c.** The direct normal fixes w=A, while b is direct in the star. Exactly the same hol/real determinant identity kills the direct e term as in the all-D proof. Flip e's reflected weight and the independent z return weight together if C=N; their product is unchanged. The x,y ears have the same B label, so the scalar star fold is a square: \(V_{-,A}\) when B=D and \(V_{+,A}\) when B=N, with the densities from the two uniform cases. Each is even and integrable in u. Since F is odd, its pairing with this density vanishes. This is a convergent parity cancellation, not a local density zero.

The remaining groups vanish by the label-preserving table. Summing the surviving normalized coefficients gives \(-1/9+1/3+1/3-1/3=2/9\) times \(\pi^2F(A)G(A)\). For a nonconstant independent z wave the e singleton split-isolation argument no longer applies, so the boxed formula is not extrapolated to that case.
