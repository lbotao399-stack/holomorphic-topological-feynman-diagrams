# Certified one-dimensional symmetric axial slice with the physical shape weight

This is a genuine one-dimensional restriction of the four-shape radial formula, not the full \(P+Q\) period or a positive-measure contribution to the four-dimensional shape domain. In the coordinates of K5_MIXED_CYCLE_PRIMITIVE_SUM_RADIAL_STRUCTURE.md, fix mean axial coordinate \(m=1/2\), mean transverse radius \(R=1\), and transverse contrast \(\eta=0\). Let the axial contrast vary as \(t\in[-1,1]\). The angular factor is the positive odd-subtracted \(F(\delta)\) studied previously, with \(\delta=t^2\).

## Exact induced line weight

Put \(A=t^2+2t+5\) and \(B=t^2-2t+5\). The four relevant squared anchor distances are \(A/4,B/4,B/4,A/4\). Therefore the original four-shape density restricted to this line, before folding symmetry, has angular multiplier \(4096/(\sqrt\pi\,A^3B^2)\). Its reflection swaps A and B, while \(F\) stays even. The integral of this restricted density against the line variable dt is exactly
\[
 S_1=\int_0^1 W(t^2) F(t^2)\,dt,\qquad
 W(\delta)=\frac{8192(\delta+5)}{\sqrt\pi(\delta^2+6\delta+25)^3}.
\]
This is a mathematically nontrivial weighted line integral; no equivalence between line measure and full shape measure is being used.

## Connection series integrated exactly termwise

Let \(E=G+H\log\delta\) be the even angular part and \(O=2\pi(s-1)/(s+1)\) the odd part. On \(|\delta|=2\) the earlier direct Stieltjes estimates give \(|G|<275,\ |H|<7\), and \(|O|<7\) because the analytic branch has \(\Re s>0\), so \(|(s-1)/(s+1)|<1\). Moreover \(|W|<50\): use \(|\delta^2+6\delta+25|\ge9\) and \(\sqrt\pi>5/3\). All these functions are analytic at zero except for the displayed logarithm in E. If \(p_n=[\delta^n]W(G-O)\) and \(q_n=[\delta^n]WH\), then
\[
 S_1=\sum_{n\ge0}\left(\frac{p_n}{2n+1}-\frac{2q_n}{(2n+1)^2}\right).
\]
Termwise integration follows from absolute convergence, using the Cauchy coefficients and the integrability of \(\log(t^2)\); each integrated power or power-log has the elementary displayed coefficient. After degree N the rigorous tail is bounded by
\[
 2^{-N}\left[\frac{14100}{2N+3}+\frac{700}{(2N+3)^2}\right].
\]

## Dependency-light exact certificate

The portable script k5_mixed_cycle_symmetric_axial_slice_certificate.cjs uses 65-decimal directed BigInt interval arithmetic; inverse/power-series, coefficients, π (Machin), \(\sqrt5,\sqrt\pi\), \(\log2\), and \(\arctan2=\pi/2-\arctan(1/2)\) all have explicit enclosures. It reparametrizes the previous Frobenius recurrence directly into δ to avoid a separate algebraic composition. If \(\delta M_\delta=\sum_{j\ge0}B_j\delta^j\) acts on the open period vector, its three rows have nonzero entries
\[
  B_{01}=-1/[2(\delta+4)],\quad B_{10}=\delta/2,\quad
  B_{20}=\frac{\delta h_\delta}{2(h-1)},\quad
  B_{21}=\frac{h(9-h)h_\delta}{2(h-1)(h^2-h-4)} .
\]
The initial period regular and log vectors in δ are \((\log8,4,-\log8-2\arctan2)^T\) and \((-1/2,0,1/2)^T\). The residue \(B_0\) has square zero, so the exact inverse at recurrence degree n is \(I/n+B_0/n^2\). The script computes one extra h coefficient for the derivative \(h_\delta\), then forms \(E=s[\Pi_1+(h-2\delta-4)\Pi_0+4\Pi_2/(h-1)]\), subtracts O, and folds by W.

At degree 128 the proven outward interval is:
["1.65658499955367656108270138660753875256849415714515175997886435708","1.65658499955367656108270138660753875288852595942996320819871027964"]
Its width is below \(3.21\times10^{-37}\). The polynomial/arithmetic interval is narrower than the displayed analytic Cauchy tail by many orders. Independent restricted Gauss quadrature in t and the one relative angle (256 by 512 nodes, with \(t=x^2\)) gives 1.656584999553674, used only as a test. The analytic recurrence and the Cauchy remainder certify the quoted interval without a quadrature assumption.
