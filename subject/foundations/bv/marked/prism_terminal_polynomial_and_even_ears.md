# Exact full terminal polynomial of the four-loop prism and a nonzero even-loop ear family

[Diagram and exact angular density](../../../../figures/prism-terminal-angular-kernel.svg)

Use ordered prism edges \(01,02,03,12,14,25,34,35,45\), root 5, physical mark 25, relative holomorphic test \((z_0-z_2)^2z_4^2\), and divide the normalized pairing by two, exactly as for bare q. The terminal normal is \(t=(u_2-u_5)/r_{25}\). For a scalar angular test \(f(t)\) the normalized value is \(\int_{-1}^1 f(t)P(t)\,dt/2\), where the complete even polynomial is
\[
\begin{split}
P(t)={}&-\frac{803}{7560}+\frac{35}{72}t^2+\frac{307}{72}t^4-\frac{13829}{1080}t^6\\
 &+\pi^2\left(\frac{79}{5760}-\frac{7}{128}t^2-\frac{499}{1152}t^4+\frac{7483}{5760}t^6\right).
\end{split}
\]
This is the stated probe and marked block, not every prism jet or every integrated weighted graph.

## Proved degree and exact moments

The virtual edge mark 25 selects the balanced two-terminal prism block. Conditional Gaussian means are parallel to terminal separation \(p\), and the rigidity numerator is homogeneous degree four in a perpendicular framework axis. Thus a term with \(j\) hol/bar pairs and \(k\) real pairs must have \(j+2k\ge4\) to supply enough perpendicular fluctuations. The \(j=0\) term is zero by cofactor-divergence Gaussian IBP on the harmonic terminal extension, in the internal Gaussian: choose the harmonic voltage as the first framework axis and replace one real rigidity row by its conductance-weighted sum. Its first-axis column is the restricted Laplacian on the internal real coordinates, and the topological-axis column is zero because the voltage is harmonic there. The cofactors in the first-axis columns are divergence-free, as they wedge gradients of linear or quadratic edge-displacement functions; Gaussian integration by parts gives zero. Hence \(j+k\ge3\), and angular factor \(t^{4-2k}(1-t^2)^{4-j}\) has degree at most six. This analytic degree bound is independent of the moment calculations and prevents overfitting.

The exact moments \(q_a=\int_{-1}^1 t^{2a}P(t)\,dt/2\) in the rational and \(\pi^2\) channels are:
- \(a=0:\ (-58/63,\ 17/180)\);
- \(a=1:\ (-6394/8505,\ 863/11340)\);
- \(a=2:\ (-100118/155925,\ 5783/89100)\);
- \(a=3:\ (-316990/567567,\ 10169/180180)\).

Inverting the two rational \(4\times4\) moment problems with entries \(1/(2(i+j)+1)\) yields the polynomial above. A redundant \(a=4\) test was independently computed by the 77,131-orbit exact solver and gives channels \((-2999554/6081075,\ 57731/1158300)\) exactly as predicted by the degree-six polynomial. At \(t=0,1/2,1\), exact values are \(+0.0291474347007874,+0.0153077129188941,-0.0184229299478400\). Independent conditional two-star position quadrature (12 azimuth nodes, shaped S8 sampling) gives \([.02909993,.01526760,-.01856447]\), \([.02917252,.01534982,-.01833987]\), \([.02917869,.01529195,-.01836885]\) at 2^19 points. This checks the sign and shape, not the exact constants.

## Reusable exact Wick and dual recurrence

At each signed determinant choice there are four ordinary real Wick variables. In a \(t^{2a}\) moment, choose \(2k\) (\(k=0,1,2\)) of them to pair with the new \(2a\) copies of \(u_m\); pair the remaining ordinary variables among themselves and remaining marker copies to each other. Their multiplicities after extracting \((2a-1)!!\) are \(1,2a,4a(a-1)\), respectively. Fuse the scalar conductance at the physical mark. Its Gamma weight ratio and real pairing factor give
\[
 \frac{\Gamma(3/2)}{\Gamma(3/2+a)}\,2^{-a}(2a-1)!!=\frac1{2a+1}.
\]
The holomorphic pairing multiplicity is unchanged. In inverted dual variables \(C_{mm}=t_m U_0/U\), with \(U_0=U_\mathrm{dual}|_{t_m=0}\). The fused measure subtracts \(a\) from the homogeneous marker exponent. Collect three exact signed polynomial bases corresponding to \(k=0,1,2\), divide each by \(U^3\), and remove \(k\) from its marker degree (doing so after division); denote the results \(B_0,B_1,B_2\). The degree adjustment combines \(a-k\) marker self-covariance factors with the fused exponent. Then the shape numerator at determinant pole \(9/2+a\) is
\[
 B_0U_0^a+2a B_1U_0^{a-1}+4a(a-1)B_2U_0^{a-2},
\]
omitting zero-multiplier terms. Its exact scalar projective integral is multiplied by \(-1/(2a+1)\). Direct exact basis support after division is 395, 5368, 9063. The determinant pole remains half-integral, and all present collected dual monomials have positive integer exponents with strict convergence. The min-rank denominator improvement persists for this decoration because the extra top Gaussian IBP acts on the internal complement \(\ker b_m\) and does not differentiate any of the \(u_m^{2a}\) factors.

Reduced supports and exact dual orbit counts are \(395/90,\ 5991/878,\ 34713/5291,\ 137722/22827,\ 432788/77131\) for \(a=0,\dots,4\). Their canonical reduced digests respectively:
- 9876a9d0bd9f566efc61c7eb185e1a2f5439606a4af2aef6b9afab4e4638c085;
- 5c4158f076f3e5d9eb95515118ed4555c235160f6e87df4b0a67b23640995736;
- 797e62dcd1bc23e603711425d87a6685ce94967c1f79467323cce18c65b9839b;
- 5b6ca14a332c83172eb021ebe90265a8b0999b022f241ac3b6ba6b5d9d0cf46b;
- b7820ac4d9176eb0847ab61250011b6479482224352bb607149d54627612ba3f.

The exact replay uses Python/NumPy, the pinned public solver from the bare q note, and a bit-exact in-memory C convolution accelerator; the rational Gram/sign replay is stdlib-only. For a=1 an independent NumPy-only sparse collector reproduced the same raw/divided digests and exact moment. The position replay is distinct from Schwinger algebra.

## New explicit all-even-loop family from same-edge ears

For \(k\ge0\) attach independent ears \(6,\dots,5+k\), each adjacent to 2 and 5. Keep physical edge 25 and canonical sorted edges. Test with \((z_0-z_2)^2z_4^2\prod_{j=6}^{5+k}z_j\), root5. Each normalized ear yields \(-t\). The canonical reordering into the prism then consecutive ear pairs has inversion count \(3k+\binom{k}{2}\): three old edges 34,35,45 cross all \(2j\), and the two new edge blocks interleave. The full pairing at loop number \(4+k\) is zero for odd \(k\), and for \(k=2a\) it equals
\[
 2(-1)^a q_a=2(-1)^a\sum_{j=0}^3\frac{[t^{2j}]P(t)}{2a+2j+1}.
\]
In particular \(k=2\) gives the exact six-loop compound probe \(12788/8505-(863/5670)\pi^2\), positive. This graph has two ears and is **not** one of the 50 unique-ear squarefree masters.

For nonvanishing at every even \(k\), use the exact polynomial with \(x=t^2\). It has positive constant, negative linear and positive leading coefficients, and \(P(1)<0\); hence Descartes gives exactly one positive root in \((0,1)\) and one beyond 1. Since \(q_1<0\), multiplying by higher nonnegative powers \(t^{2a-2}\) subtracting the value at the unique sign-change point makes both sides' sign contributions nonpositive, so \(q_a<0\) for every \(a\ge1\). The signs therefore alternate with \(a\). The rational replay verifies all input signs by an exact Machin alternating-series bound on \(\pi\), and verifies the root \(t\) lies in \((0.7299,0.7300)\). No numerical sign inference or zeta rationality assumption is used.

Portable solver-layer replay: concatenate sibling -bases-1.b64 and -bases-2.b64 in that order (base64 decoder accepts line breaks), and run sibling -portable.py with the concatenated base64 filename and the pinned core directory as arguments. It uses NumPy only, no GCC or in-memory compiler. The decompressed canonical basis JSON has SHA-256 2b61d02886f89f63d7641fadba7bb3334aca4392de62431be6d402c2f68325d8 (371194 bytes). This replay validates all reduced numerator digests and exact moment values; the accelerator replay independently regenerates the underlying three bases directly from forest pairings.


Replays: [forest and Wick reconstruction](prism_terminal_exact.py), [compiler-free packed replay](prism_terminal_portable.py), [pinned packed bases](prism_terminal_bases.b64), [exact Gram inversion and signs](prism_terminal_rational.py), and [independent position quadrature](prism_terminal_position.py). Run `python prism_terminal_portable.py prism_terminal_bases.b64 ../../../../explore/circuit-general/cores` from this directory. The scalar solver is pinned to the same convention as the [bare prism calculation](prism_q_exact_and_four_loop_bare_closure.md).
