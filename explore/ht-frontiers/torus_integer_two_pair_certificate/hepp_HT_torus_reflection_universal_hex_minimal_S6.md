# Universal fourth/fifth Watson spin bound and exact hexagonal minimal order

Use the reflection-odd, equal-source-norm paired scalar family, and one unmatched reciprocal mode. Its integer labels n,j are nonzero with \(n\ne\pm j\). After normalizing the reciprocal length, use \(p=(a+b)_x\), \(q=(a-b)_x\), \(P=|a+b|^2\), \(Q=|a-b|^2\) (scalar source norm variables), \(d=\kappa(a-b)\), and \(K=2\pi\) as the integer-endpoint phase marker. The full exact relative Watson coefficients are
\[
\begin{aligned}
S_2&=-104\kappa pq/27,\\
S_3&=-65\kappa pq/9,\\
S_4&=\kappa pq\left[-\frac{455}{144}
+\frac{2K^2}{243}\{968(p^2+q^2)-369(P+Q)\}\right],\\
S_5&=\kappa pq\left[\frac{455}{384}
+K^2\left\{\frac{1694}{27}(p^2+q^2)-\frac{9589}{324}(P+Q)\right\}\right].
\end{aligned}
\]
These are the complete K coefficients, not only the top-phase portions. In particular \(S_2,S_3\) are spin two, and \(S_4,S_5\) are supported only at spin two and spin four. Consequently all four sums vanish on any hexagonal shortest shell with three unmatched pairs.

Combined with the previous nonzero general physical top-spin coefficient of S6, this proves the exact classification of the first power on such hex ties: the non-rotationally-matched reflection sources start at **S6**, i.e. physical power \(\rho^{13/2}\) times the shortest Poisson exponential. If the source axes match the hex rotation they vanish identically, by the exact cyclic cancellation. The previous square result is unchanged: nonmatching square ties start at S4, i.e. \(\rho^{9/2}\). This is a theorem about the stipulated paired scalar family and its real-subtracted correction, not a claim about arbitrary holomorphic-topological graphs.

## Why only two phase powers are needed

The distinct-node top-phase argument gives maximal Laurent degree j−2 at relative order h^j. Only even K powers survive: perform conjugation and \(y\mapsto-y\) together with \(K\mapsto-K\) in the exact cubic residue. The inversion symmetry of H changes the odd x derivative by exactly the sign needed to compensate coefficients of i; the phase becomes its conjugate. The real integrated coefficient is therefore even in K.

No power below K⁻² can appear: each center factor uses one K and has simplex degree one, and each V factor uses K² and has simplex degree at most two. The simplex moment at vertex r uses K^(-2-d) for a derivative of degree d. To get K⁻² one must differentiate the homogeneous simplex degree-k part of the K^k polynomial k times. That term is independent of the selected vertex e_r, so its full sum is the same constant-coefficient derivative of \(\sum_r\prod_{s\ne r}(n_r-n_s)^{-1}=0\). Hence K⁻² also vanishes. The simple m2 multiplier is analytic in K²h² and produces no negative powers. This leaves only K⁰ and K² in S4 and S5, with only K⁰ for S2/S3.

For each retained phase power \(K^\ell\) with d fixed as \(a-b\), a common rescaling of sources by s (and thus d by s) multiplies the evaluated coefficient by \(s^{\ell+2}\). Indeed H is bilinear in d and the multiplier source; center/variance factors scale with the same count as their K powers, and the exact differentiated divided-difference factor scales with its inverse K degree. This is a statement about the rational integer-endpoint coefficient, not rescaling a physical nonintegral phase. It permits exact normalization q=1 because unmatched modes have q≠0. Parameterize the remaining transverse sum by S:
\[
n=(p+1)/2,\quad j=(p-1)/2,\quad
A=(S-p/S)/2,\quad B=(S+p/S)/2,\quad d=(1,-p/S).
\]
Equal norms are then automatic; \(P=p^2+S^2,\ Q=1+p^2/S^2\). No admissible unmatched mode is lost: if S=0, equality gives p=0 and the mode lies on a matched eigenline.

## Cold exact replay and scope

The executable below derives both triple residues from their Cartesian rational multipliers, expands through weighted Gaussian order \(r^{10}\), contracts exact Gaussian moments, and evaluates the two distinct-node simplex groups via rational Laurent denominators. All polynomial rings are over the exact Gaussian rational field. In the selected phase powers the label denominator differences are only ±1, ±p, ±(p±1), so a fixed safe common denominator suffices. The transverse inverse S is represented as a separate variable Z and reduced exactly after multiplication. The final division asserts all residual p-dependent denominators cancel. The simple m2 contribution includes the full finite-radius derivative \(H_u\); at its simple pole \(J=3\) and \(H_u=H_0[-M+4(x_a^2+x_b^2)/9]\). All eight exact coefficient assertions pass, including S2/S3 normalization controls. Restoring q by source homogeneity gives the displayed full formulas.

In angular variables \(pq=\sqrt{PQ}\cos\theta\sin\theta\) and \(p^2+q^2=P\cos^2\theta+Q\sin^2\theta\), so their only spin content is exactly as claimed. The nonzero top K⁴ spin-six result, algebraicity and real \(\pi\) transcendence from hepp_HT_torus_reflection_top_Watson_harmonics_general.md complete the nonmatched hex case. The result uses the exact residue computation, not a transfer from ordinary Taylor angular degree through coinciding shifted poles.

Standalone [exact replay](hepp_HT_torus_reflection_universal_hex_minimal_S6_replay.py).