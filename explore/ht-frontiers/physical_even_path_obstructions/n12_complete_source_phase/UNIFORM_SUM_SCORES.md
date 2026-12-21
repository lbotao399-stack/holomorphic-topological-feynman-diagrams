# Uniform-sum score certificates for the sourced graph kernel

Let \(f_m(u)\) be the positive density of the sum of \(m\) independent uniform \((0,1)\) variables. The exact rational replay establishes the following properties for every even \(m=4,6,\dots,16\):

- \((\log f_m)'(u)\) is strictly decreasing on \(0<u<m\).
- \(u(\log f_m)'(u)\) is nonincreasing there, constant on \(0<u<1\) and strictly decreasing on \(1<u<m\).

On a left-half unit interval \(j<u<j+1\), the density times \((m-1)!\) is the exact polynomial \(F=\sum_{k=0}^j(-1)^k\binom{m}{k}(u-k)^{m-1}\). We verify positive Bernstein enclosures for \(L=(F')^2-FF''\) and \(G=uL-FF'\) on those intervals for \(1\le j<m/2\). A cell with nonnegative Bernstein coefficients and at least one positive coefficient has strictly positive value in its interior, even if some endpoints vanish. At \(j=0\) use the exact monomial \(u^{m-1}\). Reflection gives \(L>0\) in the right half; the strictly negative log derivative there implies \((u(\log f_m)')'<0\) directly. The derivative signs extend monotonically across the knots because the density and its logarithmic derivative are continuous there. Run `python check_uniform_sum_scores.py` for the exact full default range; the replay actually needs one Bernstein cell per left-half interval at these counts.

This is a reusable acceptance criterion for the [actual twelve-loop phase proof](ALL_G_PHASE.md) and candidate higher even path counts: in a positively shifted polynomial average the translation score preserves a single down-crossing on any source region where the pure polynomial has one positive-to-negative sign change. The scale score gives the monotonicity of any such crossing. The kernel theorem by itself does not prove that a higher-count pure polynomial has that sign shape, or certify any higher-count physical amplitude. No claim is made for all \(m\).
