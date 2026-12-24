# Independent equal-cut replay for an edge-decorated diamond

An independent equal-cut replay also tests a genuinely side-decorated placement. Take \(m=2\) and assign exactly one holomorphic derivative to the first edge in the \(y\) branch, with all other derivative orders zero. Test the full oriented sum on \(z_xz_yz_z\) times the symmetry-invariant Gaussian from the signed diamond replay, and normalize by \(-i\pi^{9/2}\). The exact formula predicts \(2\pi/15\). Compute the marks instead directly at equal cutoff. The central mark gives
\[
C=\int_0^{1/2}\!\int_0^{1/2}
\frac{p(1-2p)(1-2q)}{\sqrt{pq}(1+p+q)^{7/2}}\,dp\,dq .
\]
The extra \(p\) is the Schwinger factor \(s\alpha=p\) from pairing the first-side derivative multiplier with the central complex holomorphic test factor. The residual-only term from that multiplier vanishes because the alternating factor already requires the single residual holomorphic factor of the \(y\) test.

For a side mark, use the same variables \(S,v,p\) as in the preceding equal-cut replay: \(v=T/(1+T)\) from the partner of the marked edge and \(p=PQ/(P+Q)\) from the other branch. In the two marks on the same branch as the decoration, the additional Wick scalar multiplier is \(v\). On the marked decorated edge this is the conditional ratio from pairing \(\bar z_y\) in the heat derivative; on the other edge it is the Schwinger factor \(T(1-\alpha_y)=v\) from the decorated surviving propagator. In the marks on the other branch the additional multiplier is \(p\), from the decorated first edge on the intact branch. The term obtained on reflection from \(z_x^2z_z\) still vanishes because the marked branch's alternating factor requires a matching residual. These give
\[
S(w)=\int_0^{1/2}\!\int_0^{1/2}
\frac{\sqrt v (1-2p)w}{\sqrt p(v+p)^2}
\left(\frac{2}{3(1+v+p)^{3/2}}-\frac{2}{5(1+v+p)^{5/2}}\right)\,dv\,dp ,
\]
with \(w=v\) or \(w=p\). Here the radial central edge is undifferentiated, so the \(S\)-integral is \(\int_0^1 S^{1/2}/(S+v+p)^{7/2}dS\); its elementary evaluation gives the displayed bracket. The equal-cut total is \(C+2S(v)+2S(p)=2\pi/15\) to 29-digit agreement by direct square and polar-reduced quadratures, without using the side-first formula in the quadrature. Thus the exact certificate now includes independent non-central derivative placements, beyond its exact chain-rule checks.

Run `python -B subject/foundations/bv/marked/verify_holomorphic_diamond_equal_cut_side_derivative.py`.
