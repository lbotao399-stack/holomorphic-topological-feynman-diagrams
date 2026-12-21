# Complete positive single-edge tails by tilted Jensen

The earlier spherical certificate integrated the full degree-ten cube of the three positive moving-edge series. The later \(n_i=11\), \(n_j,n_k\le1\) correction was the first slice of a disjoint positive remainder. Here we lower bound the *whole* tails \(n_i\ge11,\ n_j,n_k\le1\), with only two moments per edge. This replaces, rather than adds to, the earlier first-slice contribution.

Write \(z_i=(1+\mathrm{dot}_i)/2\in[0,1]\), moving doubled weights \(b_i\in\{2,2,1\}\), and \(c_n^{(b)}=(b/2)_n/n!\). With \(P_j(z)=1+c_1^{(b_j)}z\), the three disjoint omitted families have moving kernel
\[
 \left(\sum_{n\ge11} c_n^{(b_i)}z_i^n\right)\prod_{j\ne i}P_j(z_j),\qquad i=1,2,3 .
\]
For \(b=2\) the high-edge sum is exactly \(z^{11}/(1-z)\); for \(b=1\), ratios \(c_{n+1}/c_n=(n+1/2)/(n+1)\) increase with \(n\), so the high-edge sum is bounded below by \(c_{11}^{(1)} z^{11}/(1-(23/24)z)\). In either case put \(q_i=1\) or \(23/24\). Under the positive normalized measure of the three sites (their fixed-anchor edge factors are retained exactly), let \(m_l=\mathbb E[z_i^{11+l}\prod_{j\ne i}P_j(z_j)]\), \(l=0,1\). The tilted \(z_i^{11}\prod P_j\) measure is positive, so Jensen for \(z\mapsto(1-q_i z)^{-1}\) gives
\[
 \mathbb E\!\left[\frac{z_i^{11}\prod_{j\ne i}P_j(z_j)}{1-q_i z_i}\right]
 \ge\frac{m_0^2}{m_0-q_i m_1}.
\]
Any value at the coincident-direction endpoint can be defined by monotone limit; the nonnegative comparison and tilted measure argument remain valid. The tilted mean is strictly below one because the site measures are nonatomic and positive on nondegenerate directions. Directed evaluation uses only the positive lower endpoint of \(m_0\) and positive upper endpoint of \(m_0-q_i m_1\).

Each moment is exactly a finite triangle contraction of site moments and transverse \(S^3\) angular moments, as in the degree-ten proof. In particular the whole heavy endpoint tail is summed by a positive resolvent bound rather than integrating a long sequence of high-degree signed expansions. The checker uses common scaled-beta series cutoff \(K=2048\) and 13,377 directed contractions for the six moments; hosted runtime about 2.7 seconds, plain Node BigInt.

The certified whole-tail lower for the three omitted families, in units of the spherical integral \(S\), is at least \(0.0000466073678313256258665068559984629696\). The individual contributions are at least \(0.00003021038442098,\ 0.00001326141323840,\ 0.00000313557017192\) (rounded downward). This is over 6.8 times the earlier first-slice value from otherwise the same three families. In physical normalization the contribution is at least \(0.0664384284553738244551886492729546398429\).

Adding this **once** to the audited original degree-ten cube endpoint \(S\ge0.0005407334605964223594381781434996288734\) gives
\[
 \boxed{19.58934<P+Q<26.556.}
\]
The directed lower endpoint is \(19.5893439216311447893352314971734229091658\). The checker k5_mixed_cycle_whole_positive_edge_tail_lower.cjs takes the original endpoint as a recorded constant, as the previous correction did. The old \(19.53260\) first-slice lower is superseded and not an additional addend. No proposed independent sign-conditioned lower was added. Increasing the order of the tilted resolvent lower via affine trial polynomials is possible in principle, but at the current directed moment precision their signed quadratic expressions magnify cancellation; the certified result uses only the constant trial/Jensen comparison above.
