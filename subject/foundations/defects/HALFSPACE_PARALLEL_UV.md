# All-loop nonzero mixed half-space UV-face kernels

This gives a simple graph at each loop order with an explicit nonzero **normalized** \(\mathbb C\times\mathbb R_{\ge0}\) image-kernel limit. The result is for the repo's Schwinger heat forms, not a claim about boundary renormalization, contact terms, or an arbitrary physical action.

## Exact graph factorization

Take \(P\ge1\) parallel internally disjoint paths between the same two fixed endpoints in the holomorphic and real normal directions. Let the distinguished path, ordered first, have three edges, and the other \(P-1\) paths two edges each. Then \(N=2P+1\) and the graph has loop number \(P-1\). Orient all paths from the first fixed endpoint to the second. Within each direction order integrated vertices by path, following the forward order. Endpoint differentials vanish. On each path use uniform real image sign according to the [repository convention](../boundary/BOUNDARY.md), so each interior vertex has \(\chi=-1\) and the projected real sources are \( \cos(2\kappa u)\).

The spatial Gaussian and image expansions decouple by paths because the common endpoints are fixed in every direction. They give a degree-two Schwinger form on each path's own edge times: one relative row from each direction. The original holomorphic current words also factor by paths, even at finite heat cutoffs. The only global sign relative to the wedge of the per-path forms is
\[
(-1)^{\sum_{j<k}(n_j-1)(n_k-1)}=(-1)^{\binom{P-1}{2}},
\]
where \(n_j\) are path lengths. In fact the local integrated-coordinate blocks have even degree \(2(n_j-1)\), so moving them past the per-path leftover forms gives no sign; reordering the local branch-major integrated blocks to the global direction-major order crosses the real interior coordinates of branch \(j\) with the holomorphic interior coordinates of branch \(k\). The distinguished branch contributes no crossing parity since its interior count is two.

A lower Schwinger face on a two-edge branch leaves just one independent edge time on that branch; its degree-two form restricts to zero, already at finite \(\varepsilon\). Hence every contributing lower face belongs to the distinguished path. With inward lower signs and the prescribed edge order, the exact normalized result on the box is
\[
K_{P}^{\varepsilon,L}=
(-1)^{\binom{P-1}{2}}\,
K_{3,\mathrm{face}}^{\varepsilon,L}\prod_{j=2}^{P}V_{2,j}^{\varepsilon,L}.
\]
Here \(K_{3,\mathrm{face}}\) is the three-edge lower-face kernel, and \(V_{2,j}\) is the full Schwinger-time volume integral of the two-edge branch form. No interchange between the two types of integrals is made. For arbitrary holomorphic words and normal Fourier sources on separated branches, the distinguished factor has the scale formula in [the Fourier path note](HALFSPACE_FOURIER_PATH_UV.md); the volume factors use its radial formula integrated over the full angular interval instead of an oriented lower face. Their scale time cutoffs are \(\varepsilon/\min q\le s\le L/\max q\) for fixed ratios. The positive real or holomorphic separation in an image channel gives domination at \(s=0\), and the radial \(s^{-3/2}\) factor gives domination at \(s=\infty\) also with the word. This justifies both iterated limits. In this paragraph assume positive total squared separation in each image channel; no collision limit is claimed.

## Explicit nonzero result

Use Neumann images on every oriented edge, set both tangential endpoints to zero, and set the normal endpoint heights to \(A=1,B=1/2\). The two image displacements are \(R=1/2,3/2\), with positive image weights. Take no current words. In the distinguished three-edge path, give its second interior vertex holomorphic source \(1\) and its first interior vertex normal Fourier momentum \(\pi\), with other sources zero. On each two-edge path give its sole interior vertex holomorphic source \(1\) and zero normal momentum.

For a two-edge volume factor, in coordinates \(s>0,\ 0<r<1\), the holomorphic row contributes \(-dr\), and the normal row contributes \(R e^{-R^2/s}ds/s^{3/2}\). The fixed-vertex exterior sign of these two rows is \(+1\), and \(dt_1\wedge dt_2=-s\,ds\wedge dr\). Thus the signed volume of each channel is
\[
-R\int_0^\infty e^{-R^2/s}s^{-3/2}ds=-\sqrt\pi
\]
and the image sum is \(-2\sqrt\pi\).

For the distinguished path write its cumulative angular coordinates as \(0\le p_1\le p_2\le1\). The holomorphic row in the radial form contributes \(dp_2\); there is no holomorphic endpoint displacement, so the term with a holomorphic radial row vanishes. Averaging the signed first normal momentum at fixed endpoint image gives a cosine. The other normal factor after integrating the radial time to infinity is
\[
\frac{\sqrt\pi}{R}
e^{-2\pi R\sqrt{p_1(1-p_1)}}\cos(2\pi R p_1)
\]
times \(R\) from the radial one-form, with \(e^{2i\pi A}=1\). The oriented facet integral of \(f(p_1)dp_2\) on the triangle is \(\int_0^1 f(t)\,dt-f(0)\). The integrand \(f=e^{-2\pi R\sqrt{t(1-t)}}\cos(2\pi Rt)\) satisfies \(f(1-t)=-f(t)\), since \(2\pi R\) is an odd multiple of \(\pi\), and \(f(0)=1\). The inward normalized sign of the three-edge path form is \(-1\) in these angular coordinates, yielding \(+\sqrt\pi\) per image channel. The distinguished factor is thus \(+2\sqrt\pi\), and exactly
\[
\boxed{\lim_{L\to\infty}\lim_{\varepsilon\downarrow0}K_P^{\varepsilon,L}
       =(-1)^{\binom P2}(2\sqrt\pi)^P\ne0.}
\]
This family has no multiple edges. The normal momentum is essential to this construction: replacing it by zero would kill the distinguished UV integral by the zero-momentum result.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_halfspace_parallel_uv.py

The replay builds the global signed incidence matrices for one and two loops, independently sums every image pattern and Gaussian exterior cofactor, and compares every possible missing-time component with the path product. It also checks separately the angular oddness and the full-volume normal moments for both endpoint-image displacements.
