# A nonzero all-loop UV-face family in a two-real-dimensional quadrant

This gives nonzero cutoff-removed **separated fixed-vertex** kernels in a corner with two topological directions. It does not contradict vanishing theorems for the flat local bulk operations, where the external configuration, rooted Gaussian and collision assumptions are different. No physical counterterm or corner contact distribution is asserted.

## Graph and source data

Use \(\mathbb R_{\ge0}^2\), with the two directions ordered \(1,2\), Neumann image forms in both, and fixed endpoints \(A=(1,1)\), \(B=(1/2,1/2)\), with endpoint differentials zero. Take \(P\) internally disjoint paths between them, one of length three and \(P-1\) of length two, in this order, with all edges forward. This is a simple graph with loop number \(P-1\). On a two-edge branch put real projected Fourier source \(\pi\) in direction 2 at its interior vertex and zero in direction 1. On the distinguished path put source \(\pi\) in direction 1 at interior vertex 1 and \(\pi\) in direction 2 at interior vertex 2; other entries are zero.

The two directional Gaussians on each branch have one relative row apiece. Thus the [product argument](HALFSPACE_PARALLEL_UV.md) applies with degree two in each branch, regardless of whether either direction is holomorphic. At finite cutoffs every lower face on a length-two branch is zero, and the exact normalized UV kernel is the product of the distinguished lower-face factor with the \(P-1\) ordinary full-volume factors, times \((-1)^{\binom{P-1}{2}}\). Integrated spatial variables on different paths decouple because the endpoints are fixed.

## Two-direction radial limit

For each direction separately the signed switching and source projection give the two endpoint images from the [normal Fourier calculation](HALFSPACE_FOURIER_PATH_UV.md), with real displacement \(R\in\{1/2,3/2\}\). Averaging over the two internal-source signs replaces phases by cosines, and replaces a factor \(-i\kappa\,dp\) times the phase by \(\kappa\sin(\text{phase})\,dp\). In this example the phase \(2\pi(1-Rp)\) yields \(\cos(2\pi Rp)\) or \(-\sin(2\pi Rp)\), respectively. Each single-direction dynamic form prior to sign averaging has radial part \(R\,ds/s^{3/2}\) and angular part \(-i\kappa s^{1/2}dp\), times its Gaussian phase. Since exactly one radial differential is needed, their wedge has radial weight \(s^{-1}ds\) times
\[
e^{-\rho/s-sF},\qquad \rho=R_1^2+R_2^2>0,\qquad
F=\sum_{\substack{c\text{ with}\\\text{nonzero source at }p_i}}
       \pi^2 p_i(1-p_i).
\]
The purely angular wedge on the distinguished branch vanishes on an angular facet and makes no additional cutoff-limit contribution: dominated convergence applies at finite \(L\) since \(\rho>0\) uniformly over the four image channels. The unrestricted scale moment is
\[
\int_0^\infty e^{-\rho/s-sF}\,\frac{ds}{s}=2K_0(2\sqrt{\rho F})
\qquad (F>0),
\]
using the positive-integral convention for the modified Bessel function. Its logarithmic growth as \(F\downarrow0\) also follows by bounding the integral over \(s\in[1,1/F]\) by \(|\log F|\) and bounding the rest. On each distinguished angular facet \(F>0\) except at endpoints, as it is on the open ordinary angular interval. On each open facet or interval, its nonzero summands are positive multiples of \(p(1-p)\) in an affine parameter \(p\in(0,1)\). This gives a logarithmic majorant integrable at both endpoints. Thus the actual iterated limit exists, not just the pointwise finite-time form.

## Evaluation and sign

Write
\[
V=\sum_{R,S\in\{1/2,3/2\}}2\pi R\int_0^1
 \sin(2\pi S p)K_0\!\left(2\pi\sqrt{(R^2+S^2)p(1-p)}\right)\,dp.
\tag{1}
\]
This is the ordinary full-volume branch factor. In fact the first real direction has only the \(R\,ds/s^{3/2}\) part; the sine from sign-averaging the second contributes \(-\pi\sin(2\pi S p)\,s^{1/2}dp\). The orientation of two edge times relative to \((s,p)\) is negative, so the product gives the positive coefficient of (1).

On the distinguished angular triangle \(0\le p_1\le p_2\le1\), the radially integrated form prior to its overall orientation sign has the factor
\[
2\pi K_0(2\sqrt{\rho F})
 [\,S\sin(2\pi R p_1)\cos(2\pi S p_2)\,dp_1
  -R\cos(2\pi R p_1)\sin(2\pi S p_2)\,dp_2\,] .
\]
The oriented triangle boundary is \((0,0)\to(1,1)\to(0,1)\to(0,0)\). The diagonal integral cancels after summing \((R,S)\) and \((S,R)\), and is zero individually if \(R=S\). On \(p_2=1\) use \(\cos(2\pi S)=-1\), while on \(p_1=0\) the cosine is \(+1\); each oriented edge contributes \(V\) after the image sum. The normalized sign of the three-edge two-direction path is \(-1\) in these angular coordinates, as in the holomorphic-real path (all individual relative-incidence and heat signs depend only on path length and direction order). Thus the distinguished branch equals \(-2V\).

The positive number \(V\) is nonzero without numerical evidence. The sine in (1) is symmetric around \(1/2\) for the given half-integer \(S\), and the Bessel factor is positive and decreasing on \(p\in(0,1/2]\). Integrate by parts against the nonnegative primitive \((1-\cos(2\pi Sp))/(2\pi S)\) on this half interval. Its product with the logarithmic weight vanishes at zero, its value at \(1/2\) is positive, and the integral term has nonnegative sign. This proves that every image channel contributes strictly positively to \(V\). Consequently the exactly specified normalized cutoff-removed kernel is
\[
\boxed{K_P=(-1)^{1+\binom{P-1}{2}}\,2V^P\ne0 .}
\]
Equation (1) is an exact single-integral Bessel representation with a proof of positivity; no reduction of \(V\) to a simpler named constant is claimed.

## Replay

Run: OPENBLAS_NUM_THREADS=1 python -B subject/foundations/defects/check_quadrant_parallel_uv.py

The independent implementation sums the literal signed Gaussian incidence cofactors for both directions and checks every lower-time component against path factorization at one and two loops. A separate direct integration of all three oriented Bessel-valued facets checks the diagonal cancellation and each edge's identification with the ordinary full-volume factor.
