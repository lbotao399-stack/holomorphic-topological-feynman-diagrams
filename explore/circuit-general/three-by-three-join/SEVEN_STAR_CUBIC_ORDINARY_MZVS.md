# Cubic invariant at seven independent stars: a one-cosine angular reduction

For the invariant measure \(d\mu_4=-\tfrac12 F^4s^{-2}d^2z/\pi\) on the plane and \(X=\log|z|^2,Y=\log|z-1|^2\), the first new seven-star moment beyond those already appearing at six stars is \(\mathcal B_{1,0,1}=\int (X+Y)(2X-Y)(X-2Y)d\mu_4\). Reflection swaps \(X,Y\); inversion sends \((X,Y)\) to \((-X,Y-X)\) and fixes the measure. Thus \(\int X^3=\int Y^3=0\) on the full plane and \(\int X^2Y=\int XY^2\). To pass to the unit disk one must **not** double \(X^2Y\) by itself: the inversion shift makes the exact result
\[
 \mathcal B_{1,0,1}=-12\int_{|z|<1} X^2Y\,d\mu_4+6\int_{|z|<1}X^3\,d\mu_4.
\]
In particular the normalization needs a radial-log-cube correction.

Use \(Y=-2\sum_{k\ge1}r^k\cos(k\theta)/k\) and \(X=2\log r\). The first term is thus 48 times the *doubled-disk* sine-product integral with an extra cosine series and two radial-log insertions. In the angular sign formula, append a cosine sign \(\eta=\pm1\) without a factor \(\eta\), and project onto even \(\sum_i n_i+k\). The sine-to-angular-sign prefactor is half the corresponding sine-only one (one additional Fourier factor \(1/2\)). The generating rational contour integrand from the bare moment acquires
\[
 \sum_{k\ge1}\beta^{k-1}\cos(k\theta)
    =\tfrac12\left(\frac{w}{1-\beta w}+\frac1{w-\beta}\right),\qquad w=e^{i\theta}.
\]
Consequently the normalized coefficient kernel has factor 8 (rather than 4) multiplying the common residue sum. There are two types of center: the \(m\) sine poles, with one additional cosine leaf; and the single cosine pole \(\beta\), where its residue is \(1/2\). Use a common phase contour for all \(m+1\) arguments before splitting, exactly as in the bare theorem; averaging phase ranks preserves the even contact terms.

At a sine center \(C\), the special cosine leaf is the elementary integral of the displayed factor in its radial variable up to \(r\), giving in the phase limit
\(\tfrac12[\Re\operatorname{Li}_1(r/C)+\operatorname{Li}_1(Cr)+i\pi\,\mathrm{sgn}(c_k-c_i)]\).
Unlike a sine leaf this has no \(1/(1-C^2)\) factor. A cosine center has residue numerator \(C(1-C^2)^{m-2}/2\) and \(m\) ordinary sine leaves, so both variants have the same final square denominator as the bare family. The logarithmic bounds of the common-contour theorem extend: the special plus-sign leaf is bounded by a constant times \(1+|\log(1-x)|+|\log(1-xv)|\) near the corner, while the two extra radial powers make the square denominator integrable. The bare correction with three extra radial powers is likewise integrable.

With \(m=4\), \(x=C/r,v=r^2,T=-\log x,L=-\log v\), let
\[
 E_\ell=\Re\operatorname{Li}_{\ell+1}(1/x)-\operatorname{Li}_{\ell+1}(xv)+i\pi u T^\ell
 \quad(\ell=0,1),\qquad
 C_0=\Re\operatorname{Li}_1(1/x)+\operatorname{Li}_1(xv)+i\pi u .
\]
Write angle brackets for the uniform polynomial average over \(-1<u<1\). The first term of the disk decomposition is exactly \(-24\,2^m\) times the double integral with measure \(x\,dx\,dv/(1-x^2v)^2\) of
\[
 \begin{split}
 &m\sum_{\ell=0}^{m-1}\binom{m-1}{\ell}\sum_{q=0}^1
   2^{-(j+2)}T^qL^{j+2}\langle E_0^{m-1-\ell}E_1^\ell C_0\rangle,
   \qquad j=m-\ell-q,\\
 &\text{plus}\qquad
 \sum_{\ell=0}^m\binom m\ell\,2^{-(j+2)} L^{j+2}
   \langle E_0^{m-\ell}E_1^\ell\rangle,\qquad j=m-\ell .
 \end{split}
\]
For the second disk term apply the bare angular-residue theorem with three additional radial logarithms, i.e. replace \(2^{-j}L^j\) by \(2^{-j-3}L^{j+3}\), and multiply by \(-24\) (since \(6X^3=-48(-\log r)^3\) on the disk, or \(-24\) in its doubled-disk integral).

Both contributions have weight-ten numerator and the same rational kernels as the bare proof. The \(v\)-integration by parts and parameter reduction therefore give a homogeneous formal level-two weight-eleven evaluation. This does not imply numerical independence or irrationality. Independent 96-node quadrature controls are \(-784.8321010720247\) from the double reduction and \(-784.8321010763193\) through direct whole-plane quadrature (the direct symmetry-reduced formula gives \(-784.8321010763061\)).


## Exact ordinary weight-eleven result

The replay now evaluates the cubic invariant exactly, in strict descending MZV convention:
\[
\begin{aligned}
\mathcal B_{1,0,1}={}&\frac{58084992}{5}\zeta(11)-7091712\zeta(2)\zeta(9)
-\frac{4727808}{25}\zeta(2)^2\zeta(7)+\frac{3151872}{35}\zeta(2)^3\zeta(5)\\
&-\frac{19243008}{175}\zeta(2)^4\zeta(3)+331776\zeta(3)\zeta(5,3)
+746496\zeta(3)^2\zeta(5)-\frac{787968}{5}\zeta(5,3,3).
\end{aligned}
\]
The exact polynomial/word replay `period_seven_star_cubic_invariant_euler_replay.py` gives 2,069 nonzero coefficients of products of endpoint words. Ordered JSON SHA-256 is `01d7d63ae2be146aaa1e550c13968ecbc7e0e340a6e8968550da36773af429ad`. The additional radial-log cube in the first section is included in the same formal algebra before collecting coefficients. The separate midpoint numerical evaluation of that word vector gives \(-784.8321009818228\) at double precision (cancellation), consistent with both direct quadratures.

The streamed exact reduction `period_seven_star_cubic_invariant_ordinary_replay.py` authenticates the published [all-depth rational Euler weight-eleven FORM table](https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt11.prc.bz2) (51,022,344 compressed bytes; SHA-256 `7a03980678d6026126b5a7c3030a4078379dbec56c09d960c9f29921fe31e816`; 78,732 finite rows). It uses the same endpoint shuffle regularization, \(G\)-to-\(H\) signs, FORM continuation parsing and formal-coordinate checks as the two six-star evaluations. All 679 selected rows were found; selected-row identity and per-row digest manifest SHA-256 is `896a72f0e3d0431570232bb0bd7ae5c16d930242dbf439e9e340c6134752c67c`. The internal exact check \(\zeta(3,1)\zeta(7)=\zeta(4)\zeta(7)/4\) passes. The verified residual vanishes on the nine ordinary Hoffman candidates:

| Index tuple | Coefficient |
|---|---:|
| (2,2,2,2,3) | 40948272479010816/3130084475 |
| (2,2,2,3,2) | −65097679543492608/3130084475 |
| (2,2,3,2,2) | −478543224246386688/15650422375 |
| (2,3,2,2,2) | −13345521425620992/3130084475 |
| (2,3,3,3) | 10621891584/6125 |
| (3,2,2,2,2) | 313286252606521344/15650422375 |
| (3,2,3,3) | 10495236096/6125 |
| (3,3,2,3) | 10492084224/6125 |
| (3,3,3,2) | 10137747456/6125 |

The compact expression follows by ordinary binary-word duality and the separate [ordinary weight-eleven FORM table](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv11.prc.bz2) (6,883 compressed bytes, SHA-256 `e04871a5322d8566af5b7ab5ecf4fc1dc2c8c58676f81f7a630b42a9754b4439`), using `period_seven_star_cubic_invariant_compact_replay.py`. Both tables accompany [the MZV Data Mine of Blümlein, Broadhurst and Vermaseren](https://arxiv.org/abs/0907.2557). No conjecture of numeric independence is needed; every coefficient identity is a formal coordinate match.

For \(N=7\), the universal library bounds are \(2i+3j\le3\) at \(a=1\), \(2i+3j\le1\) at \(a=2\). Thus this closes the last universal slot of the independent-star reduction through seven leaves; it does not solve the remaining arbitrary ordinary residues or claim anything about the next universal slots at eight leaves.


## An actual convergent K3,7 source with nonzero cubic-slot coefficient

At integer \(q=4\), take the bare \(K_{3,7}\) with six leaves of position-power triple \((2,2,1)\) and one \((2,2,2)\) relative to the three hubs; the scalar powers are the edgewise complements \(4-b_e\). All proper induced-face inequalities are strict, verified exactly by exhaustive finite subset enumeration. Under the original period normalization (including the \(\prod_e\Gamma(b_e)/\Gamma(4)\) coefficient) its universal cubic-moment coefficient is
\[
  -\frac{529}{2853760000}.
\]
The result is the same under every one of the six ordered anchor choices and was independently matched in one anchor by the full lower-degree diagonal reduction.

The standalone `period_seven_star_cubic_actual_graph_replay.py` uses a degree argument to isolate this coefficient without evaluating any ordinary residues. The last simple diagonal before generating \(I_3\) has three \(F\)-factors and four remaining log factors, hence total factor degree seven. Each triangle contributes at most one factor, and \(\partial F\) preserves factor-degree when it replaces an \(F\) by a log; differentiating a log strictly decreases it. Thus only the maximal factor-degree part of the original product, and only the \(\partial F\) terms during pole lowering, can contribute. At a simple diagonal its polynomial and higher-pole coefficients in the conjugate variable cannot contribute at this degree because removing them by the rational tangential primitive differentiates a log (the \(\partial F\) tangential term is ordinary). The quotient at the two ordinary simple poles and the odd moment identity are then precisely those of the arbitrary-\(N\) theorem. At cubic log degree the \(S_3\) averages of \(X^3,Y^3\) vanish and those of \(X^2Y,XY^2\) equal \(-I_3/6\), yielding the displayed coefficient. This identifies a real scalar-period input in which the slot occurs, not an assertion of numerical independence after inserting its MZV evaluation; its separate ordinary-residue part has not been evaluated here.


An independent streamed replay matched both hashes, the exact ordinary reduction and compact vector. A separate cold run of the actual graph replay matches the cubic coefficient in each ordered anchor. The high-precision evaluation of the compact ordinary expression gives −784.8321010763059172838402984109789184683…; it is a numerical control, not a proof of precision for the direct-plane quadrature.
