# Nine-star structure: the two new universal slots are single-cosine moments

This note contains the structural reduction and an exact ordinary MZV evaluation for the weight-thirteen slot only. It does not assert a nonzero graph coefficient for either slot.

For \(\mathcal B_{1,1,1}\), let \(A=\int X^5d\mu_4\), \(B=\int X^4Yd\mu_4\), and \(C=\int X^3Y^2d\mu_4\). Reflection pairs these with their swapped moments. Inversion kills \(A\), and on \(X^3Y^2\) gives \(C=-C+2B-A\), so \(C=B\). Since
\[
 I_2I_3=2X^5-5X^4Y+2X^3Y^2+2X^2Y^3-5XY^4+2Y^5,
\]
it follows that \(\int I_2I_3\,d\mu_4=-6\int X^4Y\,d\mu_4\). The other new slot \(\mathcal B_{2,0,1}\) likewise equals \(-6\int X^2Y\,d\mu_6\), by the cubic invariant argument already verified for \(m=4\). Under inversion \(X^{p}Y\mapsto X^{p}Y-X^{p+1}\) for even \(p\). Thus the two full-plane moments are exactly \(-12\int_{\rm disk} X^{p}Y+6\int_{\rm disk}X^{p+1}\) in their respective bare measures, with \((m,p)=(4,4),(6,2)\).

The common-phase one-cosine construction in the cubic invariant theorem applies unchanged, with \(j+2\) replaced by \(j+p\) in the main cosine term and overall prefactor \(-6\,2^{m+p}\); the radial correction uses \(j+p+1\) and normalization \(-3\,2^{p+1}\) relative to the bare doubled-disk moment. The remaining rational denominator and integration-by-parts structure are unchanged; the extra powers are bounded under the same endpoint estimates. The homogeneous formal weights of these level-two integrals are \(2m+p+1=13,15\), respectively. The weight-fifteen slot is not evaluated in ordinary MZVs here.


## Exact weight-thirteen evaluation

For the four-dilogarithm \(I_2I_3\) moment the all-\(N\) generic code with \(R=-6X^4Y\) gives 3,619 nonzero product-of-word coefficients (sorted transcript SHA-256 `43f48c344a8b8eb67040e288a65955673cae7f349295637f91f8a908e6a9ffa3`). Tangential endpoint shuffle leaves 1,412 finite words, up to depth five. Reading only the established depth-five Euler table is therefore sufficient: [alt13r5.prc.bz2](https://www.nikhef.nl/~form/datamine/alternating/rational/depth5/alt13r5.prc.bz2) actual size 20,035,057 bytes (the index page size is stale), 16,812 finite rows, compressed SHA-256 `202d4c3159c3cf695ada0c4746218a56be112969d4a2d228f712a100d0963b44`. Apply the same exact convention and read every rational coordinate, including FORM continuations. The independent ordinary [complete weight-thirteen table](https://www.nikhef.nl/~form/datamine/mzv/complete/mzv13.prc.bz2) identifies the standard low-depth ordinary candidate list (SHA-256 `2e5ed925b29cb9c5dadf87a7055e57ad8875d49d48c4c491e5374b20f6ad304c`); compress even powers into single even zetas before shuffling so each ordinary candidate stays below the Euler table's depth bound. Elimination in those sixteen ordinary candidates has exact zero residual in the Euler table coordinates and yields, in strict descending convention,
\[
\begin{aligned}
\mathcal B_{1,1,1}={}&-1214183520\zeta(11)\zeta(2)+\frac{386724422412}{175}\zeta(13)
  -\frac{1227270528}{7}\zeta(4)\zeta(9)+\frac{141357312}{7}\zeta(6)\zeta(7)\\
 &-\frac{269402112}{5}\zeta(8)\zeta(5)-65774592\zeta(10)\zeta(3)
 +10222848\zeta(3)\zeta(5)^2+7796736\zeta(3)\zeta(7,3)\\
 &+54945216\zeta(3)^2\zeta(7)-\frac{73944576}{5}\zeta(5)\zeta(5,3)
 -\frac{237769344}{175}\zeta(5,5,3)-\frac{35339328}{7}\zeta(7,3,3).
\end{aligned}
\]
The exact replay is `period_nine_star_weight13_ordinary_replay.py`. The independent `period_nine_star_single_cosine_quadrature.py` cross-checks the direct plane measure, the raw \(X^4Y\) moment, and the full-polynomial generic contour double integral. They converge to approximately \(-9983.88141318\) for this moment. The weight-fifteen slot, with six dilogarithms and the cubic invariant, evaluates numerically to approximately \(3171.729595254\); no ordinary vector for that slot or numeric independence is claimed.

An independent cold replay authenticated the published depth-five table, matched all twelve nonzero coefficients, and checked the zero residual. The target occupied 19 formal table coordinates before the exact reduction.
