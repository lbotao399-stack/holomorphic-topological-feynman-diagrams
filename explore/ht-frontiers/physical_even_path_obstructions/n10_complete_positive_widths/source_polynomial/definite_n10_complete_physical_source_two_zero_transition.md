# Complete physical n10 two-source positive zero transition for g≥1

Same original strict signed ten-loop graph and source normalization as the complete nine-width theorem. All nine independently varied original widths have been integrated over their entire positive axes. ξ>0 and g>0 are separately selected **fixed source parameters for the integral**, not integrated variables. Signs stated below refer to the same stripped nonzero physical factor.

## Direct pure-source enclosure

With \(t=\xi/1000,\ u=1/(1000g)\), the exact complete stripped period is \(F(t,u)=\mathbb E_v R(t+uv)\), where \(R(q)=\sum_{k=0}^7r_k q^k\), \(v\) is the sum of two independent uniform [0,1] variables, and \(q=\Lambda/1000\). The complete source-zero packet already proved the real fixed g=1 threshold and the independent uniform region ξ≥19. This note gives the zero count for **all g≥1**, including a second low source zero.

For this proof the pure \(R\) coefficients are **independently integrated in pure Λ numerical mode**, not recovered by inversion of interval-valued integrated coefficients. The source lattice was reconstructed exactly from the original signed sample before any cube moment (degree bound 7 overall, b-degree 6, individual old degree 7). The direct pure coefficient at source power k multiplies the original formal Λ coefficient by \(1260\cdot1000^k\) and chooses that power only. The exact alternative deshifts the signed **integer raw compact control tensors** before integrating; both methods give the same pure source tensors. Thus no interval cancellation near t=0 is hidden. All original axes are included via the per-coefficient paired-envelope and exact-order tensor quadrature theorem; smallest r0 has a fresh tiny coefficient-specific envelope cap <2.024×10^-29, not copied from the much larger averaged-source cap. All centers/caps are exactly recorded in a small rational receipt.

The actual r coefficients have signs \((- ,+,+,+,-,-,+,-)\), in increasing degree. Only their exact directed intervals are used below; for reference \(r_0\in[-2.2448,-1.3217]\times10^{-34}\). There is no generic one-sign-change theorem for R, and no attempt to infer zero count from the sign sequence alone.

## Exact derivative and intermediate sign partition

All interval tests are over rational finite Bernstein controls. For a polynomial \(x^k\) on [a,b] at degree N, its ith coefficient is
\[
 \beta^{N}_{i,k}(a,b)
 =\sum_{j=0}^{\min(i,k)}\binom{k}{j}\frac{\binom{i}{j}}{\binom Nj}a^{k-j}(b-a)^j.
\]
All multipliers here are nonnegative on the relevant positive rectangles, so applying independent lower/upper bounds of r_k is rigorous despite coefficient correlations. For \(F\), use the exact source moments \(m_j=(2^{j+2}-2)/((j+1)(j+2))\). Its order-(7,7) bivariate Bernstein control indexed by i,j on [a,b]×[c,d] equals
\[
 \sum_{k=0}^7 r_k \sum_{\ell=0}^{k}
 \binom{k}{\ell}m_\ell\,\beta^7_{i,k-\ell}(a,b)\beta^7_{j,\ell}(c,d).
\]
The standalone standard-library rational replay computes all these directly from the directed coefficient bounds.

Actual integer/rational checks:
- On \(q\in[0,3/1000]\), the Bernstein **lower** controls of \(R'\) and \(R''\) are all positive, with minima respectively >\(1.2821\times10^{-28}\) and >\(1.8843\times10^{-24}\).
- On \(t\in[1/1000,16/1000]\), \(u\in[0,1/1000]\), all 64 bivariate **lower** controls of F are positive; minimum >\(2.0376\times10^{-30}\).
- All nonconstant coefficients of \(R(16/1000+s)\) have negative upper intervals, so \(R',R''<0\) on \(q\ge16/1000\). All coefficients of \(R(19/1000+s)\) have negative upper intervals, so \(F(t,u)<0\) whenever \(t\ge19/1000,\ u>0\).
- \(F(0,1/2000000)<0\) and \(F(0,1/500000)>0\) exactly. Finite rational endpoints and the exact small receipt, not the formatted decimals, are the evidence.

## Complete count for g≥1, and the boundary entry

For g≥1, \(u\in(0,1/1000]\). On \(t\in[0,1/1000]\) all possible \(q=t+uv\) lie in \([0,3/1000]\), so \(\partial_tF>0\), and F at \(t=1/1000\) is strictly positive by the bivariate check. On \(t\in[1/1000,16/1000]\) there is no zero by the same rectangle. On \(t\ge16/1000\) the function is strictly decreasing, positive at \(16/1000\), and negative at \(19/1000\), so has exactly one simple high root \(\xi_{\rm hi}(g)\in(16,19)\).

At t=0, F(0,u) is strictly increasing as u varies over \([0,1/1000]\), since \(\partial_uF(0,u)=\mathbb E[vR'(uv)]>0\) except notationally the endpoint u=0 is handled by the same right derivative; v>0 a.s. and R′>0 throughout its support. Thus a unique \(u_{\rm crit}\in(1/2000000,1/500000)\) makes F(0,u)=0; \(g_{\rm crit}=1/(1000u_{\rm crit})\in(500,2000)\).
- For \(1\le g\le g_{\rm crit}\), no strictly positive low root; exactly one positive root overall, the high one. At equality the other root is exactly at ξ=0, excluded as a positive physical fixed source.
- For \(g>g_{\rm crit}\), there is additionally exactly one simple low root \(\xi_{\rm lo}(g)\in(0,1)\). The physical sign is negative below it, positive between the two roots, and negative above the high root. With no low root, the physical small-source sign is positive.
- The low root enters the physical range through **ξ=0**, not by collision or by doubling of the high root. Indeed at the boundary \(\partial_tF>0\) and \(\partial_gF<0\), so implicit continuation is simple and transverse; continuity plus monotonicity shows its limit from g>gcrit is 0.

For either branch in its physical domain, implicit differentiation gives \(g^{-2}\mathbb E[v |R'|]/\mathbb E[|R'|]\). On the low branch \(|R'|=R'\) strictly increases across the v support since \(R''>0\); on the high branch \(|R'|=-R'\) strictly increases since \(R''<0\). The expectation ratio is strictly between 1 and 2 by positive monotone covariance and v<2 a.s. Thus both roots increase, with \(g^{-2}<d\xi/dg<2g^{-2}\). These quantitative branch conclusions concern actual fully integrated source zeros, not monodromy zeros or a recovery amplitude. **No complete zero count below g=1 is claimed.**
