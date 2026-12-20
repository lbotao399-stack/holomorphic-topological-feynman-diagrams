# Exact finite highest surviving coefficient for every even fixed anchor power

Let \(q\ge2\), even \(\delta\) with \(0\le\delta<q\), \(N=2q-\delta\), \(d=q-2\), \(L=Nd\). Take the actual strict graph with \(N\) heavy moving-hub leaves of powers \((1,1,q-1)\), only edge \(01\) of position power \(\delta\) (absent if zero), and no other hub edge. Total incident position power is \(q(N+2)\), two-hub induced subsets have at most \(qk+\delta<q(k+1)\), and the three-hub cuts are strict for \(k<N\). Write \(\gamma_\delta=(\delta-1)!\) for positive \(\delta\) and \(1\) when the edge is absent. Let
\[
 D_J=[x^J]\left(\sum_{j=0}^d\binom dj^2 x^j\right)^N.
\]
Its [weight-\((2N+1)\) homogeneous part is zero](period_fixed_anchor_only_top_weight_vanishes.md). Its complete weight-\(2N\) part is \(c_{q,\delta} B(N,1)\), where
\[
c_{q,\delta}=
\frac{(-1)^q\,2\,\gamma_\delta}{(2q-2)!\,(2L-\delta+1)!}
\sum_{J=0}^L D_J
\sum_{r=0}^{\delta}(-1)^r
\binom{L-J}{r}\binom{J}{\delta-r}(L-\delta+r)!(L-r)!.
\]
The statement of the formula does not presuppose nonzero sum. All terms in the checked \(2\le q\le9\) range have sign \((-1)^q\) as coefficients, but this is not an all-\(\delta\) sign theorem.

Use the weighted-leaf numerator \(P_d=(-1)^d\sum_j\binom dj^2 K^{d-j}L_0^j\) and the same leading trial coefficient as in the [maximal bare coefficient proof](period_maximal_bare_heavy_family_closed_coefficient.md), retaining the additional degree selected by the fixed edge. The diagonal order is \(R=2L-\delta+2\). Under the local substitution \(A=-hb^2\), \(B=(1-b)(1+hb)\), \(h=(1-u)/u\), the two roots can be chosen as \(K=-hb(b-1)\) and \(L_0=-b(hb+1)\). Thus
\[
 P_d(A,B)^N
 =h^L b^{2L}\sum_JD_J(1-b^{-1})^{L-J}
                 (1+h^{-1}b^{-1})^J.
\]
To extract \(b^{2L-\delta}\) from \(\int_0^1 u^{2L-\delta}P_d^N\,du\), use \(r+s=\delta\) and take the beta integral of \(u^{2L-\delta}h^{L-s}\), which is \((L-\delta+r)!(L-r)!/(2L-\delta+1)!\). All contributing beta factors are convergent. The two local residues coincide by anchor symmetry; the outer sign is the angular factor times the common Stokes minus. This gives the stated sum. It recovers the previous closed forms at \(\delta=0,2\). Exact independent recurrence checks are in period_fixed_anchor_all_even_power_replay.py.
A separate cold run matched the recurrence for every allowed even power at q=2 through q=9. No complete value of these graphs follows from the high-weight formula.
