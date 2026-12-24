# Odd fixed anchor power: both highest homogeneous weights vanish

Let \(q\ge3\), odd \(1\le\delta<q\), \(N=2q-\delta\), \(d=q-2\), and \(L=Nd\). Take only the fixed hub edge \(01\) of position power \(\delta\), with identical leaves \((1,1,q-1)\) heavy at the moving hub. This is the same strict actual scalar family as the even-power theorem but with odd \(N\). Its weights \(2N+1\) **and** \(2N\) both vanish. No statement about nonvanishing at weight \(2N-1\) follows from this alone.

The first vanishing is the [fixed-anchor top theorem](period_fixed_anchor_only_top_weight_vanishes.md). The q2 edge case is genuinely different and is treated separately below. At the next weight the universal diagonal is absent because \(N\) is odd; only the ordinary logarithmic ray \(W_{N-1}\) can occur. Initial \(F^{N-1}\log\) terms have polynomial coefficients along the diagonal and no ordinary coordinate poles. Their weight-preserving even simple-diagonal reflection is polynomial and cannot enter this ray. Hence the only possibility is exactly one \(F\)-derivative of the \(F^N\) input.

For the top input, write \(P_d(A,B)^N=\sum_{m,j}p_{m,j}(z-b)^m b^j\), with pole order \(R=2L-\delta+2\). The terms of order \(D=R-m>1\) use the normal primitive with factor \(1/(D-1)\). The \(F\)-derivative at zero contributes a coordinate factor \(1/z\); at one it contributes \(1/(z-1)\). At zero put \(r=D-1\). In \(b^j/[z(z-b)^r]\) the ordinary pole at \(z=0\) has coefficient \((-1)^r b^{j-r}/z\), while the simple diagonal term is \((-1)^{r-1}b^{j-r}/(z-b)\). For the simple pole at the second coordinate one needs \(j=r-1\); even-\(F\) reflection converts the latter contribution to one half of its corresponding same-pole ordinary cell. The resulting factor is \((-1)^r/2\) times \(p_{m,j}/(D-1)\), with common nonzero normalization irrelevant for vanishing. A polynomial component cannot yield both ordinary poles from one \(F\)-derivative. There is no original simple diagonal in this highest input for \(q\ge3\): the top numerator has degree at most \(L\) in \(z\), while obtaining an original simple diagonal would require the Taylor degree \(R-1=2L-\delta+1>L\). This bound uses \(\delta\le L\). Excluding this input is essential because a polynomial tangential primitive may have different endpoint values at the two anchors. The argument at one is the same in shifted coordinates.

Now \(j=R-m-2\), and the weighted sum \(\sum_m(-1)^{R-m-1}p_{m,R-m-2}/(R-m-1)\), up to a common sign, is exactly the local beta coefficient from the even theorem:
\[
[b^{2L-\delta}]\int_0^1 u^{2L-\delta}P_d(-hb^2,(1-b)(1+hb))^N\,du,\quad h=(1-u)/u.
\]
This follows by expanding each ordinary \(z^i b^j\) in \(z-b\) and summing the corresponding elementary binomial-beta identity; terms of \(z\)-degree above \(R-2\) do not enter. Equivalently use the same coefficient extraction \([v^\delta]\) and shift \(u=x+v/2\) as in [the centered Legendre proof](period_fixed_anchor_all_even_legendre_sign.md). After that shift the sum is even in \(v\) by symmetry \(D_J=D_{L-J}\), and shifted endpoint pieces are \(O(|v|^{L+1})\); \(\delta\le L\) here. Thus the coefficient vanishes for odd \(\delta\). The same holds at coordinate one by exchange of fixed anchors. This proves vanishing of the full weight-\(2N\) ray, not merely cancellation of one ordinary representative.

Independent filtered plane replay period_fixed_anchor_odd_two_top_vanish_replay.py tests the initial one-log contribution and one-\(F\)-derivative contribution separately; both vanish in the odd cases tested.

## Low-dimensional exception

For q=2, δ=1, each of the three leaves is exactly F/(z−b). The angular factor leaves only an original simple diagonal F³/(z−b), with no same-grade coordinate poles. Its tangential primitive has different values at 0 and 1, so the preceding absence argument does not apply. The leading weight 7 still vanishes by the fixed-anchor rule, but the second vanishing theorem above is deliberately restricted to q≥3.

[Independent filtered-plane checker](period_fixed_anchor_odd_two_top_vanish_replay.py). A separate cold recurrence verified both contributions individually through q=6.
