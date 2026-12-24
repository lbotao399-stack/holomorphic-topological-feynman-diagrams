# Which extra signed datum determines the low-source quadratic jet?

Use \(P_t(s)=10^{28}r^{-7}Q(r,rs,0)\), with \(t=1/r\), \(Q=-F\), and \(c_k(t)=[s^k]P_t\). The exact caps are \(\deg_t c_k\le7-k\). The known first two pure jets, three pure reference polynomials and the **entire** fixed-source Newton polynomial at raw \(\xi=X=1000,y=1\) do not determine \(T_1=[t^2]c_1\).

Indeed put \(D(t)=t^2(1-t)(1-2t)(1-3t)\). At any scalar \(\lambda\), add \(\lambda D(t)\) times
\[
(-Xt^2/6,\quad 1+(X+1/6)t,\quad -1)
\]
to the three coefficients \((c_0,c_1,c_2)\). The caps are respected, every known finite pure sample and first jet is unchanged, and even the quadratic and cubic jets of \(c_0\) are unchanged. The heat expectation on the existing line evaluates these three coefficients against \(1,M_1,M_2\), with \(M_1=1+Xt\), \(M_2=(1+Xt)^2+t/6\). Direct expansion gives
\[
-Xt^2/6+(1+(X+1/6)t)M_1-M_2=0.
\]
Thus every one of the existing Newton coefficients on this line, not just the quadratic aggregate, is unchanged; nonetheless \(T_1\) changes by \(\lambda\). This is a homogeneous ambiguity of the existing exact constraints, not an alternative physical graph realization. Norm-budget inequalities do not generally supply a new exact relation. At \(t_0=1/512\), the weighted absolute coefficient norms of these perturbations multiplied by \(10^{12}\) are individually smaller than the released \(V_0,V_1,V_2\); this is a size comparison of the null direction, **not** a proof that the actual interval-box solution has that much slack in each direction.

The cleanest new independent datum is one signed source-moment coefficient:
\[
T_1=10^{28}[r^4]\,\partial_\xi Q(r,0,0).
\]
Here \(\partial_\xi\) means the derivative with respect to raw \(\xi\) at zero in the exact pure source polynomial, not changing the fixed source inside an individual physical integration. Since \(c_1(t)=10^{28}r^{-6}\partial_\xi Q(r,0,0)\), this is exactly the required quadratic jet. A symbolic extractor retaining only the old signed \(r^4\xi\) monomials followed by one directed integral is enough. If one instead already has pure-linear Newton coefficients in the \(\binom{r-1}{j}\) basis, only orders \(4,5,6\) enter, with weights \(1/24,-1/8,35/144\) respectively; pre-combine them before taking absolute envelopes whenever their measure normalizations agree. Newton coefficients on the existing fixed \(\xi=1000,y=1\) line cannot substitute for these pure-linear coefficients. No new quadrature was performed, and none of these statements gives a small-r phase claim.

Run t1_identifiability.py for the elementary rational checks.
