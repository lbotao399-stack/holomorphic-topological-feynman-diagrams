# Quadratic reflection control: whole split fibre negative at useful iso-response imbalance
Keep the projected physical Q/8 wheel, exterior phase stripped, and Schur response invariant \(T=ab+a+b=3\). Put
\[
t=\frac{1+H}{1-H},\qquad (a,b,1)=\left(\frac{1+3H}{1-H},\frac{1-3H}{1+H},1\right).
\]
For every \(|H|\le1/256\), the complete three-split fibre after the two opposite-spoke integrations is strictly negative. The fixed terminal conductances individually range from \(253/257\) to \(259/255\) (about \(1.56\%\) imbalance). The certified upper in the positive scaled units specified below is \(-1149/100000\). The proof does not imply a generic outer shape sign or a whole wheel period sign.

Use the exact reflection from the iso-response stationarity note: at fixed \(|H|\), the whole fibre at \(H\) and \(-H\) is equal, by interchanging the first two split coordinates. It is thus the integral of their pointwise average. This averaging is only valid for reflection-invariant integration domains; no individual split or non-invariant conditional marginal is asserted. Multiply both split factors \(S_G\) by \(1-H^2>0\); the resulting shape polynomial is
\[
\widehat S=(1-9H^2)X_1X_2+(1+4H+3H^2)X_1X_3+(1-4H+3H^2)X_2X_3.
\]
Multiply the numerator by \((1-H^2)^{30}\), which is independent of split coordinates and even. Thus the rescaled fibre equals the original reduced fibre times \((1-H^2)^{17}>0\), since both split denominators appear to power \(13/2\). A raw Bernstein row with aggregate first/second split exponents \(n,m\) and opposite-spoke exponent difference \(d\) acquires exactly
\[
(1+3H)^n(1-3H)^m(1-H)^{30-n-d}(1+H)^{30-m+d}.
\]
All exponents are nonnegative on the full physical support. The two angular channels remain those at the balanced response. Group using nonaliasing signed Kronecker encoding for all exact physical rows before enclosing any polynomial. Its common coefficient bound follows by summing the row polynomial \(\ell_1\) bound \(4^{n+m}2^{60}\) multiplied by the two angular integer-entry bound and the degree-elevation mass. Rounding at this stage is not used.

For balanced \(D_0=S_0(X)S_0(1-X)\), write \(\widehat D/D_0=1+\delta(H)\). Expanding the two normalized factors shows \(|[\delta]_{j}|\le(8,34,72,81)_j\) uniformly in the split cube (away from its measure-zero vanishing faces). If \(r=1/256\) and \(u=8r+34r^2+72r^3+81r^4<1\), the even denominator factor has
\[
\left|\tfrac12((1+\delta(H))^{-p}+(1+\delta(-H))^{-p})-1\right|
\le p(34r^2+81r^4)+\tfrac12p(p+1)(1-u)^{-9}u^2=E,
\]
where \(p=13/2\). The odd factor is bounded by \(O=p(1-u)^{-8}(8r+72r^3)\) using the real mean value theorem. These expressions are exact rationals; the exponents 9 and 8 are upward choices for \(p+2\) and \(p+1\). The average integrand numerator after removing \(D_0^{-p}\) is \(P_{\rm even}W_{\rm even}+P_{\rm odd}W_{\rm odd}\). For each split Bernstein coefficient the upper is its signed ordered constant upper plus its nonconstant even magnitude envelope, plus \(E\) times its full even magnitude envelope and \(O\) times its odd magnitude envelope. In particular there is **no first-order perturbation loss** from either shape component. Compare this against the direct non-reflection certificate, where a radius \(1/1024\) in \(t-1\) gave strict negativity. The new certified interval in \(t\) is \([255/257,257/255]\), about eight times wider.

The remaining exact signed Bernstein/Beta split integration uses universal balanced denominator \(D_0\), dyadic depth 12, and outward rational square-root bounds. Positive regular boxes use corner lower bounds from separate concavity; singular positive tails use ordered beta envelopes. Every negative term uses a directed lower bound for its positive weight. The final checker asserts the exact outward inequality, not a floating-point estimate.

Replay: reflection-projected-wide-iso-response-negative-replay.py.
