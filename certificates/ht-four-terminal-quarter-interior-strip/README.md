# Both phases: exact interior no-fold strip through t=1/4

For the corrected ordered, separated four-terminal physical source, on \(43/40\le b\le11/10\), \(0<t\le1/4\), every source has exactly two simple positive real phase roots and no other real root. Combined with both shoulder theorems, an earliest finite real discriminant at time at most \(1/4\) must have \(b\) in one of the two open intervals \((100/99,43/40)\) or \((11/10,59/50)\). This splits the remaining candidate band; it does not raise the global time lower bound.

The added layer is \(2/25\le t\le1/4\); the early antecedent is the full t=.08 theorem. Its six exact tile endpoints and left-mass proof are in the predecessor interior nonpositive-phase manifest. Write the corrected density as
\[
\rho(x)=\int_x^1\!\frac{A(v)}{\sqrt{v(1-v)L(v)}}\,dv+\frac{B(x)}{\sqrt{x(1-x)L(x)}}.
\]
The negative left mass was already verified to dominate all possible positive weighted mass \(P\), supported in the closed fence by the prior two-turn theorem. For positive phase, the new exact endpoint guard does not discard mass near \(x=1\). On every interval \([a,b]\) to the right of its fence, paired-ratio Bernstein upper bounds verify \(A<0\) everywhere in the right tail. If \((1-x)^2 B(x)\le c<0\) and \(L(x)\le M\), then the right weighted negative mass contributed by \([a,b]\) is at least
\[
\frac{-2c}{\sqrt M}\bigl(\sqrt{1-a}-\sqrt{1-b}\bigr).
\]
Indeed the primitive term is nonpositive; the remaining denominator factor \(\sqrt{xL(x)}\) is at most \(\sqrt M\). The squared weight cancels the algebraic pole before Bernstein bounding, and the remaining inverse square-root measure is integrated analytically even on the interval ending at 1. On all 6 tiles the exact lower sum is greater than the associated rational positive upper cap \(P_{\rm cap}\). The exact positive caps in tile order are \(0.0000271,0.0000267,0.0000263,0.0000301,0.0000398,0.0000401\). The paired left replays contain explicit \(P<P_{\rm cap}\) asserts, unchanged predecessor exact algorithms and identical tile presets. No different or new sample is substituted for any prior domain.

The right comparison now proves \(G''<0\) for all positive phase by monotonic exponential weighting; the left comparison proves it for all nonpositive phase. The separate raw source replay gives strict \(F_s(0)<0<F_s(12)\), and the general physical separated-pin right endpoint is negative. Thus there are precisely two positive roots and strict concavity makes each simple. The negative half-line is also excluded by the positive secant and concavity. No new finite-part or far-left-tail claim is needed for this count.


Run the four Python files in the order density1.py, density2.py, right_tail.py, source.py with SymPy and NumPy. The independent cold portable run returned exit zero on all four files. In density1.py the time-edge tuple has a distinct name so it cannot shadow the symbolic Bernstein coordinate; the fix changes no mathematical coefficients or slab choices. The exact rational P caps are verified in the corrected left scripts rather than taken from printed decimals. The [early full-strip result](../ht-four-terminal-t080/README.md) covers t≤2/25 and the [quarter-time shoulders](../ht-four-terminal-quarter-shoulders/README.md) provide the other excluded ratio regions.