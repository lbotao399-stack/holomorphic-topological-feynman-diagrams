# Exact tuned second coefficient via four Beta integrals

This completes the sign question of MIXED_EAR_DN_TUNED_QUADRATIC_TWO_SCALAR_REDUCTION.md for the same two actual competing equal-chord DN core labels, same exterior, and their established orientation. It concerns the tuned quadratic, not the full-width ratio sign. The exactly linear comparison has tuned coefficient \(-8 A_4/3465<0\), where \(A_4=\int_0^1 F_{\gamma_*}^4\,d\theta\). Consequently tuned physical \(B\tanh(z/B)\) markers have negative quadratic for all sufficiently large finite \(B/x\). There is no explicit finite onset in this note. The cancellation of constant and linear terms is exact, so this is a strictly negative small-positive-ratio density in the established orientation. An overall label or exterior sign must still be applied as in the existing folding convention.

## Native Beta formula

Use the previous \(a_{\rm ref}=1\) gauge, \(D_0=c+e+ce\), \(L=c+e\), and
\[
P=d(L+f)+ef,\qquad K=D_0+dL+f(1+e)+df,\qquad
\tau=\tau_0+bK,\qquad \tau_0=fD_0+d[D_0+f(1+c)].
\]
Let \(z=\tau/(4ce)\), \(V=P/\tau\), and \(\mathcal I_k(s)=\int W z^s V^k\). The native pin measure is
\[
W\,dz\,d\chi=\frac{\sqrt8}{2\pi}\frac{P K^{3/2}(bcdef)^{3/2}}{\tau^5}\,d\log b\,d\log c\,d\log d\,d\log e\,d\log f.
\]
In an open real strip around \(s=0\), direct positive integration gives
\[
\begin{split}
\mathcal I_k(s)&=\frac{\sqrt8}{2\pi}4^{-s}\mathrm B(3/2,7/2+k-s)
\sum_{i=0}^{k+1}\sum_{l=0}^i\sum_{h=0}^{i-l}
\binom{k+1}{i}\binom{i}{l}\binom{i-l}{h}\\
&\quad{}\times
\frac{\mathrm B(3/2+i,2+k-s-i)\,
\mathrm B(1/2+s+l,1+i-s-l)\,
\mathrm B(k+5/2-s-i+h,1/2-s+i-l-h)}
{k+2+l-i+h}.
\end{split}
\]
Here the zero-to-infinity Beta identity applies successively to \(b,d,f,e\); the final \(c\) integral is elementary. For clarity:

1. \(b\) integration kills \(K^{3/2}\), leaving \(P^{k+1}(cdef)^{3/2}(ce)^{-s}\tau_0^{-7/2-k+s}\) times the prefactor and first Beta.
2. Choose \(i\) powers of \(d(L+f)\) in \(P^{k+1}\). Integrating \(d\) produces the second Beta, and factors \((fD_0)^{i-k+s-2}\) and \([D_0+f(1+c)]^{-3/2-i}\).
3. Expand \((L+f)^i\), selecting \(l\) powers of \(f\). The remaining \(f\)-log exponent is \(1/2+s+l\). Its Beta integration leaves \(D_0^{2s+l-k-3}(1+c)^{-(1/2+s+l)}\).
4. Expand \(L^{i-l}\), selecting \(h\) powers of \(e\). Since \(D_0=c+(1+c)e\), the \(e\) integral gives the final Beta. All surviving \(c\) dependence is \(c(1+c)^{-(k+3+l-i+h)}d\log c\), giving the denominator shown.

The physical covariance is \(c_\chi=1-2V\); this follows from the exact cofactor expression by subtracting its numerator from \(\tau\), leaving \(2P\).

## Finite part and exact values

The exact near-zero law in MIXED_EAR_DN_TUNED_SOURCE_NEXT_ORDER_CLASSES.md gives the shape-integrated density \(W(z)=w_0 z^{-1/2}+O(z^{1/2})\), uniformly dominated in shape. The meromorphic continuation of \(\mathcal I_0(s)\) to \(-3/2<\Re s<0\) is therefore
\[
\int_0^1 z^s[W(z)-w_0z^{-1/2}]\,dz+\frac{w_0}{s+1/2}+\int_1^\infty z^s W(z)\,dz.
\]
At \(s=-1\) the middle term is \(-2w_0\), exactly the tail subtrahend in the all-line finite part \(J\). The Beta expression is the same continuation by uniqueness. No divergent Beta integral is being evaluated as an ordinary integral at \(s=-1\); the Beta functions there are the analytically continued expression. All terms are regular at that evaluation point.

The companion exact rational replay gives
\[
M=\mathcal I_0(0)=\frac{5\pi}{192\sqrt2},\quad
\mathcal I_1(0)/M=11/25,\quad \mathcal I_2(0)/M=93/400,\quad J/M=-7/25.
\]
It follows from \(c_\chi=1-2V\) that \(C/M=17/100\). The earlier signed bracket is therefore exactly \(81-270(17/100)+(195/2)(-7/25)=39/5\), giving \(D=-8A_4/3465\). To transfer to finite \(B\), apply the bounded-marker uniform convergence in the previous note, which handles the derivative and primitive expectations and continuity of the tuning root. In particular the dimensionless statement is uniform on compact positive physical \(x\)-bands once \(B/\max x\) is sufficiently large. A pointwise gamma tuner can depend on \(x\); a single gamma tuned on an integrated old0 band is a separate statement, since the old0 weights of the first and second coefficients differ, though uniform convergence to the common linear root also yields the negative integrated quadratic for any fixed positive compact band under the same normalization.

Replay: save the companion text as a JavaScript file and invoke \`node MIXED_EAR_DN_TUNED_QUADRATIC_EXACT_BETA_REPLAY.js\`. All coefficient arithmetic is exact BigInt rational with a tracked half-power of pi.
