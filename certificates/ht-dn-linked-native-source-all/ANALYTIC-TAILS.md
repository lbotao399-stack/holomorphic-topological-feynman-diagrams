# Intermediate source bridge: exact omitted-coefficient estimates

## Common identity

Let s = λ², and let q_j/(2j)! be the coefficient of s^j in q. Given X, condition a pair (j,k) on j+k=n with probabilities proportional to the products of these positive coefficients. Put u=1−X and S_j=uD_X log g_j. Exact symmetrization of the coefficient gives
\[
 [s^n]C/[s^n]q^2 =
 {\mathbb E}_n\left[\tfrac12(c_j+c_k)
       +\tfrac X2\left(-(j-k)+(S_j-S_k)/X\right)^2\right],
 \qquad c_j=-j-2+\frac{u^2 D_X^2 \log g_j}{X}.
\]
This identity, not coefficientwise negativity of the individual unsmoothed densities, is used below. If M bounds the modal scaled log curvature, drop the favorable −2, giving −n/2+M/X. On good pairs j,k≥βn use |S_j−S_k|≤L|j−k|. On rare pairs use |S_j−S_k|≤R and |j−k|≤n. When the conditional RMS of j−k is at most S, this gives
\[
 [s^n]C/[s^n]q^2 \le
 -\frac n2+\frac{M}{X}+\frac{(X+L)^2 S^2}{2X}
 +\varepsilon \frac{(Xn+R)^2}{2X}.
\]
For the compact bridge use β=8/25, ε=12(469/500)^n, and S≤b_*+√(n/2+c_*), with (b_*,c_*)=(.85,3.4) or (.625,2.225) as stated below. The pair bound follows from reversible conditional birth–death stationarity with the exact modal adjacent ratio. The rare bound follows from the shifted symmetric hypergeometric comparison and its mgf dominating product bound (Maclaurin's inequality), with shift one in the count or two in the pair difference. The omitted unfavorable side of the support is not assumed negligible without this bound. For a group supported in the near-right interval one may instead use the global residual bound R in the entire triangle inequality, giving −n/2+M/X+(XS+R)^2/(2X).

At fixed n the right side is convex in X, so both exact endpoints suffice. After division by n, L and S²/n decrease, as does M/(nX); the rare geometric factor also decreases for the n in use. Bounds at the cutoff imply the strictly negative tail for all later n. When checking the cutoff, S in the table is a rational upper bound **at n=N**, not a claim of a constant bound at arbitrarily large n.

## Compact λ in [86,112]: independent rational cutoff table

Every displayed decimal is an outward rational bound. For the first five rows use (.85,3.4) and for the last use (.625,2.225). The P projective replay covers n≤N; the endpoint right sides below are strictly less than −1 at n=N by exact BigInt rational comparisons, leaving the desired analytical tail for n>N.

| X chart | N | L | S at N | R | M |
|---|---:|---:|---:|---:|---:|
| [1/5,23/100] |158|.2875|9.9275|5.556|3.395|
| [23/100,29/100] |147|.2710|9.6193|5.481|4.286|
| [29/100,3/8] |137|.2361|9.3294|5.322|5.594|
| [3/8,5/8] |137|.1403|9.3294|5.077|8.694|
| [5/8,4/5] |132|.0303|9.1807|4.182|6.622|
| [4/5,319/320] |135|.0097|8.9752|3.334|5.028|

For the adjacent weighted slope, set κ=X/(2−X), W=1−κ, J₀=βn, and use
\[
 d(j)=\frac{5\sqrt2}{2}\frac{(j+5/2)^{3/2}}{j^2-1/4},\quad
 r=\frac{1+5/[\kappa^2(j^2-1/4)]}{1-2/[\kappa(2j+3)^2]},\quad
 L\ge W\min\{\kappa d(j),10/[\kappa^2(j^2-1/4)]\}
    +\frac{4W}{\kappa(2j+3)^2}+(6-4\kappa)(r-1)/4 .
\]
Take outward endpoint factors and j=J₀ throughout each row. The total-variation step requires the full latent-slope range \(6-4\kappa\), not the smaller modal-mean range R. On the first three charts use the sharper same-mode curvature bound from the latent probabilities (κ lower and upper bounds denoted κ₋ and κ₊):
\[
 M\ge\tfrac14+8\kappa_++2\kappa_+^2+F^2+
 \frac{\gamma}{1+\gamma}(E^2-F^2),\quad
 F=(1.2+\kappa_+)/2,\quad E=3.6-3.5\kappa_-+2\kappa_-^2,\quad
 \gamma=\kappa_+(1+\kappa_+)/(1-\kappa_+)^2.
\]
The alternative majorants on the remaining charts come from the general modal weighted slope range and right-dominant mode bounds. The banked finite verifier requires these tail estimates as separate mathematics: it examines exactly the truncated polynomial.


The complete high-floor table and compact omission envelopes are in [HIGH_TAILS.md](HIGH_TAILS.md).