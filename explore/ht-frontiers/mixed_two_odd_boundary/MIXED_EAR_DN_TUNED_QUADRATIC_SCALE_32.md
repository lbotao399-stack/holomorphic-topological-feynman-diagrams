# A shared cusp/quadratic measure gives pointwise tanh scale 32

For the same two physical competing DN labels and anchored folded orientation, \(B/x\ge32\) suffices for a unique exact pointwise cusp tuner and strictly negative tuned quadratic. This improves MIXED_EAR_DN_TUNED_QUADRATIC_SCALE_128.md for pointwise tuning. The earlier scale 128 theorem still covers arbitrary integrated old0 bands: the linear and quadratic coefficients have different old0 weight, so the common measure argument below does not by itself upgrade that separate theorem.

Use \(\lambda=x/B>0\) and the exact Beta reductions and notation of the previous two scale notes. Under the common quadratic law, \(t\sim\mathrm{Gamma}(1/2,1)\), \(R\sim\mathrm{Beta}(1/2,5)\), and the uniform split are independent. The cusp law is obtained exactly by reweighting with
\[
w(t,R)=\sqrt\pi\,\frac{\mathrm B(1/2,5)}{\mathrm B(1/2,11/2)}\sqrt{t(1-R)}.
\]
This follows directly by comparing the normalized Gamma and Beta densities: each increases one appropriate shape parameter by \(1/2\). The physical \(Q_0\), including its primitive, is unchanged. Therefore
\[
\frac{189}{8}D_{\gamma,h}+\frac9{55}(40 C_{\gamma,h})
  =\mathbb E[g(t(1-R))Q_{0,h}],\qquad
g(s)=\frac{13}{50}s^2-\frac{21}{25}s+k\sqrt{s},\quad
k=\frac9{55}\sqrt\pi\,\frac{256/315}{63\pi/256}.
\]
For the linear marker the right-hand side is exactly \(-3A_4/55\) for every gamma by the previous exact formula.

## Uniform one-dimensional domination

The rational bounds \(157/50<\pi<22/7\) imply \(3/10<k<61/200\). For \(0\le s\le1\), \(g(s)/\sqrt{s}\) is decreasing in \(\sqrt{s}\) and has both endpoint absolute values \(<7/20\). On \(1\le s\le3\), use \(\sqrt{s}\ge 1+(9/25)(s-1)\); this follows by squaring and holds on that full interval. Thus \(g(s)\ge(13/50)s^2-(183/250)s+24/125>-7/20\) by the discriminant of the shifted quadratic. Also \(g''>0\) there, so its upper bound follows at \(s=1,3\), using \(\sqrt3<26/15\). For \(s\ge3\), \(g'>0\) and \(g'(s)\le(13/25)s-3/4\), whereas the derivative of \((7/25)s(s-3)\) is \((14/25)s-21/25\), larger on this interval. Together these yield for all \(0\le s\le t\)
\[
|g(s)|\le G(t):=(7/20)\sqrt t+(7/25)t(t-3)_+ .
\]

As in the scale 128 proof, averaging the tanh error over \(R\) gives \(\lambda^2+(7/4)\lambda/\sqrt t\): the stronger \(7/4\) follows from \(4/[\sqrt8\,\mathrm B(1/2,5)]<7/4\). Keep \(A=121/80\) and \(P=71/40\) for the split coefficient bounds. The absolute error in the single combined expectation is thus at most
\[
q_2\lambda^2+(7/4)q_1\lambda,\qquad q_1\le0.927255,\quad q_2\le1.2514075,
\]
where the displayed decimals are exact rationals valid as upper bounds. Indeed \(q_1=\mathbb E[G(t)(A+Pt)/\sqrt t]\), \(q_2=\mathbb E[G(t)(A+Pt)]\); use \(\sqrt t\le(1+t)/2\) in the square-root term of \(q_2\), and \(\sqrt t\le t\) in its tail. For the tails use \(e^{-3}<1/20\) (the series for \(e^3\) through order 8 already exceeds 20) and \(1/\sqrt\pi<3/5\). Explicitly the resulting bounds are
\[
\begin{split}
q_1&\le (7/20)(A+P/2)+(7/25)(3/100)(A+5P),\\
q_2&\le (7/40)(3A/2+5P/4)+(7/25)(3/100)(5A+27P).
\end{split}
\]
The integer-shape tail integrals are obtained by \(t=3+u\) with exponential moments \(1,1,2,6\). At \(\lambda\le1/32\) this error is \(<13/250<3/55\).

## Existence, uniqueness and sign at the actual finite cusp tuner

For the cusp beta law the error coefficient \(4/[\sqrt8\,\mathrm B(1/2,11/2)]\) is \(<15/8\). The normalized cusp discrepancy is therefore
\[
\le(A+P)\lambda^2+\frac{15}{8}\left(\frac95 A+\frac9{10}P\right)\lambda
\le0.25633544921875<21/80
\]
for \(\lambda\le1/32\), using \(\sqrt\pi<9/5\). The normalized cusp retains its strict opposite signs at \(\gamma=-1,0\). For the differentiated discrepancy the same bound applies with \(A'=11/8\), \(P'=277/80\): integrating \(4|\theta-1/2|F^3\) gives \(A'\) as an upper bound, and the product derivative of \(2\gamma F^3\) weighted by \(1-\theta\) is bounded in integral by \(P+6(9/4)(1/8)=P'\). The resulting derivative discrepancy is less than 1 at \(\lambda\le1/32\), while the normalized linear derivative is at least 1. Thus the actual finite cusp has a unique zero on \([-1,1]\), contained in \((-1,0)\).

At that exact zero the normalized combined amplitude equals the normalized quadratic. The linear identity, \(A_4\ge1\), and the rational bound on the combined error give \(D<(8/189)(-3/55+13/250)<0\). Together with the exact vanishing of the pin and cusp, this proves strict small-positive-ratio negativity in the common orientation for finite tanh \(B/x\ge32\). No finite interval in the ratio variable or all-ratio sign follows.
