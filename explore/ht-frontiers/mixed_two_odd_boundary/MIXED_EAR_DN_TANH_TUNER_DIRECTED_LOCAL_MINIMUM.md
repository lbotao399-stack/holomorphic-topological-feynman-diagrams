# Isolating a unique early turning point of the physical cusp tuner

On the unique physical pointwise tanh cusp tuner for the same two competing DN boundary labels, write \(a(\Delta)=-\gamma_*(\Delta)\), \(\Delta=B/x\). There is **exactly one critical point on \(0<\Delta\le1/5\)**. It is a simple strict minimum of \(a\) and lies in
\[
3/40<\Delta<19/100 .
\]
Equivalently this is a strict maximum of \(\gamma_*\). No claim about absence of additional critical points for \(\Delta>1/5\) is made. The separate analytical tail result excludes any critical points for \(\Delta\ge2048\). This concerns source tuning and does not transfer across different old0 weighting without a separate proof.

## Finite kernel identities

Use the exact passive kernel \(K_a(p)\) of MIXED_EAR_DN_TANH_TUNER_NONMONOTONE_SCALE.md and \(G(a,\Delta)=40C(a,\Delta)/\Delta=\int_0^\infty H(z)K_a(\Delta z)\,dz\), \(H=\mathrm{sech}^2\). Fix passive cut \(p_0=9/10\) and set \(z_0=p_0/\Delta\). The exact logistic formulas give
\[
\begin{split}
\partial_\Delta G &=K_a'(0+)\log2+
\int_0^\infty z H(z)\int_0^{\min(\Delta z,p_0)} K_a''(p)\,dp\,dz\\
&\quad+\int_{z_0}^\infty zH(z)[K'_a(\Delta z)-K'_a(p_0)]\,dz,\\
\partial_\Delta^2 G &=
\int_0^{z_0} z^2H(z) K_a''(\Delta z)\,dz
-\frac1\Delta\int_{z_0}^\infty (z^2 H(z))'[K'_a(\Delta z)-K'_a(p_0)]\,dz .
\end{split}
\]
The first formula is the exact integral of the derivative using the initial slope. For the second, first differentiate the logistic *scale kernel* twice, then integrate by parts once on all \(z\) and a second time on \(0<z<z_0\). The displayed subtraction cancels the finite boundary term. On \(0<p<p_0<1\) the kernel has the ordinary second derivative certified below. Outside this interval \(K_a\) is locally Lipschitz, with \(K_a'\) understood almost everywhere; its possible cusp at \(p=1\) creates no dropped term, because the second integration by parts is confined to \(p<p_0\). Exponential logistic tails and the bounds below justify all operations.

## Directed passive derivative tables

The source-bracket replay certifies \(a\in(.42,.56)\) at the actual tuner for **all** \(0<\Delta\le.2\), by six overlapping finite logistic panels. At \(\Delta=.075,.19,.2\) it certifies the narrower \(a\in(.455,.52)\); strict opposite source endpoints suffice because global source uniqueness is already proven.

For \(K_a''\) on \(0\le p\le.9\), subtract \(F_0^4=(1-a/2)^4\) times the exact unweighted folded density. Its second derivative is
\[
U_0''(p)=\frac{12+63p+110p^2+64p^3}{21(1+p)^7}
\]
from the rational low passive density. The remaining source factor is
\(F^4-F_0^4=a m(F^3+F^2F_0+FF_0^2+F_0^3)\), \(m=1-\theta\). Use \(r=y^2\), \(m=z^2/J\), \(J=z^2+(1-z)^2\), \(c=\sqrt{m(1-m)}\), and \(\sigma=c/y\). Then \(m\,dm/\sigma^3=2y^3\,dz/[J(1-m)]\), which eliminates the dangerous lower \(m\)-endpoint before enclosure.

For each Student endpoint define \(v=(p\pm m)/\sqrt{\sigma^2+(p\pm m)^2}\), \(R=1-v^2\). The residual density derivatives use \(f_0''=(3/2)\sigma^{-3}(5v^2-1)R^{5/2}\). The primitive part uses \(f_1'=-(15/4)\sigma^{-2}vR^3\). For its difference \(f'_1(p+m)-f'_1(p-m)\), independently enclose the endpoint difference and a mean-value alternative in \(u=(p\pm m)/\sigma\), using
\[
\frac{d}{du}(vR^3)=(1-7v^2)R^{7/2}.
\]
The latter preserves the factor \(2m/\sigma\) and hence the same integrable \(m/\sigma^3\) as the residual even near \(m=0\). Each scalar range is enclosed by endpoints and its exact critical value: \(v^2=3/7\) for \((5v^2-1)R^{5/2}\), \(v=\pm1/\sqrt7\) for \(vR^3\), and \(v^2=1/3\) for the mean-value factor. The omitted top \(m\)-box has its exact geometrical mass and uses the uniform Student derivative tail bounds from the prior explicit localization note, with \(|p\pm m|\) separated from zero there. The replay encloses signed sums on 90 passive intervals of length \(1/100\) on \([0,.9]\) in the broad source band, and 60 of the same intervals on \([0,.6]\) with the narrower source band.

The tail \(K'_a\) replay similarly subtracts \(F_1^4=(1+a/2)^4\) times the unweighted density derivative. Its residual weight is \(-a(1-m)(F^3+F^2F_1+FF_1^2+F_1^3)\). The special derivative inputs are \(f_0'=-(3/2)\sigma^{-2}vR^2\) and \(f_1=(3/4)\sigma^{-1}R^{5/2}\); the \(m=1\) residual factor and \(dm/\sigma=2y\,dz/J\) are kept structurally. For the unweighted derivative use \(-S_0''(1+p)\) below 1 and \(-S_0''(1+p)-S_0''(p)\) above, with \(S_0\) the exact rational tail of the earlier density law. The table covers \([.9,1.5]\) in length \(1/50\) passive panels, plus the anchor \(p=.9\), and proves
\[
|K_a'(p)-K_a'(p_0)|<5/3\quad(.9\le p\le1.5)
\]
in the broad source band (one-sided values at \(p=1\)). For \(p\ge1.5\) use \(|K'_a(p)|<11,\ |K'_a(p_0)|<1\), so the difference is less than 12. The first bound follows even for \(p\ge.5\): the unweighted derivative is bounded by \(2/3\) and \(F_1^4<3\); the residual has factor bounded by \(5.3(1-m)\). On \(m\le.25\) use \(|f_0'(s)|\le(3/10)|s|^{-2}\) and integrate the two tails at \(.5\pm m\), giving \(5.3(3/10)(8/3)\). On \(m\ge.25\) use \(|f_0'|\le1/(2\sigma^2)\), giving \(5.3\,\mathbb E r\,\log4\), with \(\mathbb E r=1/12\). The primitive derivative contribution is below \(2.7(3/2)\pi\sqrt{1/12}\) by the \(f_1\) cap and the split integral. The sum is below 11.

All table pass/fail values are tested against outward integer multiple bounds of \(10^{-4}\); one-dimensional postprocessing uses those exact rationals. No fitted function of the marker scale or the source is used.

## Convexity and sign endpoints

For every \(0<\Delta\le1/5\), the passive \(K_a''\) certified step lower on \([0,.9]\) is replaced by its nonincreasing prefix minimum and continued by its final negative value above .9. This can only decrease the truncated core expectation. Since \(\Delta z\le z/5\), the core is then bounded below by the same lower expectation at \(\Delta=1/5\), which the exact one-dimensional logistic replay encloses below by a number strictly greater than \(1/5\). The tail in \(\partial_\Delta^2G\) is bounded by
\[
\frac{5}{3}\,\frac{(p_0/\Delta)^2 H(p_0/\Delta)}{\Delta}
+12\,\frac{((3/2)/\Delta)^2 H((3/2)/\Delta)}{\Delta}
<89/1000.
\]
Here \(z^2 H(z)\) decreases on the indicated tails, \(H(z)\le4e^{-2z}\), and \(z^3e^{-2z}\) decreases at every relevant cutoff. Substitution of the worst \(\Delta=1/5\) and \(e^{-9}<1/8000,\ e^{-15}<1/3200000\) establishes the rational upper bound; both exponentials follow from \(e^3>20\). Thus \(\partial_\Delta^2 G>11/100\) for all \(\Delta\le1/5\) on the entire broad source bracket.

At \(\Delta=3/40\) the directed narrower-source core of \(\partial_\Delta G\) has upper \(<.068\). Its tail bound is below \(10^{-7}\) (the cutoffs are 12 and 20, with \(\int_u^\infty zH(z)\,dz\le(2u+1)e^{-2u}\)). The negative exact slope term has magnitude at least \((37/50)^4(69/100)/3>.068+10^{-7}\), so \(\partial_\Delta G<0\). At \(\Delta=19/100\) the core has lower \(>.09\); the tail absolute value is below \(.0022\) by the same bound at worst \(\Delta=.2\). The magnitude of the exact slope term is below \((309/400)^4(7/10)/3<.084\). Thus \(\partial_\Delta G>0\) there. All weighted core integrations are directed one-dimensional sums against **exact interval logistic masses** \(\tanh(z_{\rm hi})-\tanh(z_{\rm lo})\), with rigorous exponential tail beyond 12.

The exact physical tuning equation has \(G_a<0\) at every root. Hence the two derivative signs transfer to \(a'\), proving a critical point between them. At any critical point with \(\Delta\le1/5\), implicit differentiation gives \(a''=-G_{\Delta\Delta}/G_a>0\), because \(a'=0\). All such critical points are simple strict minima; continuity of \(a'\) permits at most one. This proves the stated unique isolated early turning point without imposing a conclusion at larger scales.

## Reproducibility

The companion standalone Node files ending in \`_SOURCE_REPLAY.js\`, \`_K2_REPLAY.js\`, \`_K1_REPLAY.js\`, and \`_POST_REPLAY.js\` verify respectively the source brackets, passive curvature table, passive tail derivative table, and one-dimensional signed postprocessing. The first three accept optional 1-based row selectors; by default all manifest rows replay. The last directly verifies the final rational core inequalities from the re-verified passive integer bounds. The same binary64 outward boxes and exact fallback dyadic square checks as the earlier finite marker-scale replays are used. The tanh table is created from directed exponential arithmetic, not from presumed library transcendental accuracy.
