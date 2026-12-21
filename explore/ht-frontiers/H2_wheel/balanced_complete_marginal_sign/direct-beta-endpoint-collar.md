# A direct Beta endpoint collar removes the logarithmic retained-split cover
For the projected physical Q/8 wheel at two independent terminal conductances \(|a-1|,|b-1|\le1/2048\) and \(G_3=1\), integrate the two opposite spokes and the last two split variables, retaining \(x\). The entire collar \(0<x\le2^{-20}\) has a signed upper
\[
-377139553165339743300797699085/39614081257132168796771975168
\]
in the same positive stripped two-shape units. This is a **uniform direct Beta proof**, not a limit inference or Mellin-contour argument. Only 24 subdivisions of the \(y,z\) split domain were needed after isolating the square \(y,z\le2^{-8}\). Thus all \(x\) can instead be covered by one direct endpoint collar, sixteen ordinary dyadic \(x\) bands and seven central bands, followed by fixed-terminal star exchange.

## Isolate the genuine corner layer directly
Start from the exact coefficientwise shape-uniform upper Bernstein polynomial \(P\) already certified in the independent two-shape angular jet packet. All its ordinary bright-corner monomial factors have \(i+j+k\ge11\) and each pair of exponents has sum at least 6; this follows before degree elevation from \(M\ge4\), the factor \(S_1^{M-4}\), and the initial exponents \(5-m_x,5-m_y,5-m_z\). Degree elevation preserves these lower corner orders (and the checker tests the needed inequalities explicitly). The nonzero upper coefficients reaching total degree 11 are all negative on this tested shape square, after outward rounding; do not assume this for arbitrary shapes without further proof.

Write \(x_0=2^{-20}\), \(d=2^{-8}\), \(L_*=2^{10}\), \(p=13/2\). In the simultaneous small \(y,z\) square use \(y=xu,z=xv\). For monomial \(x^i y^j z^k\), its normalized first-star integral scales exactly as
\[
 x^{i+j+k-11}\int_0^{d/x}\int_0^{d/x}\frac{u^jv^k}{(u+v+uv)^p}\,du\,dv.
\]
This displays the degree-eleven layer directly without extrapolation to the regular \(x=0\) trace. For \(j,k\le5\) the full quadrant gives
\[
 \mathrm B(k+1,p-k-1)\,\mathrm B(j+k+2-p,p-j-1),
\]
a rational multiple of \(\pi\). The tails \(u>L_*\) and \(v>L_*\) have respective directed upper \(\mathrm B(k+1,p-k-1)L_*^{j+1-p}/(p-j-1)\) and its exchange. Thus each negative degree-eleven row can retain its exactly bounded mass on \(u,v\le L_*\), where \(y,z\le x_0L_*<d\); all other negative pieces may be dropped in an upper enclosure. In that core, use the companion \(S_2\le3\) and lower Bernstein complements \((1-x_0)^{D_x}(1-x_0L_*)^{D_y+D_z}\), with directed shape factors for the denominator. For positive higher rows, use full beta when convergent. If one or both exponents are too large for that quadrant bound, split by \(u,v\) above and below one; integrate the explicit large-variable powers at \(d/x\). Their net exponents of \(x\) are nonnegative by the same pairwise support constraints. Positive terms use the uniform lower on \(S_2\) over the full small square; no loss from complement factors is needed. The direct square upper from these exact operations is about −132.89; its negative margin is not inferred from numerical crossover fitting.

## Single edges and regular complement
The remaining \(y,z\) rectangle partition retains the ordinary volume ledger. On a box \(y\in[0,w],z\in[\ell,h]\), \(\ell>0\), the first star is at least \(\ell(x+y)\) in balanced units, and the companion is uniformly positive there. Keep the retained \(x\) Bernstein polynomial before maximizing, to preserve \(i+j\ge6\). For positive \(j\le5\) use the exact one-variable bound
\[
 x^i\int_0^w\frac{y^j}{(x+y)^p}\,dy
 \le x_0^{i+j+1-p}\,\mathrm B(j+1,p-j-1);
\]
for \(j\ge6\) simply bound the denominator by the \(y\) power and integrate. Drop negative edge rows (valid upper), and include the Bernstein factors and correct box normalizations. The mirror edge is the same. Regular boxes use the previous directed shape-uniform de Casteljau/Beta Jensen and secant rules; the opposite double corner uses the standard ordered singular beta tail, since \(1-x\) is now safely bounded below. This covers the entire \(y,z\) square, with all volume and sign decisions exact. At no point does it tile \(x\to0\) into many dyadic scales, and it uses no Mellin continuation or fractional power error constant tied to a single balanced point.

Earlier genuine square sign and physical chart normalization still determine the applicability. Complementary-star exchange at fixed outer shape gives \(1-2^{-20}\le x<1\). This is a sign of the conditional after integrating the other two splits, not a sign of every outer-rate contribution to the full period. The archived replay below uses the widest square.

## Complete covers and broadened independent square

A third complete direct-Beta replay broadens the all-retained-x conclusion to the entire independent outer square |a−1|,|b−1|≤1/320 (the same square on which the complete split fibre had previously been known negative). The upper is −2530599538988433239893294373/9903520314283042199192993792 <−1/4, uniformly in x, in the earlier stripped units. The run exited 0 (one collar plus 23 finite bands). Its all-x square area, 1/25600, is 40.96 times the former ±1/2048 all-x area. Replay: direct-beta-radius320-replay.py.
