# Exact scalar K3,7 period and its weight-13 primitive (q=4)

Use the bare complete bipartite graph K3,7. In fixed hub order, use dual Schwinger indices (2,2,1) on six leaves and (2,2,2) on the seventh, with original indices alpha = 4 - beta. The previously checked all-anchor new cubic-moment coefficient agrees with the full disk/plane recurrence at the reference anchor.

Exact integration by parts and canonical symmetry reduction give the universal part
```
B101 -529/2853760000
B11  -51824529181/45814371482880000
B20   40093646477/1655468030670854400
P64  -1785891250063/53823876986880000
```
and rational term `45514337591977/30253774733005824000`, before any scalar contributions from the ordinary residual sectors. The remaining ordinary cells, grouped by formal weight, count as `{1:2,2:3,3:6,4:7,5:12,6:14,7:18,8:19,9:13,10:11,11:12,12:4,13:5}`. This does not certify that actual ordinary weight-12 or weight-13 terms are nonzero; cancellation requires a separate exact MZV reduction. A cell tuple is (holomorphic power at zero, holomorphic power at one, corresponding two antiholomorphic powers, dilogarithm exponent, X exponent, Y exponent); the high cells before arithmetic are:
```
(-1,0,-1,0,4,0,3) 6189422531/10290399569049600
(-1,0,-1,0,4,1,2) 6189422531/10290399569049600
(-1,0,-1,0,4,1,3) -47/176679360
(-1,0,-1,0,4,2,2) 47/176679360
(-1,0,-1,0,6,0,0) -47/2650190400
(-1,0,0,-1,4,1,2) -6189422531/5145199784524800
(-1,0,0,-1,5,0,1) 6189422531/12862999461312000
(-1,0,0,-1,5,1,1) -47/294465600
(-1,0,0,-1,6,0,0) 47/1766793600
```
The following full reduction controls the ordinary residuals and checks same-weight cancellation before drawing any arithmetic conclusion.

## Exact high ordinary part, now evaluated

All four formal weight-12 cells cancel in their weighted sum. All five formal weight-13 cells sum to the following ordinary MZV polynomial in strictly descending tuple convention:

```
-2256/9295 zeta(11) zeta(2)
+1145699777/1717716000 zeta(13)
-72192/5010005 zeta(2)^3 zeta(7)
-266208/3578575 zeta(2)^2 zeta(9)
-15792/511225 zeta(5) zeta(5,3)
-448944/17892875 zeta(5,5,3)
+2256/143143 zeta(7,3,3).
```

Each cell was checked both with split Stokes and with the independent unsplit reference using pinned primary BBV ordinary rational data and pinned graphical function code; see `period_q4_K37_high_ordinary_replay.py`. Weight 13 is a genuine potential new component of the *graph*, higher than the explicit cubic universal moment, and its indecomposable projection must be checked before making an independence claim.

## Complete scalar value and independent direct check

The strict physical-domain test can be seen directly on the dual position powers: an induced collision with one hub and s leaves carries weight at most 2s; with two hubs it carries at most 4s; with all three hubs and at most six leaves it carries at most 5s+1. Each is strictly smaller than 4(h+s−1) in all proper nontrivial cases. The full graph is logarithmically homogeneous. Use the repository's scalar period normalization, with prefactor 1/Gamma(4) in the position representation anchoring two hubs at 0 and 1.

The exact period is the rational term plus the four universal terms and the weight-13 polynomial already displayed, plus the following full lower ordinary part. Here every repeated factor is an ordinary product, and all tuple arguments descend strictly in the summation indices (not necessarily in their entries).

```
-54814090147/81496800000 zeta(11)
-2252792/459834375 zeta(2)^3 zeta(5)
+1126396/109484375 zeta(2)^2 zeta(7)
+1689594/4379375 zeta(2) zeta(9)
-58705042984751894531/52414664724932590080000 zeta(3)
+140784040217/109081836864000 zeta(3)^2
+281599/13138125 zeta(3)^2 zeta(5)
-261766357/216432216000 zeta(3) zeta(5)
+628224362167046512793/681390641424123671040000 zeta(5)
+563198/65690625 zeta(5,3,3)
-2228454257179896979/21631448934099164160000 zeta(7)
+735976093236423407/374390462320947072000 zeta(9).
```

The complete plane and lower/high ordinary replays are `period_q4_K37_full_plane_replay.py`, `period_q4_K37_low_ordinary_replay.py`, and `period_q4_K37_high_ordinary_replay.py`. The two Stokes implementations agree in every canonical ordinary cell. Independent direct positive position-space quadrature gives 8.09440068151256e−8. Direct sums for the MZV formula at cutoff 25,000 give 8.094400681523032e−8. The numerical agreement is a normalization control, not the proof of exact coefficients.

For the independent integral, put A=|z|², B=|z−1|², and choose each leaf parameter split (t,(1−t)x,(1−t)(1−x)), with the t-parameter on the position edge of weight one of the first six leaves. Let C=x+(1−x)A, D=x(1−x)B, p=D/C, k=1−p. Feynman parameters give one-dimensional integrands x(1−x) times J1 or J2, where J1=∫₀¹(1−t)²/[D+(C−D)t]dt=[−log p−2k+(1−p²)/2]/(Ck³), and J2=∫₀¹t(1−t)/[D+(C−D)t]²dt=[−(1+p)log p−2k]/(C²k³). The seven star factors are J1 integrated in x to the sixth power times J2 integrated in x. The radial projection gives the factor |z−z̄|⁶/120 against d²z/π over both half-planes, because √π/[Γ(7/2)4³]=1/120. Include the global 1/Γ(4), giving the area factor in the direct replay. This computation does not use the graphical-function or MZV replays.

## Arithmetic consequence of the leading weight (external Hoffman input)

The space of weight-13 numerical Hoffman words has dimension sixteen on the externally checked numerical Hoffman theorem cited in the independent arithmetic note. Let D be the rational span of all positive lower-weight products totaling weight 13 (computed using all lower Hoffman word pairs). Among the exact ordinary BBV coordinates, dim(D)=13; adjoining ζ(13) gives 14; adjoining the already evaluated universal weight-13 B111 (or, instead, the leading component E of this K3,7 period) gives 15; adjoining both gives **16**, the complete indecomposable quotient after modding out D. The replay checks rank(H)=16 and rank(H+D+E+ζ(13)+B111)=16 as well, not only target independence in arbitrary formal coordinate space. Thus E adds a second non-single primitive, completing all weight-13 primitive categories with B111 and ζ(13). The BBV trial at this weight must not assume dimension fifteen.

Brown's graded polynomial motivic structure plus the external numerical Hoffman theorem now show that the **individual K3,7 graph** can be adjoined as an independent generator to the earlier named lower-weight primitive moments, B111, and all odd single zetas and π. Indeed E can be chosen as a new homogeneous weight-13 generator; the actual graph is E plus terms of weight ≤12. Replacing a generator by itself plus a polynomial in lower-degree generators is an invertible triangular transformation. The actual lower-degree expression need not itself be generated by only the earlier named moments for this argument: extend the latter to the full lower-degree motivic generator set, apply triangularity there, then restrict. This is a consequence for one exact scalar graph, not an arithmetic claim about unevaluated weight-14/15/16 universal constants or arbitrary diagram families.

A short independent arithmetic certificate is the two-coordinate minor on the BBV single factors `z5z5z3`, `z7z3z3`: none of the lower-product vectors or ζ(13) contain these entries, and the determinant of (E,B111) on the two columns, in that order, is precisely `2649631067136/17892875`. The replay asserts this additionally to the full Hoffman ranks.

The plane replay pins the full canonical ordinary-cell sequence by SHA-256 `39a187c6a0435c7f7ea5472cc4609dda4829113f779586a4433520a88379f8c1` (UTF-8 Python repr of the tuple-and-rational-string list), matched by the lower ordinary replay before selecting weights ≤11. The ordered high-cell subsequence is separately pinned by `6f2e4945607f3ae134332d4f1318f94839869291af3c1f63101fc7a16176b82a`. There is also a thin weight-13 replay importing the existing pinned low-weight rank modules.

