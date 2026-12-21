# Unique shortest Z pair: all real transverse shapes survive by fourth jet

For the normalized paired scalar contrast, fixed real SPD Gram, independent primitive integer sources and any nonzero real covector, suppose the shortest reciprocal shell is a unique unoriented pair and precisely one axial source label is zero (type Z). Then the geometric first action survives by S4 (physical power at most 9/2). No algebraicity of geometry or covector is needed. This strengthens the earlier algebraic-only Gröbner plus transcendence argument by an exact real inequality, not by analytic extrapolation.

Use the exact S2, S3 and S4 coefficients from the public PR #3 file explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_zero_projection_unique_shortest_rank_four_jet.md. Normalize sources by their nonzero axial label N>0 and multiply the covector by N; use normalized transverse entries A,B with B≠0, and retain K'=2πN in S4=C0+(K')²C2. This proof is specific to the exact normalized paired scalar comparison; massless/lateral matching and the fixed strict Poisson gap are the same previous hypotheses.

Let r=A/B and v=B²>0. Up to the nonzero prefactor B, the determinant of S2 and S3 equals

$$
F(r,v)=\frac{16}{27}(r-1)^3(r+1)(13r+3)v^2
+\frac{32}{243}(r-1)(117r^2-8r+43)v
+\frac{16}{729}(299r-181).
$$

The coefficients' signs confine positive-v zeros to precisely two continuous simple branches, one over each interval $(-1,-3/13)$ and $(181/299,1)$. On the former the three coefficient signs are (+,−,−), on the latter (−,−,+); a positive root is therefore unique and simple for each r. Outside these intervals all coefficients have one sign or vanish while one nonzero coefficient supplies a strict sign; the endpoints themselves have no v>0 zero.

For each $Q\in\{\det(S_2,C_2)/B,\ \det(S_2,C_0+C_2)/B\}$, reduce it modulo $F$ as a polynomial in v. The remainder is $(L(r)v+M(r))/d(r)$, with d nonzero on the two open intervals. A possible zero must project to a root of $aM^2-bLM+cL^2$ for $F=av^2+bv+c$. Exact rational Sturm intervals show, respectively, zero roots on the negative branch and one/two roots on the positive branch; at each positive-branch projected root both L and M are nonzero and have equal sign, hence v would be negative. Thus Q is nowhere zero on either positive-v F branch. Testing at exact rational r samples gives signs (−,−) on the negative branch and (+,+) on the positive branch for the displayed pair, so on both branches they have the same sign.

Since $(K')^2=(2πN)^2>1$, the physical S4 determinant is the sum of their same-sign terms, after rewriting $C_0+(K')^2C_2=(C_0+C_2)+((K')^2-1)C_2$. It never vanishes on the two possible S2/S3 rank-failure loci. Away from these loci S2/S3 already have rank. This proof uses only real signs, not a transcendence separation or any classification of transcendental roots. It also bounds the putative phase threshold by <1 whenever it is positive.

## Exact replay

The sign argument checks Sturm counts, denominator support, disjoint isolating intervals and exact same-sign linear coefficients throughout each interval; no numerical root is used in the proof. Python/SymPy cold runtime 1.27s wall, EXIT0.


[Standalone exact Python/SymPy replay](verify_unique_zero_pair_all_real_four_jet_sturm.py).
