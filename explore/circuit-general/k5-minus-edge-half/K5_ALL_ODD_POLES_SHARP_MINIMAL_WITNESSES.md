# Sharp two-channel K5 scalar span at every eligible odd pole

Use lexicographic edge order 01,02,03,04,12,13,14,23,24,34. At the minimal eligible odd value N=5 (q=5/2), the strict balanced integer inputs A=1121112222 and B=1222221111 give
\[
 I_A=-\frac{\pi^5}{6}+\frac{\pi^7}{24},\qquad
 I_B=\pi^5-\frac{\pi^7}{12}.
\]
Their coefficient determinant is −1/36. Since π² is irrational, these periods are linearly independent over Q. Neither odd N=1 nor 3 is eligible: the ten positive integer exponents sum to 3N.

## Strictness and direct h=0 charts

Both inputs have five entries 1 and five entries 2, all below q. All triangle sums are at least 3>q. The respective deficit vectors are (0,0,1,2,2) and (2,1,1,1,0), so every K4 sum \(2N-d_v\) exceeds 3q. Complete connected components to their cliques and delete edges (each decreases the sum by less than q) to check every proper strict cut, using the complement sum for a connected spanning proper subset.

Send an old spectator c to infinity and call the old infinity O. Move the old nonpositive vertex v and O, with no link since \(d_v=0\). In A choose v=0,c=1; all remaining old vertices 2,3,4 are terminals, each terminal edge has β=1/2, and the O weights are (1,2,2). In B choose v=4,c=0; terminal labels are 1,2,3 and terminal β are (1/2,1/2,3/2) in edge order; O weights are (1,1,1).

In A the moving v has two weights 3/2 and one weight 1/2 (the latter at terminal 3); in B it has three weights 3/2. With a_i opposite the corresponding terminal and P the perimeter, the normalized A v-star is \(8/(\sqrt\pi\,a_3P)\); B is \(8/(\sqrt\pi\,a_1a_2a_3P)\), where the indices in B are its terminal names 1,2,3. These both follow directly by inserting \(K_{1/2}\) in the convergent triple-\(K\) formula; absolute Bessel orders are 1/2 and the remaining Laplace power is zero. The O-star for A is star–triangle with normalized constant \(\pi^{3/2}/2\) and ordinary distance exponents (3,1,1) opposite the respective terminals. For B it is the elementary integer (1,1,1) star in dimension five, with normalized value \(\pi^{3/2}/P\), again a convergent triple-\(K\) with three half-integer orders of magnitude 1/2.

Including the existing terminal edges, the three inverse ordinary-distance exponents are a permutation of (2,3,4) in A, and of (2,2,4) in B; the additional perimeter powers in the denominator are respectively P¹ and P². Original Schwinger-to-position conversion contributes \(\pi^{9/2}/24\). In dimension five the normalized shape polar measure supplies \(16/(\sqrt\pi\,2^p)\) after including P^-p; together with the moving star constants this gives a common factor \(4\pi^5/3\). In simplex coordinates u+v+w=2 and 0<u,v,w<1, the remaining shape integrals are
\[
 J_A=\int u^{-1}v^{-2}w^{-3}(1-u)(1-v)(1-w)\,du\,dv,\qquad
 J_B=\int u^{-1}v^{-1}w^{-3}(1-u)(1-v)(1-w)\,du\,dv.
\]

## Independent elementary shape calculation

Set w=s, u=1-x, v=1-s+x, so \(0<x<s<1\). Put \(\ell=\log(1-s)\). The x integral for B, after removing the outside \((1-s)/s^3\), is \(s+2(1-s)\ell/(2-s)\). The x integral for A is \(-\ell-s/(2-s)+2(1-s)\ell/(2-s)^2\), obtained by symmetrizing \(1/(uv^2)\) and using \(u+v=2-s\). The resulting one-dimensional integrands are
\[
 \begin{aligned}
 B:\;&s^{-2}-s^{-1}+\ell\left[s^{-3}-\frac{3}{2s^2}+\frac{1}{4s}+\frac{1}{4(2-s)}\right],\\
 A:\;&-\frac{1}{2s^2}+\frac{1}{4s}+\frac{1}{4(2-s)}
       +\ell\left[-\frac{1}{2s^3}+\frac{1}{2s^2}-\frac{1}{8s}-\frac{1}{8(2-s)}
                  +\frac{1}{4(2-s)^2}\right].
 \end{aligned}
\]
The hard-cutoff constants for integrating \(s^{-2},s^{-1},(2-s)^{-1}\) from \(\delta\) to 1 are \(-1,0,\log2\). The corresponding constants for \(\ell/s^3,\ell/s^2,\ell/s,\ell/(2-s),\ell/(2-s)^2\) are \(1/4,-1,-\zeta(2),-\zeta(2)/2,-\log2\). The first two follow by subtracting the explicitly divergent first Taylor terms of \(\ell\) and telescoping; for the last two substitute \(z=1-s\), and use the geometric series or integration by parts. Summing before taking the limit is legitimate since the original positive shape integrals converge. The results \(J_A=-1/8+3\zeta(2)/16\) and \(J_B=3/4-3\zeta(2)/8\) also agree with an independent rational common-hard Mellin constant recursion.

## Infinite exact pair by strict cotree nesting

The complement spanning-tree polynomial U gives \(I_q(\alpha)=\sum_C I_{q+1}(\alpha+1_C)\), by multiplying the integrand by \(U/U\); C runs over the 125 cotrees. This never leaves strict inputs: for every proper edge subset F the selected spanning tree meets F in at most rank(F) edges, so \(|F\cap C|\ge \mathrm{nullity}(F)\) and every strict inequality is preserved. Iterate this finite positive identity to transport each of A and B to an exact rational linear combination at every odd N≥5. Hence the span at each such pole contains the two independent seed values, and the all-odd-pole upper bound gives exactly Qπ⁵+Qπ⁷ at every eligible pole. This certifies dimension and supplies two independent combinations without numerically evaluating their individual higher-pole terms.

The [all-odd-pole upper bound](K5_ALL_ODD_POLES_STRICT_DIRECT_ANCHORING.md) supplies the converse inclusion. In a separate verification, all 1,022 proper subset inequalities per seed were enumerated directly and the one-dimensional shape integrals checked by quadrature; the sharpness proof uses the exact constants above.

## Unconditional field of the scalar values

At each eligible half-integer pole, the rational span is exactly Qπ⁵+Qπ⁷, so the field generated by its actual strict scalar values is Q(π). Specifically π⁵=(3/2)(B+2A) and π⁷=6(B+6A) from the two seed periods (expanded as finite cotree combinations at higher poles), and π=(π⁵)³/(π⁷)². Conversely all values already belong to Q(π). Each individual strict positive scalar value is a nonzero rational polynomial in π with only powers 5 and 7. Its being algebraic would make π algebraic over the algebraic numbers, contrary to transcendence of π. This is a field-generation statement, not algebraic independence of different periods or an irrationality result for any odd zeta value.
