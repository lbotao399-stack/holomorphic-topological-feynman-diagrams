# Exact all-negative-gap cut dual and q19 census

The direct completed-triangle criterion fails if and only if all original gaps \(\delta_{ij}=\alpha_{ij}-d_i-d_j\) are negative. Define \(e_{ij}=-\delta_{ij}\ge1\) and \(r_{ij}=e_{ij}-1\ge0\). The row sums are \(\sum_{j\ne i}e_{ij}=2d_i\) and \(\sum_{j\ne i}r_{ij}=2(d_i-2)\). Thus \(r\) is an Eulerian loopless multigraph on the five original labels, with total weight \(|r|=n-10\). In particular there is no min1 failure. Recover exactly
\[
 d_i=2+\tfrac12\deg_r(i),\qquad
 \alpha_{ij}=3+\tfrac12|\partial_r\{i,j\}|.
\]
Here \(|\partial_r\{i,j\}|\) counts edges having exactly one endpoint in the pair, with multiplicity. Indeed \(\deg_r(i)+\deg_r(j)-2r_{ij}=|\partial_r\{i,j\}|\). The construction and reverse construction are \(S_5\)-equivariant.

Conversely any Eulerian \(r\) of size \(n-10\) gives positive integer labels with sum \(3n\) and those deficits. Edge capacity and induced \(K_4\) strictness are automatic: even cuts and degrees are at most \(n-11\), since the total \(n-10\) is odd; thus \(\alpha\le m-2\) and \(d\le m-3\). For a triangle on \(S\) with complementary pair \(uv\),
\[
 \sum_{\{i,j\}\subset S}\alpha_{ij}=n-1-r_{uv}.
\]
For each multiedge meeting \(S\), exactly two of the three pair cuts count it; the only multiedges not counted have endpoints \(u,v\). Thus the only residual strictness condition is \(r_{uv}\le m-1\) for every \(uv\). At \(n=19\), it is automatic: an odd Eulerian multigraph has an odd simple cycle of length at least three, so at least two edges are outside any fixed pair and \(r_{uv}\le7\).

## Genuine position-space product and its limitation

Write \(s_{ij}=|x_i-x_j|\). The position factor on original \(K_5\) becomes
\[
 \prod_{ij}s_{ij}^{-2(q-3)}
 \prod_{uv}\left(\prod_{j\notin\{u,v\}}s_{uj}s_{vj}\right)^{r_{uv}}.
\]
Including the completion vertex 5 multiplies the uniform added-edge baseline \(\prod_i s_{i5}^{-4}\), and changes each \(uv\) bracket by the divisor \(s_{u5}s_{v5}\). This follows by flipping the pair/edge cut summations and \(\deg_r(i)\). Overall original numerator exponents are even, hence yield a polynomial in squared distances. However the uniform baseline does not itself give our inverse-unique separation: each completed \(i,j,5\) triangle of the baseline has sum \(q+1\), not \(q\). This identity is useful structural information, not a proof of a further direct factorization.

## Saturated unit negative-gap row at a min2 vertex

If \(d_i=2\), vertex \(i\) is isolated in \(r\), so every incident gap is \(-1\), \(\alpha_{ij}=d_j+1\) and \(\beta_{ij}+d_j=q-1\). Each of the remaining weighted \(K_4\) rows has \(\alpha\)-sum \(n-1\), which forces equality of each pair of opposite edge weights. Write \(x_P\) for the common original index on the two edges of matching \(P=(jk)|(vw)\). Then \(\sum_P x_P=n-1\) and
\[
 \max(1,m-1-d_j-d_k,m-1-d_v-d_w)
 \ \le x_P\le\
 \min(m,d_j+d_k-1,d_v+d_w-1).
\]
These are respectively the strict triangles containing \(i\) and negativity of all residual gaps. Other triangles have total \(n-1\). With two min2 vertices, the residual multigraph on the three high vertices is uniquely fixed by the high deficits: \(r_{ab}=d_a+d_b-d_c-2\). More than two min2 vertices cannot occur in an odd residual case, since a residual supported on at most two high vertices would force their additional degrees equal and total \(n\) even.

The completed-position swap \(i\leftrightarrow 5\) is also an exact duality to mixed Schwinger labels \(\alpha'_{ij}=q-d_j\) on the swapped row and unchanged elsewhere. The new completion deficits are \(d'_i=2\), \(d'_j=q-1-d_j\). Strict new triangles containing \(i\) match the complementary old ones by opposite-pair equality. All other cuts obey the usual strict induced-clique criteria. The exact original scalar period ratio is
\[
 \frac{I(\alpha')}{I(\alpha)}
 =\prod_{j\ne i}\frac{\Gamma(d_j)}{\Gamma(q-1-d_j)}.
\]
The swap has not produced three same-parity isolated stars: the swapped row is still gap \(-1\), and nonnegative gaps elsewhere lead to mixed three-point parity. No extra product-evaluation theorem is claimed.

## q19: independent parity/Burnside classification

Write \(r=s+2h\) with simple even graph \(s\). Its odd size is 3, 5, or 7; size nine would leave a one-edge odd complement. Thus \(s\) is a triangle, a pentagon, or \(K_5\) minus a triangle, and \(h\) has size 3, 2, or 1 respectively. Burnside on the stabilizer acting on ten possible edges counts orbits of \(h\). For an induced edge permutation of cycle lengths \(\ell\), its fixed multiplicity vectors of size \(k\) are the coefficient of \(t^k\) in \(\prod_\ell(1-t^\ell)^{-1}\). The exact orbit counts are \(33+9+3=45\), with the triangle class splitting 14 min2 and 19 min3, and both other classes entirely min3. The checker explicitly reconstructs all labels from these parity classes and matches the independent \(\alpha\)-profile residual hashes for min2 and min3. This is the complete failure locus of the direct positive-gap rule in q19, not a failure of the already-completed independent coefficient evaluations of min2/min3.

## Unified all-pole count and strictness exclusion

For any odd \(n\), write \(r=s+2h\), with simple even parity graph \(s\). On five vertices the odd choices for \(s\) are a triangle, pentagon, or \(K_5\) minus triangle, in sizes \(3,5,7\), respectively. A parity class is possible only for nonnegative \(k=(n-10-|s|)/2\). For a group \(G\) acting on the ten possible multiedges, let \(B_G(k)\) count its orbits of total multiplicity \(k\); \(B_G(k)=0\) for negative \(k\). Burnside with the product \(\prod_\ell(1-t^\ell)^{-1}\) for each element's induced edge-cycle lengths gives \(B_G(k)\).

Here the strict triangle bound \(r_e\le m-1\) rules out at most one edge in any \(r\) because \(|r|=2m-9<2m\). For each orbit representative \(e\) under \(G=\operatorname{Aut}(s)\), its violation threshold is \(h_e\ge b_e=\lceil(m-s_e)/2\rceil\). Subtracting \(b_e\) copies of that unique violating edge gives a bijection from the excluded \(G\)-orbits with distinguished edge in that orbit to size-\((k-b_e)\) multiplicity vectors modulo the stabilizer \(G_e\). Consequently the number of strict residual orbits of parity type \(s\) is exactly
\[
 B_{\operatorname{Aut}(s)}(k)-
 \sum_{e\in E(K_5)/\operatorname{Aut}(s)}
       B_{\operatorname{Aut}(s)_e}(k-b_e).
\]
The exclusion also works when the threshold leaves negative total, interpreted as zero. This is an exact finite cycle-index formula for this failure locus, not a fitted recurrence.

| doubled pole | strict all-negative orbits | min-deficit multiplicities | lex first canonical label |
|---:|---:|---|---|
| 11 | 0 | none | none |
| 13 | 1 | 2:1 | 3444444444 |
| 15 | 4 | 2:2, 3:2 | 3455455554 |
| 17 | 14 | 2:6, 3:8 | 3466466664 |
| 19 | 45 | 2:14, 3:31 | 3477477774 |
| 21 | 130 | 2:28, 3:89, 4:13 | 3488488884 |
| 23 | 342 | 2:51, 3:206, 4:85 | 3589589985 |

The first possible all-negative case is \(n=13\), a single triangle in \(r\) (no doubled edges), with two deficit-2 and three deficit-3 vertices. At \(n=23\) the first strictness exclusion is one triangle-parity orbit, with five doubled copies on a parity edge (thus \(r_e=11\)); its name is not included in the strict table. The independent small-pole checker reconstructs every \(\alpha\), verifies its strict convergences exactly, and agrees with the cycle-index formula.

[Compact q19 Burnside replay](k5_q19_all_negative_gap_burnside.py) and [all-pole small-count replay](k5_all_negative_gap_small_poles_burnside.py) reproduce the label hashes and independently reconstruct the strict indices.
