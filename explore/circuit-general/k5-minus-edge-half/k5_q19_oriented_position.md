# q19 exact oriented position pivots and three-one pocket identities

Every statement below is for the rational quotient by the already verified two-channel span \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\). The position identities are strict; no step applies IBP to a divergent shifted integrand.

## Triangular position rows

Write \(q=m+1/2\), \(n=2m+1\), and use the strict position row with reference vertex \(j\) and integration vertex \(v\ne j\). The diagonal coefficient is
\[
D=-3n+4\alpha_{vj}+2\sum_{k\ne v,j}\alpha_{vk}.
\]
It is odd and nonzero. Each shifted term removes one unit from \(vk\) and adds it at \(jk\) or \(vj\). In gap-star coordinates both choices decrease the star at \(j\) by one. Equivalently, in deficit coordinates both increase \(d_j\) by one and decrease one other deficit. Thus if \(j\) has maximal source deficit, any nonzero projected term other than the diagonal has strictly larger maximal deficit, even after canonicalization. Pick one legal row per eligible source. Distinct source labels and the strict comparison prove independence by a triangular minor. A recursive substitution over maximal deficit expresses those source periods rationally in the remaining positive labels (plus known direct labels); individual membership need not follow.

There is an exact cheap strict-admissibility criterion. Fix positive source \(a\), \(j\) of maximal deficit, and candidate \(v\ne j\). All six uncombined shifted integrals are strict if and only if:
1. \(d_j\le m-1\);
2. all four edges at \(j\) have \(\alpha\le m-1\);
3. all three edges from \(v\) to vertices other than \(j\) have \(\alpha\ge2\);
4. the three triangles containing \(v\) but not \(j\) have index sum at least \(m+2\).

The first checks the only increasing deficit under all shifts (K4 bound); the next two are edge caps and positivity. A triangle losing \(\alpha_{vk}\) is restored by either increased edge iff it contains \(j\); all other triangle constraints retain their margins. Global homogeneity is unchanged. In particular \(d_{\max}=m\) is a terminal obstruction to this orientation. A simple nonempty uniform family at each \(m\ge5\) takes the ten edge values in \(\{\lfloor(6m+3)/10\rfloor,\lceil(6m+3)/10\rceil\}\) with the prescribed sum. These balanced tuples satisfy edge and triangle margins and \(0<d_i<m\) (the \(m=5,6,7,8\) cases follow by counting high edges). Thus they give actual pivots, not only support candidates.

The q19 closed criterion agrees with 2,200 direct six-shift checks. Exactly 56,416 distinct positive orbit labels have oriented pivots, leaving 93,509 generators before shift rows. By maximal deficit 4 through 9, positive counts are \(547,16241,41551,43348,30473,17765\), with pivot counts \(477,10328,19634,16485,9492,0\). Ordered pivot tag SHA256 fdc927e0a7901f4ece4aa79baabea828a9d819c4ae6bd8807203a99f2d66ddce. The q15 control gives 4,395 of 15,998 pivots. The exact triangular direction alone produces no individually certified q19 positive orbit; the rank claim concerns relations.

## Three-one boundary pocket pair identity

Suppose exactly three source deficits equal one. Take \(v\) at such a vertex, \(j\) one of the other two vertices, and \(k\) the other. Apply the strict position row when admissible. The shifted terms decreasing a deficit-one value drop in the quotient. The only term with positive target is \(b=a-e_{vk}+e_{vj}\). Write \(c=n-2\alpha_{vj}-2>0\); since \(d_v=1\), the diagonal is exactly \(-c\), and the surviving shifted coefficient is also \(-c\). Thus
\[
[I_a]+[I_{a-e_{vk}+e_{vj}}]=0 .
\]
The two pockets, for \(m\ge4\), are precisely sorted deficits \((1,1,1,m-2,m)\) and \((1,1,1,m-1,m-1)\). More generally the parity of half the high-deficit gap flips across this pair transfer, so the pure position pair graph is bipartite. It cannot give an inconsistent minus-sign cycle by itself, though adding shifted relations might. The sign is a rational quotient relation, not a physical assertion that two positive scalar periods are negatives in the real numbers.

## Composition with compressed shifts

Let \(P\) denote the independently oriented position row span, and let \(\rho\) be recursive triangular elimination onto the remaining positive coordinates. The kernel of \(\rho\) is exactly \(P\). The lower-source Jacobi and stabilizer reductions preserve the shifted row span \(S\) before this substitution and hence also its image \(\rho(S)\). Thus the rank of the combined system is exactly \(\dim P+\operatorname{rank}\rho(S)\), not the sum of any separately measured ranks without projection. This gives a rigorous decomposition into deterministic exact pivots and a smaller unresolved problem; the possible fill produced by substitution is not assumed sparse.
