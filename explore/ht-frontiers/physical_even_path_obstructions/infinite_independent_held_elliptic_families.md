# An arbitrarily large independent collection of genuine held elliptic systems

This theorem uses the already established signed even cross-cut path family and its boundary held-time cyclicity. It concerns the recovered cycle functions in one common normalized held coordinate, not final definite graph periods or independent numerical constants. It applies after any common finite algebraic base change.

## Exact tunable held branch data

Keep the standard eight-loop active graph and widths, except vary τ=t89/1000 and c=t04. This is the common τ convention on the even decorated family when using the same original active scale. Exact separate rank-one interpolation of its determinant and cross-adjugate gives the extracted cubic in w split as a nonzero constant times three affine factors f_i=A_i(τ,c)w+B_i(τ,c); the first two multiply to g and the third to L1. The explicit coefficients are printed by Replay A. Let
```
F(τ,c)=A1 A2 A3 (A1 B2−A2 B1)(A1 B3−A3 B1)(A2 B3−A3 B2).
```
This polynomial has separate degrees (9,9). Its nine irreducible factors are each linear in τ with coefficients affine in c. At c=0 and c=1, F has exact degree nine, is squarefree, and the two specializations have constant gcd. More strongly, for each displayed factor the determinant of its two affine coefficient functions of c is nonzero; thus the corresponding τ root is a strictly monotonic Möbius function wherever the denominator is nonzero.

The following uniform rational interval is certified by exact endpoint arithmetic: 0≤c≤1/10^10. For every factor its τ coefficient keeps a nonzero sign throughout, and its root moves monotonically in a closed rational band determined by its two endpoint values. The nine bands are disjoint. Their minimum gap is exactly
```
826836820698423077089 / 920968327463134148671850653276000
```
which is positive. Thus any two distinct widths c,c′ in this interval have disjoint sets of nine finite singularities. This result is stronger than a generic resultant avoidance argument; it certifies a whole interval, albeit not optimized in its size. A generic alternative follows from the gcd: for any finite list of already used roots τ_i, F(τ_i,c) cannot vanish identically, as otherwise τ_i would lie in both F(τ,0) and F(τ,1); each then excludes at most finitely many c. The exact separation assertion requires neither floating root proximity nor conjectural arithmetic independence.

For every width in the certified interval these points are genuine: at Ai=0 one finite branch meets the fixed fourth branch at fiber infinity, which is a two-branch node in coordinate 1/w; each pair resultant gives a finite collision of two labeled roots. Because every point is a simple root of the corresponding factor and no other nodal factor vanishes there, all collisions have linear branch separation and unit twist. Their local monodromy is a nontrivial squared Picard–Lefschetz transvection. Singularity statements here mean the underlying elliptic local system, not zeros of a scalar cyclic determinant. There may be additional apparent scalar-gauge poles, and the common held point at infinity is not used in any independence proof.

## Transfer to arbitrarily many physical loop counts

For one-return even path growth, with physical crossing width b and positive fixed path totals r_i, exact Schur elimination of the new cycles changes the old active return width to
```
c_eff=b/(1+b Σ_i 1/r_i).
```
All other active precision variables, including τ, have the same coordinates. The determinant factors by a nonzero held constant independent of x,y,z,w and τ; the cross-adjugate scales by the same constant in the corresponding precision identity. The cubic is therefore the old q at c_eff up to a nonzero cubic scaling, inducing the same elliptic local system (after a fixed square-root choice if needed). The graph's *signed section* is different; its nonzero cyclicity is established separately by the signed normalized overlap limit. At b→0 its normalized actual class and its held first derivative tend to the old c=0 anchor up to nonzero common scaling (and possibly an irrelevant derivative of that scale). The exact boundary wedge and j derivative are nonzero at both primes. Analyticity of the signed residue/shape jet gives nonzero class and cyclicity on some sufficiently small positive b interval for each fixed even m of added paths, as established in the earlier proof. No common lower bound for that interval over all m is claimed or needed.

Choose any finite collection of even loop counts from 8,10,12,... (or use a fixed graph with different held widths). For each choose a positive rational b small enough for the appropriate signed contour and cyclicity interval and for c_eff≤1/10^10. Since b↦c_eff is strictly increasing and maps a positive interval to a positive interval, choose the finitely many effective widths pairwise distinct; this is possible also for a countable sequence by induction. The genuine finite held punctures are then pairwise disjoint. Each graph yields an actual nonzero extracted rank-two SL2 cycle system. This proves existence without an unverified finite cutoff: if explicit positive values are desired for prescribed sizes, enumerate a rational sequence b down to zero and use the exact signed four-time checker and first-jet check. The verified open neighborhood guarantees eventual success, without implying feasible complexity for arbitrary sizes.

## Product independence and common finite covers

Restrict all selected systems to the common punctured held base. On a local loop around any finite genuine puncture of one system, all other systems have identity monodromy, even if their scalar gauges are apparent there. A common finite algebraic base change replaces that puncture loop by nonzero powers locally; the unipotent remains nontrivial and the identities remain identities. Each factor already has Zariski-dense SL2 from the two Legendre transvections and retains it under finite covers. In the joint Zariski group, a one-sided transvection gives its one-parameter additive subgroup by taking powers. Its normal closure within that side is the full corresponding SL2 because the projection to that side is surjective; conjugation preserves identity in every other side. Doing this independently for each side proves the joint group is the direct product of as many SL2 factors as chosen. This proves functional independence of the corresponding irreducible two-dimensional orbit spaces, not arithmetic independence. In particular on a common regular base any sum of one nonzero recovered cycle period from each of k chosen systems has homogeneous scalar order exactly 2k: its monodromy orbit spans the direct sum, while a common left multiple of the k scalar order-two operators gives the upper bound. The conclusion compares systems over the same held coordinate, not after separate unrelated changes of parameter for each graph.

## Exact Replay A: determinant interpolation, factorization, disjoint width bands

Run with SymPy and the pinned graph cycle module on PYTHONPATH. The printed approximate bands are illustrative; exact inequalities and the minimum rational gap are derived from expressions over Q. Old branch and cyclicity anchors are documented in the prior general even family and n12 held-system packets.

With the repository `code/` directory on `PYTHONPATH`, run `python verify_exact_effective_width_puncture_separation.py`.
