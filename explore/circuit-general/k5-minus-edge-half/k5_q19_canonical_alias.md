# Exact postcanonical source-local q19 alias and purity audit

For each fixed lower tuple \(a\), the positively projecting cotrees are indexed before any canonical merge. Two of their upper tuples are in the same vertex-permutation orbit precisely if some \(\sigma\in S_5\) obeys
\[
a+\mathbf 1_{C'}=\sigma(a)+\mathbf 1_{\sigma C}.
\]
Thus \(\delta=\sigma(a)-a\) has values only \(-1,0,1\). Given such a near permutation and a positively projecting cotree \(C\), require \(\sigma C\) to avoid every edge with \(\delta=1\) and contain every edge with \(\delta=-1\). Then the only possible alias is
\[
C'=(\sigma C\cup\{e:\delta_e=1\})\setminus\{e:\delta_e=-1\}.
\]
Check that \(C'\) is a cotree. If so, the displayed equalities are exact, and its positivity follows by permutation invariance. These are ten-bit set-operation checks. Take the union-find closure over all near permutations and eligible cotrees. Necessity and sufficiency of the tuple equality give precisely the canonical upper labels after quotient, without individually canonicalizing the upper graph for every tree. A true source stabilizer has \(\delta=0\), and removes the known stabilizer tree orbits before checking nontrivial near permutations.

For each resulting alias class, count the marked-edge incidences over all its constituent trees. On this exact postcanonical source-local matrix, compute integer row ranks and, for each upper sorted deficit stratum that occurs, its rank drop on deleting that stratum. This drop measures the dimension of combinations supported only on that single stratum. It preserves actual canonical multiplicities. Sources with no extra aliases retain the earlier stabilizer model and its already-proved no-pure-stratum result for these poles.

The cold q19 run:
- 99,662 retained lower sources;
- 45,274 sources have a near permutation outside the stabilizer;
- 26,620 actually merge additional tree orbits, for 111,284 extra union operations;
- total source-local rank before and after those merges is the same 926,585 (each row-rank map can only decrease, so none decreases individually);
- no source yields a nonzero pure positive sorted-deficit stratum row, after exact postcanonical coefficient aggregation.
- 56 full per-source alias groupings agreed exactly with independent upper canonicalization.

The computation is strictly source-local, has no orbit-sized matrix factor, and took 209.66 seconds with low process priority. It extends the q19 purity obstruction from the indexed/stabilizer model to actual canonical source rows. It is not an obstruction to cancellation between different sources or to full rank of the total system.
