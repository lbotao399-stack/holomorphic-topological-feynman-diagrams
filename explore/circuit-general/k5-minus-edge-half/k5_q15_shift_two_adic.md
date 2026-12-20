# Packed q15/2 positive-deficit shift rank and exact two-adic lifts

All positive-deficit upper columns at \(q=15/2\) are indexed in lexicographic order. Apply the lower q13-to-q15 ordinary and singly marked shifts and drop analytically resolved nonpositive-deficit targets. All lower period right hand sides lie in the established \(V=\mathbb Q\pi^5+\mathbb Q\pi^7\). At each source the projected integer rows retain full canonical cotree multiplicities; dividing row content is legitimate exact rational scaling. The resulting rank problem has 15,998 columns, 9,411 candidate lower sources with no negative deficits, and 103,521 nonempty row occurrences.

## Certified arithmetic and resource improvements

A direct Python big-int block table on all parity rows did not beat the previous prefix certificate: it exceeded 12M block updates at 4,792 pivots in about 39 s. A NumPy packed-word implementation instead starts with all parity rows sorted by width and original tag, stores them as uint64 words, and applies exact block XOR tables per ten-column block. A structural-matching subset has full support rank 15,998 but only 13,484 arithmetic pivots, correctly distinguishing support from rank. The completed all-row ordinary GF(2) computation runs on 97,457 distinct parity rows, gives 15,930 exact pivots and leaves 68 binary free coordinates. This is not a characteristic-zero deficiency.

## Exact lifting lemma

Let \(A\) be the integer projected matrix and \(X\) a binary kernel basis of \(A\bmod2\), normalized to the identity in the chosen free coordinates and lifted entrywise to 0/1 integers. Replace each corresponding free column by the column \(AX/2\), with untouched nonfree columns. Each entry is an integer by the verified kernel equations. Before dividing the last columns by two, the transformation is unimodular up to the pivot/free column permutation, since the free-coordinate block of \(X\) is the identity. Dividing then preserves rational rank. Thus the binary rank of the transformed integer matrix is an exact rational rank lower bound for the original matrix, not inference from probabilistic rank stabilization.

To compute the lifted matrix modulo two, split each input vector into its bit-zero and bit-one masks \(r_0,r_1\). For a binary kernel column \(x\), the new entry modulo two equals
\[
\left(\tfrac12\operatorname{popcount}(r_0\mathbin{\&}x)+
 \operatorname{popcount}(r_1\mathbin{\&}x)\right)\bmod2.
\]
If another lift is needed, also use the bit-two mask to compute the first transform modulo four. The source code verifies that each positional dot product used for division is even. Higher powers are not assumed to terminate. As independent functional checks, block factorization at widths 3, 5, 8 agrees with scalar GF(2) elimination on q9 input, and one binary lift raises its rank from 120 to the independently verified characteristic-zero rank 123.

The q15 first lift exhausts 97,614 distinct parity rows and proves rank at least 15,997 over the rationals. The remaining single free coordinate in this basis is the lex label 4445455554; this does not assert that it is the only unresolved original orbit individually. The 68-coordinate and one-coordinate kernels refer to different exact integer matrices connected by the stated rational column transforms.


## Full closure after the second lift

The first-lift matrix' remaining exact binary kernel has dimension one. Compute the first transform modulo four from the original rows modulo eight. At each original row, add the counts from the coefficient bit planes with weights 1, 2 and 4, divide by two exactly in the first replaced-column set, retain the low two bits, and apply the second normalized kernel column. This is precisely the second rationally invertible transform from the lifting lemma, applied to the actual integer first-lift matrix. The resulting twice-lifted integer matrix has full rank 15,998 modulo two. The result is a characteristic-zero full-rank certificate, not a rank estimate based on stabilizing numerics.

| stage | distinct binary rows | exact rank mod 2 | selected tag SHA256 |
|---|---:|---:|---|
| original | 97,457 | 15,930 | 7fa428cd848382476b871b963a10d60514d03674b45bcdfc67bae1e771e1e2f3 |
| first lift | 97,614 | 15,997 | 7150557bec44a59a0254d7e3ee346da104f03217389c36faeaebe18033df3557 |
| second lift | 97,614 | 15,998 | acf524955ec7d05d49ff3b8a325be05f55e7bd551dcd08c54cbe237f3df8c966 |

Each digest is over the original ordered source label and zero-based mark of rows selected after the corresponding exact column transformation. The program deterministically regenerates all integer occurrences before selecting parity representatives at each stage. The three exact arithmetic stages exhaust their inputs within separate 8-billion XOR-word and shared 175-second wall caps. A single-threaded cold run completed in 89.29 seconds, peak RSS 878,280 KiB, exit code zero; the packed matrix allocation is independently capped at 225 MiB. No q17 arithmetic is required or performed.

Combining this rank witness with direct nonpositive-deficit evaluation and the already proven q13 shift span gives the q15 two-channel upper bound using cotree shifts alone, independently of the earlier position-assisted q15 proof. Ordinary shifts carry the two-dimensional lower bound from q13, so the span is sharp. The result is no new complete individual coefficient table.
