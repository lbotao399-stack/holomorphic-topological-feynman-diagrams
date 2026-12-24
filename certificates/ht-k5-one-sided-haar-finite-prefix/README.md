# One-sided Haar bounds materially tighten the whole finite E−A prefix

For the original physical regular difference R_E−R_A=−W(0)/120, the full interval is now (−0.235828,0.040896). The large-mode tail k≥7 is the unchanged previously proved .002899 bound. The improvement instead comes from the true finite modes k=4,5,6 on their entire original shape support, separately enclosed using the signed common carrier.

With E=cosh(3Y/2), A=cosh X cosh Y, and M=(P+Q)/2+D, note that E≥cosh Y. Thus
 A−E ≤ (cosh X−1)cosh Y ≤ (X²/2)e^M ≤ (1/8)L²e^M.
For the opposite side,
 E−A ≤ cosh(3Y/2)−cosh Y
     ≤ (5/8)Y² exp(3|Y|/2) ≤ (5/32)L²e^M .
The middle bound follows by integrating sinh(t)≤t exp(3|Y|/2) for |Y|≤t≤3|Y|/2. These are signed pointwise upper bounds and remain valid where the respective difference is negative. They replace the previous absolute 9/32 coefficient by 4/32 or 5/32. All the other exact Haar and true radial estimates remain unchanged. Thus, with w_k=(k+1)^5/120 and B_k the previous weighted absolute Haar envelope, each true signed finite mode satisfies
 −(5/9)B_k ≤ w_k(a_A,k−a_E,k) ≤ (4/9)B_k.
There is no claim that this proves an individual mode positive or negative.

For the lower prefix endpoint, take the larger of the old direct one-mode lower and the new signed Haar lower in k=4,5,6, preserving exact k0..3 as previously. For the upper endpoint, optimize the whole A positive mass budget only over k=0..3, but first reserve the verified A lower masses in modes 4,5,6. Then bound the actual signed physical contributions in k=4,5,6 directly by the new one-sided Haar highs. This is a disjoint-in-mode calculation; do not reuse the old optimized A k0 (that optimizer had already spent mass on the earlier k4..6 upper ceilings). The unchanged k≥7 actual tail is added exactly once.

Exact replay through the prior pinned finite prefix and Haar dependencies gives −.23582769082015828 and .04089526773933769 as diagnostic displays of the exact rational endpoints. No new numerical quadrature, low-mode source rerun or folded compact approximation is required, and zero remains in the interval.

Run the standalone exact Fraction replay with python3 replay.py prefix_inputs.json. The input file is a conservative 90-bit outward enclosure of the already directed positive mode and total-mass bounds. The whole-domain tail is independently recomputed at the same normalization.
