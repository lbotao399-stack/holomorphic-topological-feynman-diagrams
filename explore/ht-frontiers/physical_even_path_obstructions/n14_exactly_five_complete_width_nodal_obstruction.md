# Five complete positive internal widths with the sixth held

In the actual signed strict fourteen-loop fixture of the [six-width theorem](n14_complete_six_internal_width_obstruction.md), hold the added internal width on (4,15) equal to 1. Integrate the other five added internal widths on (4,10) through (4,14) independently over (0,∞). The original signed moving-w-cutoff function is still outside the ordinary algebraic-dlog word field. All crossing widths, the other exterior data, and the source assignment are unchanged. This is a five-axis result with the sixth held, not a substitution of the six-axis result.

## Positive measure and the third-kind relative class

The fixed inverse width is 1/2. Write a_i=(1+t_i)^(-1) for the five free original widths, σ=Σa_i, and u_i=a_i/σ. The exact normalized signed split is independent of u with positive measure σ^(13/2)∏u_i^(1/2). The physical domain is 0<σ<5, Σu_i=1 and 0<σ u_i<1. Below σ=1 the Dirichlet multiplier is (4π²/135135)σ^(13/2). Above that it is the actual nonnegative truncated simplex weight, bounded on the complete interval. The effective b=(1000+1/2+σ)^(-1) covers [2/2011,2/2001]; write β=2/2001 and b_1=2/2003 as in the [three-width nodal theorem](n12_exactly_three_complete_width_nodal_obstruction.md).

The active Gram, positive-domain absolute convergence and uniform analytic continuation arguments apply over the whole b interval. The fixed-source signed fourteen-mark numerator has degree at most six in each of the active x,y,z and the precision power is 17/2, so the absolute bound and each maintained z tail have the same power −5/2 as before. The contour replay explicitly verifies the common primary based paths and all sixty directed Bernstein approach inequalities. The unreduced signed graph has independent exact normalization checks at three different full positive splits at each of σ=2/3, 5/2, and 9/2, with the sixth width always exactly 1.

After the two original based variations and w differentiation the untruncated part, up to a fixed nonzero constant, integrates the relative differential
\[
 \eta=\frac{(1-kb)^7}{b^7} R(w,b)\frac{db}{Y},\qquad
 Y^2=(1-kb)q(w,b),\quad k=2001/2 .
\]
The signed numerator in R uses the actual fourteen-mark contraction. It contains a factor b³ at b=0 because every matching involving the six new marks uses at least three b factors. Other possible poles are at relative branch points, where the residues vanish, and the quartic infinities are regular by R=O(1). Hence the only possible residues are opposite residues ±r(w) at the two points over b=0, each of pole order at most four. The exact primitive denominators in the anchored relative de Rham jets are b³ L1^13 g^19 for the zeroth jet and b³ L1^14 g^20 for the first parameter jet. The modular replay tests enough distinct regular b points to determine the cleared rational identities.

At w=1 the exact base and derivative ranks are 57 and 60 at both primes. In the two second-kind basis modes followed by the b=0 residue mode, the base and derivative coordinates are
\[
\begin{array}{c|r r r|r r r}
p & \multicolumn{3}{c|}{\eta} & \multicolumn{3}{c}{\partial_w\eta}\\
1000003 & 883774 & 294029 & 66912 & 490694 & 394538 & 187962\\
1000033 & 272207 & 600116 & 788169 & 290070 & 323328 & 299072 .
\end{array}
\]
Thus r is nonzero, and the corresponding second-kind classes of the residue-normalized derivative, up to a nonzero scale, are (998595,568676) and (755095,565680). The j derivative is nonzero (271 and 299138), on the same relative quartic as the three-width example.

## Nodal endpoint transport and full tail

Use the same explicit annulus transport proof as in the [three-width theorem](n12_exactly_three_complete_width_nodal_obstruction.md): the upper endpoint is the fixed branch β, and a single secondary w loop about its collision with a simple moving branch gains exactly one nonzero compact vanishing cycle, up to orientation and puncture periods. It does not require a second endpoint loop. Full-range exact testing verifies regularity of b_1 and b=0 at all three nodal values and strict separation of every nodal event from every real tail root band on [2/2011,2/2003]. The exact minimum separation is again 844219285631066012/169352373322794345314983340282625, greater than 4×10^-15. The entire actual truncated tail keeps its real b contour and is unchanged by the same loop.

Divide the recovered relative period by the algebraic residue r(w) and differentiate in w. Puncture contributions then become constants and disappear. A nonzero compact cycle paired with the nonzero normalized second-kind class on the nonisotrivial elliptic family gives the same non-Liouvillian obstruction. Neither this operation nor taking the actual monodromy differences could turn an algebraic function of finitely many ordinary algebraic-dlog words into a non-Liouvillian germ. This certifies the full five-axis positive domain with the sixth frozen.

## Replays

With Python, SymPy, and the repository code/ on PYTHONPATH, run the [full-range nodal and tail geometry](verify_n14_full_five_width_nodal_geometry.py), the [direct original signed split replay](verify_n14_full_five_width_actual_split.py), and the [anchored normalized residue jet](verify_n14_full_five_width_normalized_jet.py) at each of primes 1000003 and 1000033. No claim for arbitrary odd free width counts or for a fully integrated numerical period follows from this finite example.
