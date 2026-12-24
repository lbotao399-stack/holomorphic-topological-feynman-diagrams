# Exact negative true-shape deletion from the established k1 upper cubature

This is a legitimate debit from the exact OLD numerical upper sum, not a subtraction of the physical magnitude of a differently normalized local wedge. In the whole physical regular difference the outward upper .013849 improves to .013833, while the previously accepted lower −.125159 is unchanged. The absolute gain is modest: a little above 1.6e−5. The whole regular sign remains undetermined.

For mode k1, define the whole TRUE side-shape mask Q by
 2(D_max−D_min)+(1/2)D_max ≤ 2/3.
For every placement of a triangle in Q, including arbitrary axial/transverse heights, the actual positive mark coefficients obey
 log(B_max/B_min) ≤ 2(D_max−D_min)+(1/2) max_(i,j)|t_i−t_j| .
Here the exact log slope of f_1(D)=exp(D/2)J_1(exp(−2D)) is at most 2, and log cosh(t) is 1-Lipschitz. The metric gives |t_i−t_j|≤D_ij. Thus Bmax/Bmin≤exp(2/3)<2 (equivalently log 2=2 arctanh(1/3)>2/3). The verified universal axial score balance P≥2N implies the original regular permutation-averaged contribution on Q is nonpositive. This Q is invariant under all site permutations and the anchor reflection because it depends only on the unordered true side lengths.

The exact old positive Haar upper is the rectangular true-side cubature in ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py, followed by its own r>24 rim. It is permissible to bound only Q^c using the old rectangles, because the actual physical contribution on Q is ≤0. For each old rectangle compute lower and upper bounds for all three sides from its original r,t,s parameters. If (5/2) max(D^upper)−2 min(D^lower)≤2/3, the entire rectangle lies in Q and can be deleted from the old upper sum. IT IS NOT REQUIRED that the collection of deleted rectangles itself be permutation invariant: the exact negative owner is all of Q, whereas retaining all undeleted upper rectangles simply covers Q^c and may still overcount some unused parts of Q. No contribution on partial rectangles, r>24, or other modes is changed.

The matcher imports the pinned previous exact elementary functions, compile-time radial subdivision, t/s counts and rounding conventions. It visits the old inexpensive geometric mask but evaluates the previous exact positive upper integrand ONLY on selected boxes. Formula for a selected box is identical to the previous source (same beta min, square roots, per-cell integer ceiling, radial area, and scale including .817). On the observed exact selected replay, 2198 boxes in 21 radial slabs contributed a rational charge whose diagnostic decimal is .000016000577523788323, wall 2.11s, and no full mesh replay. The checker pins the old source SHA and verifies the selected count and directed inequalities. Subtracting this charge from the previous strict outward .013849 gives .013832999422476212 diagnostically, hence strict outward .013833. The previous .013849 already included the old whole k1 box sum once; the exact selected summands above are removed once. There is no second subtraction of any physical mass or rounded intermediate bound.

Optional stronger MASK without claiming a replay: J'_D≤m/(2k+3), m=exp(−2D), while J≥J(1)=2/[(2k+1)(2k+3)]. Thus at k1 log f'_D≤1/2+(3/2)exp(−2D), giving the valid relaxed-range sufficient shape test
 (1/2)Dmax + (1/2)(Dmax−Dmin) +(3/4)[exp(−2Dmin)−exp(−2Dmax)] ≤ 2/3.
It contains the present deleted owner and can certify more cells at moderate sides. That larger deletion has NOT been run or included in any endpoint here.


Portable exact replay: `python3 ht_mixed_K5_EA_shape_only_k1_archive_deletion.py`. It imports the pinned original positive upper and reevaluates only the deleted cells.
