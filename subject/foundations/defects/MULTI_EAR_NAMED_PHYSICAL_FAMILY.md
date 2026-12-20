# Named multi-ear physical family; explicit new rank-eleven case

> **Normalization correction:** The absolute values here use the original real Schwinger convention. See the [measure conversion](ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md); relative ratios and whole-graph finite-width error bounds are unchanged.


Take a central K4 at sites 0,1,2,3, with k passive simple two-segment ears 0→s_i→1, i=1,...,k, all ear sites distinct. Attach one even K4 leaf to each s_i, sharing no other sites. Append one high root edge r→0 with fixed real A>0. Give the center source (-1,+1,0,0) on its old sites, zero ear sources, and each leaf the reference K4 source with its shared site first. The source assigned to a shared site is the sum of the local sources. These are simple detached low graphs, with n=4+4k free sites, 6+8k low edges, and h=3+4k ordinary cycles.

The following is one **named single physical label** for every k≥1:
* Each of the central and leaf K4s in its local order (01,02,03,12,13,23) gets (D,D,N,D,D,N).
* Every ear gets D on 0→s_i, N on s_i→1.
* The high root edge is N.

All integrated vertex outgoing parity equations for even profiles hold. With bounded even tents supported near zero, the fully physical complete inward lower chain has nonzero localized limit. Define R_k below; its normalized magnitude is strictly greater than R_k/(9·3^k). In particular **k=2 gives a named rank-eleven amplitude of localized magnitude >1/16,796,160 and nonzero actual finite-width amplitude for every 0<δ/A≤10^-610**. This is a new physical topology and finite-width certificate, not an exact value of the named amplitude or a recalculation of the one-ear fixed signed normalization.

## Marking all ears and detecting the physical sign

The star block-tree orientation allocation forces every gluing edge to mark its central ear site: each even K4 leaf has zero one-mark moment by real sign parity. The product of orientation/matching factors therefore contributes a surrogate sector factor 2^-k, canceled by the original-measure normalization factor 2^k, times the marked central coefficient times the unmarked leaf coefficients, up to one common sign. The center has real parity (-1)^k, consistent with its k marks.

For each passive ear use the independent q,y,φ rotation and mark of the single-ear proof. Each hol ear row has its own effective dlog s_i column and no dφ_i. Its old core real and hol rows have no y_i or φ_i components. Consequently the only term saturating each local dφ_i and dy_i is the term proportional to y_i dy_i∧dφ_i; a missing mark on one ear would make that term integrate to zero. With the k specified marks the result is the positive diagonal endpoint load

    exp[−p x0²−q x1²],
    p=Σ_i 1/t_front,i,   q=Σ_i 1/t_back,i.

It is independent of each ear chord image sign: choose the front tree image direct and replace the back endpoint x1 by σ_i x1 in that ear rotation, then its scalar endpoint Gaussian is unchanged. Thus the N chord choices double each ear's contribution. As in the one-ear case the passive and active reflection symmetries of the central core survive because these positive loads are symmetric under terminal swap accompanied by reversing every ear split, and the new hol radial factors are symmetric functions of the terminal resistance. All-direct/any balanced core top wedges vanish by signed translation; lone passive23 and all-negative core vanish by passive swap. For the two remaining orbit types the old singly reflected01 conditional covariance retains its strict sign; the old singly reflected02 Wick numerator after the additions p x0²+q x1² is exactly the strictly opposite-sign polynomial of ODD_EAR_NAMED_PHYSICAL_WINNER.md. That identity holds for all positive p,q, regardless of how many ears created them. The chosen core labels thus supply E_k+2M_k with E_k,M_k the same strict sign and |E_k|=R_k/9 for the signed reference core with k marked ears. Ear factors 2^k multiply the already original-measure gluing factor one, each even named leaf has magnitude 1/6, and the claimed strict physical lower bound follows.

## Universal positive integral and explicit estimates

Let a be core reflected conductance, C the effective terminal conductance of the ordinary core with 01 deleted, c_i=1/(t_front,i+t_back,i), T=a+C+Σ c_i, and α_i=sin²φ_i. Write ρ=a/T, t=C/T, z_i=c_i/T, so ρ+t+Σ z_i=1. The exact ratio R_k of signed marked reference-center magnitude to the unmarked reference K4 magnitude is

    R_k = 3 (2/π)^k ∫_simplex t² dρ dz_1...dz_k
                              ∫_(0,π/2)^k G_k dφ_1...dφ_k,
    G_k = sqrt[ρt / (ρt+(ρ+t)(P'+Q')/4+P'Q'/4)],
    P'=Σ z_i/α_i,   Q'=Σ z_i/(1−α_i).

To derive this, old and new terminal drops are (a+C)^−1 and T^−1. Each extra independent hol cycle supplies the new terminal drop. The cycle Gram adds factor ∏ s_i (1+Σ c_i/(a+C)), where s_i=1/c_i; contract each ear to its effective time, then use the rank-one ordinary terminal Laplacian update. The original core cubic scales by ((a+C)/T)^3. Thus the hol multiplier is ∏ c_i (a+C)^4/T^(k+4). Original real normalization adds (2/π)^k (two extra normalized edge factors and one more real time slot per ear). Extra endpoint loads have simultaneous precision in x0±x1, determinant increased from aC to aC+(a+C)(p+q)/4+pq/4, giving exactly G_k. Multiply by the unintegrated reference factor C³ da/(a+C)^4 and use dlog s_i in absolute orientation. The C powers cancel under the simplex change, whose Jacobian is C^(k+1)/t^(k+2), leaving t². Divide by the original exact a integral 1/3. The one-ear case reduces to the independent exact R_1=3/28.

Since 0<G_k<1 on the open domain, the simplex Beta integral gives R_k<6/(k+3)!. For a constructive lower bound restrict every ρ,z_i to [1/(4(k+1)),1/(2(k+1))] and every φ_i to [π/6,π/3]. Then t≥1/2, P',Q'≤2, and G_k>1/(5√(k+1)). The box volume yields

    R_k > 3^(1−k) / [20 √(k+1) (4(k+1))^(k+1)].

At k=2 this implies the claimed normalized physical bound >1/16,796,160 (using √3<2), rather than requiring the unknown mixed-core magnitude.

## Full-chain and finite-width checks

For localization, any low edge incident to the positive root forces a forbidden nonzero real site height or is incompatible. All other proper low sets that leave a free real affine position are suppressed by the shrinking tents. Multiple unbalanced low components vanish by the joined-matroid block rule; a connected unbalanced low set containing all n sites must have m=2n−2=6+8k and is therefore the entire detached low graph. The preceding evaluation is thus the complete localized inward chain. At k=2 there are E=23 original edges, n=12 real coordinates and h=11 hol cycles. The high-pivot clipping formula gives B=2115,H=2736605872,C_bound<10^293, with total absolute source less than 23. Hence δ/A≤10^-610 bounds the difference from the localized amplitude by <10^-12, below the new strict magnitude bound. The check_multi_ear_named_physical_family.py replay verifies simple topology, exact full label parity for the family, the k=2 comparison, and integer width arithmetic.
