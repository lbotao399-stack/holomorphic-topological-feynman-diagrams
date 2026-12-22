# Exact one-sided score refinement for K5 mode three

In the original physical regular A-E direction, the accepted mode-three upper is about 0.00372986113027. Replace it by the strict certified upper 0.002098546. No positive A-mode allocation, old finite-mode lower, or existing shape deletion is changed. The same mode-independent inequality can refine all remaining positive Haar suppliers; the verifier separates those optional replacements.

Fix the true triangle with side lengths P,Q,D, L=P+Q+D, and put u=(P+Q)/2. The physical root-marked scores are A=cosh X cosh Y and E=cosh(3Y/2), with |X|<=u, |Y|<=D. Since E>=cosh Y and cosh Y<=exp(D),

    A-E <= (cosh u-1) exp(D)
        = (u^2/2) exp(u+D) [integral_0^1 exp(-ut) dt]^2.

The equality is the elementary identity cosh u-1=exp(u)(1-exp(-u))^2/2, with the u=0 case by continuity. In the old proof the last squared integral was replaced by one. Since the true triangle inequality gives u>=L/4, the squared integral can instead be bounded above by [integral_0^1 exp(-Lt/4) dt]^2. This step preserves the existing u^2 angle factor 76/165 on the unchanged positive side; we do not replace u^2 by its lower bound or claim that the old angular gain was absent.

For an integer N>=1, the N-panel trapezoid on [0,1] bounds exp(-Lt/4) from above by convexity. The sum of the positive trapezoid terms squared is exactly

    sum_{i,j=0}^N w_i w_j exp[-L(i+j)/(4N)],

where endpoint weights are 1/(2N) and other weights are 1/N. All terms are nonnegative. The existing true-radial calculation can therefore be applied separately with b = k-1/2+(i+j)/(4N). The weighted physical factor (k+1)^5/120, mode-specific beta denominators 2k+1 and 2k+3, signed 4/9 score factor, independent angular factor 76/165 and common Haar placement factor 817/1000 are all unchanged. In each mixture term the Gamma(6,b) and Gamma(7,b) Jacobian ratios must be evaluated at its shifted b: (2b+1)/(2b+7) and (2b+1)/(2b+8), respectively. Keeping the ratios at the unshifted rate would not give the stated argument.

## Ledger and optional extension

N=8 is used in the exact Fraction replay. The previous k3 entry is the 817/1000-scaled positive b(3,+) of the retained Jacobian/angle finite-mode proof; the new bound is a replacement of that entry only. It lowers the current whole strict upper 0.011290 to 0.009659. Keep k0,k1,k2 and the existing negative-side ledger unchanged. The proof applies without a true-side mesh or any new marked-placement assumption.

The proof can likewise replace k4,k5,k6 positive suppliers, which use exactly the same old formula at those indices. On the positive tail apply the mixture to k=7,...,255 but leave the old far k>=256 positive remainder untouched after its existing Haar, angular, and signed-score factors; for the far remainder this simply uses the trivial bound that the squared integral is at most one. The mixed finite-plus-tail result replaces precisely the old positive entries, not an already-replaced tail on top of its previous debit. The original negative-tail allowance stays at its most recent angular/Jacobian value. No result proves the whole sign.

The full stated replacement (modes 3–6 and the positive tail through mode 255) gives the strict whole interval `-0.123224 < R_E−R_A < 0.009101`. Run `python verify_k3_score_shape.py <pinned-predecessor-directory>` as the directed check; all predecessor input hashes and exact outward arithmetic were independently checked. The sign remains open.
