# Transfer of the global root-angle contraction to positive K5 modes k>=2

Keep the previously accepted strict whole interval (-.123211,.007138) after the global mode-one angular replacement. This note changes only booked positive upper suppliers at k>=2. The original shared .8053 placement factor, the mode-one exception on the matched small-side cells, every geometric deletion, the k0 term, and every lower bound remain unchanged.

Let theta be the outgoing root direction measured relative to the local axial tangent. With each true labelled shape fixed, use the proof in GLOBAL_K1_WEIGHTED_ANGLE.md to bound
    cosh U(theta)-1 <= q_theta [cosh u-1],  0<=q_theta<=1,
where u=(P+Q)/2 and U(theta) bounds the actual |X|. The existing weighted Haar bound has [avg_theta q_theta^3]^(1/3)<.82261 at every true shape.

## Mode two and the two analytic rims

For the compact k2 side supplier the positive score majorant at A=cosh u is

    S(A,D) = (A-1)+(A-9/4)_+ (cosh D-1).

It follows directly from cosh(3Y/2)>=1+(9/4)(cosh Y-1) and |Y|<=D. This same majorant applies at A_theta=cosh U(theta) because that bounds the actual cosh X. Since
    (A_theta-9/4)_+ <= q_theta (A-9/4)_+,
which follows by writing the threshold as 5/4 above 1 and using q_theta<=1, the full compact supplier scales by q_theta before the weighted orientation integration.

The original analytic r>6 rim for k2 and the original r>24 rim for k1 both bound the abstract cubic maximum, not merely the score at a restricted placement: for every independent |X|<=u, |Y|<=D,
    cosh X cosh Y-cosh(3Y/2)
      <= (cosh X-1)cosh Y
      <= u^2 exp(u+D)/2
      <= L^2 exp(u+D)/8.
The k2 bound retains the u^2 angular factor where used in that proof. The cubic maximum contracts by q_theta by its nonpositive intercept, as already proved for k1; all later positive radial estimates for its enclosing majorant stay valid. Hence the original k2 compact and rim together each acquire the same global .82261 factor, without rerunning any cells.

## Higher modes: distinguish shape direction and absolute root orientation

Before the accepted cosh-chord contraction, the positive higher-mode score was bounded by (cosh u-1)cosh D: retaining cosh D rather than bounding it by exp D is exactly the improvement that produced the four-angle chord ledger. At fixed true shape and root orientation we may replace it by

    (cosh U(theta)-1)cosh D <= q_theta (cosh u-1)cosh D.

Place q_theta solely in the root L3 factor of Holder. Its averaged norm is uniformly at most .82261, independent of the two true root side lengths, the signed true relative angle gamma, and the point x. The other two L3 placement norms stay the original full norms. This removes the absolute orientation theta before any relative-shape integration.

The chord variable is a different angle: z parametrizes the tangent-triangle ellipse in the preexisting *relative shape* calculation, with (1-z^2)/2=D_tangent/L_tangent. Its nonnegative polynomial measure and convex exponential shifts are intact. The uniform root-angle estimate has no dependence on this shape direction, so it multiplies the already booked four-chord reductions. Retain both prior factors exactly once. For k>=256 the same root-angle argument applies to the old positive analytic remainder as well; that remainder uses the coarser shape cap u^2 exp(u+D)/2 (or its later radial majorants), but the score before that inequality already has q_theta. No new shape chord is imposed on this tail beyond what the prior accepted bound used.

## Exact recomposition

The k2 numerical positive supplier prior to this transfer has accepted floor .0014197*.8053/.817. The post-chord higher suppliers are exact positive budgets (not statements about the signs of physical contributions). Their sum for k3 and above, including the old far remainder, is about .002451727403961. The replay exactly reproduces this sum by pinned positive cosh-chord rules and combines it with the conservative k2 floor.

Starting from .007138, replacing k2 alone with .82261 times its booked allowance gives strict .006890. Replacing k2 plus all higher positive entries gives strict .006455. Lower -.123211 is unchanged. There is no subtraction from a physical amplitude or from an already tightened upper on a k1 region, and no duplicate orientation or Laurent averaging. The whole sign remains unresolved.
