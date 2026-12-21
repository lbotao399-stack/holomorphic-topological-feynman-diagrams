# An actual ordinary minimum fold reverses direction in b

The correct physical finite source has a unique **ratio-projection turn** in the open max-norm radius-10^(-8) box centered at
(b,t,xi) = (4.75374413981058, .270639490508062, −3.05211729493672).
Here F=F_xi=F_t=0, but F_xixi>.030813>0 in the positive source normalization, so this is an ordinary minimum fold, not a triple source zero. Also F_b<−.035937. This supplies an actual example of the ratio-turn obstruction required for a minimum fold to reverse direction in b. No rigorous identification with the local cusp minimum branch or the old small-ratio minimum branch is made.

The exact checker uses the established p-specific physical master (each polynomial with p_j absorbed powers has residual exponent 1/2−p_j), outward rational rounding, and verified geometric exponential and binomial tails. The interval Krawczyk system is (F,F_xi,F_t) in (b,t,xi); the inverse of its center Jacobian midpoint is a rational preconditioner. The fixed-point centering error is below r×10^(-6), and the preconditioned Jacobian error row norm is below .000126. Hence a unique actual solution is inside the box. The derivative signs and curvature interval below are exact rational bounds on the box.

Near that solution, solve the ordinary fold equations (F,F_xi)=0 as (b,xi) functions of t. The relevant determinant is F_b F_xixi≠0. The b derivative is −F_t/F_b=0 at the turn, and the xi derivative is −F_(xi t)/F_xixi. Differentiating once more gives
b''(t)=−[F_tt−F_(xi t)^2/F_xixi]/F_b.
The certified interval is (−10.959,−10.957). Hence the fold arc has a strict local maximum of b, with neither a triple source zero nor a breakdown of the fold set itself. At the actual pin C>0 and the strictly decreasing density gives the cap of three real zeros with multiplicity. The ordinary negative-phase double minimum contributes two, while the opposite physical tail signs force one additional simple real root; no further real root fits the cap.


[Exact corrected physical source replay](hepp_ht_mixed_four_terminal_actual_minimum_fold_ratio_turn_replay.py).
