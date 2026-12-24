# Endpoint four-terminal fold: an exact narrow bracket and inward comparison

At the physical ratio b=6/5, the actual transverse negative-phase fold on the identified local branch lies in

    (8151297/10000000, 4075649/5000000).

The exact upper limit is 0.8151298. Together with the [full lower strip](../ht-four-terminal-global-to-seventeen-twenty-fifths/README.md), this implies

    17/25 < T_* < 4075649/5000000.

The lower endpoint of the narrower interval is a lower bound **only for this fixed-ratio fold**, not for the first event over all ratios.

The pinned compiler and its exact error estimates are reused from the [previous upper witness](../ht-four-terminal-upper-witness-81525/README.md). Uniform strict convexity and opposite phase-derivative signs at the two endpoints of the phase box give exactly one enclosed stationary minimum at each time in the parent box. The physical time derivative is strictly positive. At the new earlier time an exact rational test phase gives a strictly negative value. At the new later time two strict derivative fences pin the unique stationary minimum in a tiny exact bracket; the complete bracket has strictly positive value. Thus the branch has a single transverse crossing in the new narrow interval, without a positivity test across unrelated phases or ratios.

For the separate inward comparison, write z=1/b, k=t/(1+t), q=(1+z)k and call the normalized phase function H. For its polynomial numerator coefficients U_j define V_j=(1+z) partial_z U_j-k partial_k U_j. If J uses V_j instead of U_j in the same moment integral, then (1+z) H_z=k H_k+J exactly: the derivative of q cancels in the difference. The checker uses the same angular exponent and the same degree-dependent tail bounds, with the exact coefficient norm of V. At the fixed endpoint z=5/6 this expression is strictly negative on the entire parent box [0.8150,0.8153] times [-7.15,-6.90]. At the unique stationary fold, the Jacobian in time and phase has determinant H_t H_xixi>0, so the implicit fold branch exists on an open neighborhood. There t_f'(b)=H_z/(b^2 H_t)<0 at the endpoint. The same branch therefore has later folds immediately inward from b=6/5. This is a local comparison, not a proof that the earliest event among all branches occurs at the endpoint.

Replay: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u verify.py` with NumPy and SymPy. All exact predicates passed in the isolated replay. SHA-256: source `06f898c6ddc4cfbe43185515b97462b3eb46b48e6be5034752e4ff3ef15d2e44`; full receipt `775c77172f5e8a96463cc03e8aed53ad3c5cabaa267ba3b9c918ae5f5862808a`.

The [explicit two-strip continuation](../ht-four-terminal-endpoint-fold-continuation/README.md) makes the local inward comparison effective over a specified physical ratio neighborhood.
