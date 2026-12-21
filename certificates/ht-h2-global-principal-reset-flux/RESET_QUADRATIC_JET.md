# Directed real quadratic coefficient of the signed-cut reset

Write the normalized reference-transport reset as R(g,w)=[T(g,w)−T(0,w)]/(8 J00 g), with its analytic value at g=0. In the [Taylor convention](RESET_BIVARIATE_TAYLOR.md), its coefficient c10 satisfies

    -0.2423051531845 ≤ Re c10 ≤ -0.013116581581.

This is the coefficient of g in R, hence the real coefficient of g² in the unnormalized signed correction is 8 J00 times this interval. It is not a statement about physical off-real detuning or a fresh principal rebranch at the target.

Follow the exact compact corner charts and notation of [the finite reset certificate](FINITE_RESET_DISPLACEMENT.md). At target w=0, the real component of the exact cut derivative is 8 J00 Im M_g. Thus Re c10=Im M'_0/2. In either fixed chart let W=X*−iΛ*, C0 and C1 denote the center and first auxiliary-g source coefficients after clearing the previously stated polynomial factors, and τ=1+gλ. The product star has Z0=W and Z'_0=−2iX*. It follows that the common-denominator numerator after differentiating τ^(-3) C_g Z_g^(-11/2) is (C1−3λ C0) W + 11i X* C0, with denominator W^(13/2). The code combines this polynomial with the conjugate numerator power, then bounds its imaginary part on both complete corner charts by rational Bernstein and outward square-root intervals. The extracted center coefficients are checked against the independently pinned full-cut polynomial.

Replay: `OPENBLAS_NUM_THREADS=1 python3 reset_c10_replay.py source.tsv cut_coefficients.tsv 8`. The center inputs are the existing hashed source and cut tables in this directory. The independent exact replay encloses Im M'_0 in [−484610306369,−26233163162] times 10^(-12), reproducing both corner bounds without a new grid geometry.
