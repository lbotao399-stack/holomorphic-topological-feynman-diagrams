# Strict upper witness at t=3261/4000

Fix the physical ratio b=6/5 and phase interval [-7.15,-6.90].
Use the exact narrow-box proof at public commit
2b123aae3b8222da25f0b8df1320835f7e4f2446 for the four uniform
derivative signs (two stationary faces, curvature, pin derivative)
and the negative value at t=163/200=.8150, xi=-7.
Restrict the old time slab [.8150,.8153] to [.8150,.81525];
each derivative certificate and the earlier sample therefore persists.

The only new predicate is positivity of F at t=3261/4000=.81525
on the whole phase interval. The exact directed lower for this face
exceeds 3090132/10^12 after the old absolute approximation error.
The polynomial/error domain in the new checker is unchanged; the
Bernstein transform evaluates only this new one-parameter face.
Replay from this directory with Python 3 and NumPy/SymPy:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u face.py

By positive curvature and opposite boundary derivative signs, for each
time in the restricted slab there is one interior stationary minimum
m(t). It is analytic by the implicit function theorem and strictly
increasing since m'(t)=partial_t F at that minimizer, and the certified
positive partial_k F has dk/dt=1/(1+t)^2>0. Its value is negative
at the earlier endpoint (at most the negative sample), and positive
at the later endpoint (positive across the whole phase interval).
Thus a transverse actual negative-phase fold lies strictly between
the two endpoints. The earliest finite real discriminant time is
at most that event, hence strictly below .81525. The sign-only proof
does not locate the earliest event or classify other folds.

The independently published full-ratio lower theorem at
e4bc4d71a5901e27efa2b4a53bb0fdc293abf2bf gives the lower bound
21/50<T_*; combined with the new witness, 21/50<T_*<3261/4000.
