# Curvature of the lower reciprocal-gauge response

Same normalized polynomial and all-count shared exterior box as
LOWER_RECIPROCAL_GAUGE_RESPONSE.md. Here t=1/r, y=1/g0, u=y^2.
Use the virtual lower h-root tube to prove statements only on
the actual branch 0<=y<y_r (and limits at y_r). Write N=F_h,
L=F_u/t, M=F_uu/t^2. The divisions produce polynomials because
the moment multiplying y^(2j) starts at t^j, j=1,2,3.
Put K=L/N on the root. Since h_u=-tK and N_u=t L_h at fixed h,

    K_u/t = (M - 2*K*L_h + K^2*F_hh)/N.

Every constituent is enclosed by exact rational Bernstein controls on
the inherited common tubes. For the integer counts 1,4,5,6 the script
takes t=1/r exactly and refines the old root interval using independent
signed endpoint bisections valid for all shared coefficients and y.
All other counts keep their inherited t-cell, including the t=0 limit.
Thus the proof is conditioned on the actual lower root and covers the
entire count range without dividing by a vanishing source.

An exact curvature sign for K_u is also the curvature sign in u of
xi(r,infinity)-xi(r,g0)-r*y. For the uncorrected physical xi at
fixed r, d²xi/dy²=-2*K-4*u*K_u. Using the previous response
bound K>0.85 and the same small positive physical u range gives
a separate concavity certificate, distinct from curvature in u.

Replay: python lower_reciprocal_gauge_curvature.py axis_exterior_portable.json.

The checked uniform bounds are -1<r*K_u<6274 for all counts and
4<r*K_u<6274 for every integer r>=2. Thus the corrected response is
strictly convex in u for counts r>=2, including the approach to the
second axis threshold; the checker does not determine this sign at r=1.
The raw physical xi remains strictly concave as a function of y at
every count: -2*K-4*u*K_u < -1.7+4/62500 <0, even at r=1.
