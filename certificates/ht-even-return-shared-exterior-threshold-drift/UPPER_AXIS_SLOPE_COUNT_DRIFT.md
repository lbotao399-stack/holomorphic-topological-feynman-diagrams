# Upper first-axis normalized gauge slope decreases at large count

Use the same shared exterior coefficient box as the all-count lower-axis
slope drift. Let S_r^+ be the one-sided derivative of ξ/r with respect
to the physical gauge g from the positive upper branch, evaluated at
its own first axis entry (not at a fixed gauge). Then for r≥512,

    5/[r(r+1)] < S_r^+ - S_(r+1)^+ < 333/[r(r+1)].

It decreases toward z_hi² from above, the opposite direction to the
lower slope at the second axis. These assertions concern the normalized
slope; the raw slope is r times as large. They do not compare root
locations or branch crossings.

Use t=1/r, y=1/g, h=y+ξ/r and the same centered polynomial F.
Set N=F_h, L=F_u/t, M=F_uu/t², K=L/N with u=y² as before.
On the upper diagonal F(t,y,y)=0, both N<0 and K>0, so
B_y=N(1+2tyK)<0. The signs of F at the diagonal tube ends are
positive and negative respectively; the tube includes the limiting
upper root at t=0 and thus is the first-entry branch by continuation.
A standard exact Bernstein bisection isolates a common tube for
0≤t≤1/512. As in the lower proof y'=-F_t/[N(1+2tyK)] and
S=y²+2t y³K. The derivative is computed using

    K' = [L_t + y'(L_h+2tyM) - K(N_t+y'(F_hh+2tyL_h))]/N,
    S' = 2y y' + 2y³K + 6t y² y'K + 2t y³K'.

In each term h=y before affine Bernstein interval enclosure.
For the negative denominator, inversion is implemented as
inv(N)=-inv(-N). The exact interval returns 5<S'<333 throughout
the cell. Integrating from t=0 gives approach from above; integrating
between consecutive reciprocals yields the discrete bound. The last
cell used here reaches y>3.6; it does not reuse upper-response
estimates restricted to y≤2.

Portable replay for BOTH upper and lower: collect the named checker,
finite_gauge_portable.py, axis_exterior_portable.py and
axis_exterior_portable.json into one directory. Run
python upper_axis_slope_drift.py axis_exterior_portable.json or
python lower_axis_slope_all_counts.py axis_exterior_portable.json.
Python standard library only; the input projection is pinned by
SHA in both checkers. No source grids, external paths or phase runs.
