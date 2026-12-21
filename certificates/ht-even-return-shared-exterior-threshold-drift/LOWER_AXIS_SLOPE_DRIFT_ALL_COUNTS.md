# The normalized lower-axis gauge slope increases at all counts

In the same shared exterior box, let S_r denote the one-sided derivative
of ξ/r with respect to g at the second positive-source entry. It is
strictly increasing for all positive integer counts, with

    4e-7 < r(r+1) (S_(r+1) - S_r) < 1.6e-4.

These constants control this particular slope, not the adjacent drift
of the axis gauge or a slope on a clipped zero segment.

For real continuation t=1/r≤1/4, substitute h=y in every polynomial
before Bernstein conversion. In particular the coefficients of coincident
diagonal monomials add as exact shared affine forms before any enclosure.
Write N=F_h, L=F_u/t, M=F_uu/t², K=L/N along the curve, and c=1+2tyK.
The endpoint signs and N>0, K>0 give a simple diagonal root of
B(t,y)=F(t,y,y) with B_y=Nc>0. Its derivative y'=-F_t/(Nc).
Along this axis, with all partials of L,N taken before substitution,

    dK/dt = [L_t+y'(L_h+2ty M)
                 -K(N_t+y'(F_hh+2ty L_h))]/N,
    S_t = 2y y' + 2y³K + 6t y²y'K + 2t y³ dK/dt.

Exact control intervals give −1.6e−4<S_t<−4e−7 on each of the cells
covering [0,1/4]. Where needed, the endpoint signs are used to refine
the lower root tube before the derivative proof. The original tubes
on adjacent cells overlap and B_y>0 throughout their union at the
common t endpoint, so their unique roots agree. Integrating S_t on
[1/(r+1),1/r] proves the adjacent inequalities for r≥4. That strategy
does not subtract independently integrated slope enclosures at nearby
counts, and it uses one fixed shared coefficient vector.

For the three early discrete comparisons, the exact margins are broad
enough even without a cross-count interval dependency model. Factor the
dominant shared axis displacement before adding the much smaller
curvature correction: with H_r the physical y entry and
J_r=2 H_r³K_r/r, the difference is
(H_(r+1)−H_r)(H_(r+1)+H_r)+J_(r+1)−J_r. The checker bounds this
expression using diagonal bisections and verifies the same scaled
inequalities. It does not form a tight difference between independently
enclosed complete slopes.

Replay: python lower_axis_slope_all_counts.py axis_exterior_portable.json.
No new quadrature or original-width calculations.
