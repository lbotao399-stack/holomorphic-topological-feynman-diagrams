# Asymptotically optimal scalar cutoff design for equal log-noise

Assume three independent equal-variance errors in the log scalar cap ratio, or choose determinant maximization of the linearized log readout as a design criterion. For a three-parameter square Jacobian the information determinant is proportional to the square of its determinant. The limiting physical factors are independent of the sample cap choices, so use the universal determinant (1,d(z),m(z)) from the exact Chebyshev design note. Impose a prespecified allowed cap-fraction window [a,b]⊂(c1/c2,1), e.g. from signal floor or separation margins.

The unique maximizing ordered triplet uses z1=a, z3=b and the unique intermediate solution z* of
    (dm/dd)(z*)=(m(b)-m(a))/(d(b)-d(a)).
Indeed d is strictly increasing and v(d)=m(z(d)) strictly concave. The positive oriented triangle area (twice Euclidean area) is
    Δ=(d3-d1)(v2-v1)−(d2-d1)(v3-v1).
Its d1 derivative is (v3-v2)−(d3-d2)v'(d1)<0, and its d3 derivative is (v2-v1)−(d2-d1)v'(d3)>0; these are strict secant inequalities. Thus the outer values are at the allowed extremes. As a function of d2 the derivative is (d3-d1)v'(d2)−(v3-v1), strictly decreasing with opposite endpoint signs, proving uniqueness and the global optimum. This is asymptotic D-optimality under the stated log-error model, not a physical finite-s uniform claim or an optimum for absolute mass noise.

For [a,b]=[.6,.8] used in the original triplet, the secant target is exactly 2084/100375. The exact optimizer lies between .71894952244 and .71894952246. The convenient rational .71895 gives a determinant improvement factor between 1.0365 and 1.0366 over .7. If the upper floor is removed while assuming constant log noise, d(z3) diverges as z3→1 while m(z3)→1, so Δ diverges at fixed first and second levels: there is no unconstrained finite optimum. With homoscedastic absolute mass noise instead, the determinant includes the product of the three retained fractions and tends to zero as z3→1 (power at least 3/2); that different optimization is not asserted solved here.

Exact rational bracket and comparison (standalone independently replayed):

Run `python 67-check-optimal-log-noise-design.py` for the exact arithmetic check.
