# Adaptive radial continuation of the fixed-source log coefficient

Write the radial root as \(r=-cv\) and follow the same residue branch as in [the compact real continuation](REAL_CONTINUATION_OF_LOG_COEFFICIENT.md). The all-angle affine determinant checks are exact. At both end faces of each c-tube, the signs of \(d/v\) are opposite. The radial derivative is strictly positive throughout, and the sheared determinant \(a-251d\) has a positive uniform margin.

| real \(v\) interval | \(c\) tube | inner \(d/(vb_0)\) lower | outer \(-d/(vb_0)\) lower | \(\partial_r d/b_0\) lower | \((a-251d)/a_*\) lower |
| --- | --- | ---: | ---: | ---: | ---: |
| \([3/4,4/3]\) | \([1/8,3/5]\) | \(3/8\) | 0.038 | 0.38 | 0.23 |
| \([5/4,7/4]\) | \([1/10,9/20]\) | \(3/8\) | 0.008 | 0.61 | 0.33 |

The overlap root belongs to the intersection of the two tubes: use the previously verified inner face and the newer outer face. The compact complex implicit-function argument therefore continues the angular-averaged logarithmic residue through \(v=7/4\), connected to the original germ near zero. This is real-path analytic continuation, not a complex disk of that radius.

At all four angular vertices the determinant root is linear in the radial coordinate with a positive linear coefficient. The other determinant evaluated there has a positive perfect-square numerator. On the equal-four and equal-three named angular rays the exact radial resultant is likewise a positive constant times the square of a polynomial with positive coefficients, so no determinant coincidence there at positive real v. These specific rays do not cover all angles. The older wide-tube guard fails at an exact point away from the pole; this is not evidence of a singularity of B.

Run `python check-log-adaptive-real-to-4-3.py AFFINE` and `python check-log-adaptive-real-to-7-4.py AFFINE`. The affine-only proofs were independently replayed. No additional sign range for B or continuation for the full amplitude is claimed.
