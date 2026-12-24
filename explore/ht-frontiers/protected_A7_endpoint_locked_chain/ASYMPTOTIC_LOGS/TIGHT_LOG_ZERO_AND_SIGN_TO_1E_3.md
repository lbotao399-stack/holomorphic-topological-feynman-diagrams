# Current certified zero and radial logarithm differential

For the fixed protected A7 source and v=1/raw width, write the normalized ray F(v)=width^(5/2) A7(width)=A(v)+B(v)log(1/v) near positive v=0. The direct contour uses the original compact y variables and y=r s on the unit simplex. The meromorphic radial differential is -720·10^28 r^5 N(v,rs) a(v,rs)^(-3/2) d(v,rs)^(-7) dr, with angular measure ∏√s_j ds. Its residue at the unique local radial d zero, averaged over the angles, is B(v). The wedge/Jacobian and square-root weights give exactly r^5, so no branch of r is added; a powers are analytically continued from a_*>0 through the explicit shear disk. Residue orientation is counterclockwise, and subtraction of the primitive res·log(b0 v) at the physical endpoint gives +res·log(1/v).

The latest exact contour uses |v|≤1/230 and |r+v|=1/400. Determinant coefficient bounds enforce Rouché and the a-branch guard for all simplex angles; angular beta moments yield |B|<1.67e8. With pure-Fraction L2,…,L9, Cauchy bounds on value and derivative and convexity of the exact upper envelope prove that B has one simple positive zero in (.000298,.000299) and no other positive zero through .000650. Its normalized coefficient B/(π²v²) is <−500 on [.000299,.000650]. This is not a zero of F or physical A7, a singularity, or a conclusion for another source. The subsequent degree-eleven replay extends strict negativity to \(v=0.001\).


## Exact extension through 0.001

The common radial linear coefficients are all equal to \(b_0\). Combining their powers first and clearing the factorial and dyadic denominators once per homogeneous block gives an integer angular replay, independently reproducing degree nine and verifying the further exact unit brackets:
- \(-L_9/\pi^2\) lies between 185796594716231729115 and 185796594716231729116.
- \(L_{10}/\pi^2\) lies between 3688749278039360434066 and 3688749278039360434067.
- \(-L_{11}/\pi^2\) lies between 40560903741815227917411 and 40560903741815227917412.

Directed subdivision and the same radial Cauchy envelope give \(B(v)/(\pi^2v^2)<-400000\) on \([0.000650,0.001]\). Thus there is exactly one positive zero through 0.001. No second sign change and no claim about zeros of the full amplitude are supplied. The separate [real continuation](REAL_CONTINUATION_OF_LOG_COEFFICIENT.md) has a much larger scope in \(v\) but does not establish further signs.

Run `python check-log-coefficients-through-11.py AFFINE MANIFEST < STREAM` for orders nine through eleven, together with the [degree-eight replay](check-eight-log-coefficients.py) for lower orders. Then run `python check-log-zero-tight.py AFFINE MANIFEST < STREAM` and `python check-log-negative-to-1e-3.py AFFINE MANIFEST < STREAM`. All checks were independently replayed with the separately held source, not included in this repository.
