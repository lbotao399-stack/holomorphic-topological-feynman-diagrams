# Generic non-elementarity of the combined vertical contact differential

This concerns the local signed one-form obtained after performing the longitudinal vertical-slit contour integral, not a definite value or a physical Gaussian contour. Let A,E>0 and exclude A=1. Use the already proved squarefree quartics D_e=P Q_e for both side signs e. In each channel the exact signed contact differential, after removing a common nonzero algebraic branch factor and the explicit contour scalar, is
```
H_{e,j}(t)/(P^7 Q_e^6) dt/y,       y²=D_e(t),
j=rational or master.
```
The finite signed rows, radial Taylor operations and angular channel recurrence are rational in a=iA and b=-i(A+E)/(1+iA) and in T=-iE. The contour polynomial substitution has only rational coefficients in these parameters and sqrt(2); all radicals from U_1 and W_e are represented by y and the same common nonzero sheet factor in the two channels. Therefore the numerator polynomials H_{e,j} are rational in A,E over Q(i,sqrt(2)). The same literal degree bounds ensure no extra t pole at zero or infinity, and at the four simple branch points the local Laurent powers in y are even, hence no residues. This reasoning applies to both channels before combining with the master.

Use the rational exact-reduction ansatz with Z=P^7 Q_e^6, degree at most 25 for X, and the normalized infinity coefficient alpha=(D_e)_3/(2(D_e)_4):
```
H_{e,j}=D_e X' + [(1/2)D_e' -7 P'Q_e-6P Q_e']X
            + [c_{0,e,j}+c_{2,e,j}(t²+alpha t)]Z.
```
For every smooth quartic under consideration the system is consistent by finite-pole reduction and the second-kind no-residue condition at infinity. The output coefficients are unique: an exact reduced second-kind polynomial of degree at most two would require a primitive R(t)y without finite poles, hence R polynomial, and the derivative operator on a nonzero polynomial has degree at least three. An exact anti-invariant primitive up to an additive constant gives unique X as well. Consequently c_0 and c_2 are rational functions of the parameters where a selected nonzero matrix minor is used; neighboring minor calculations agree by uniqueness. We may choose for each side one minor nonzero at the verified point (2,1), and clear its denominator and any further rational factors.

The combined normalized de Rham vector on the specified master germ is
```
(c0_rational,c2_rational) + M(E) (c0_master,c2_master),
M(E)=integral_0^1 (1+i u²/E)^(-1/2) du.
```
This scalar M is holomorphic in a sufficiently small complex neighborhood of any compact positive-E interval, with its square root fixed at u=0, and it is real analytic on positive E. At E=1 it is the compatible nonzero algebraic multiple of asinh(1/sqrt(-i)); Hermite–Lindemann implies that M(1) is transcendental by exponentiating its nonzero algebraic logarithm argument. The exact A=2,E=1 reduction has nonzero algebraic master coordinate c0 for each side, so the combined c0 is nonzero there. This argument uses only the separation of an algebraic coefficient from an algebraic multiple of this master at the one anchor; it does not concern any definite elliptic integral.

For each side, after the preceding clearing of denominators the combined c0 numerator is a function of the form P_e(A,E)+M(E)Q_e(A,E) with algebraic-coefficient polynomials. It is real analytic on the entire connected positive quadrant, including A=1 as an analytic numerator (not as a smooth-curve de Rham formula there), and is nonzero at the anchor. Its zero set has empty interior. Any selected denominator that is nonzero at the anchor is a polynomial with empty-interior zero set as well. Thus away from A=1 and those proper analytic subsets, both sides simultaneously have a nonzero combined de Rham class on an open dense set. In particular this argument gives genericity in both A<1 and A>1 components; applying the identity theorem only on the component containing the anchor would not have sufficed for A<1. The argument does not identify the exact exceptional zero set or assert nonzero for every parameter.

For a second-kind algebraic differential over complex constants, a nonzero de Rham class rules out an elementary primitive: trace back any finite algebraic extension in Liouville form, and use vanishing residues to remove its logarithmic terms by rational independence of their constant coefficients and compactness of the curve. Multiplication by the prescribed common nonzero algebraic branch factor or change of sheet sign cannot change non-exactness. This concludes generic non-elementarity of the actual combined local differential on the two marked curves, not nonvanishing, non-elementarity, irrationality, or transcendence of their summed definite contact value. No new computation was run.
