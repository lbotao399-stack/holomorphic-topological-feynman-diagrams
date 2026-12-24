# Ear-center exact extension and joint scaled plane

Keep the original eighth-vertex ear charge lambda7=1 and total charge zero. Let lambda*=(-1/2,0,0,-1/2,0,0,0,1). If p=r07/(r07+r73) and u=p-1/2, the uniform ear transfer replaces lambda by the seven-vertex source q_lambda(p)=(lambda_ret+(1-p)e0+p e3). Set H=e3-e0 on the retained vertices. At lambda* the reduced source is u H, not a nonzero constant base.

Define the affine involution J(lambda)_7=1 and J(lambda)_ret=-lambda_ret-e0-e3. Then q_(J lambda)(p)=-q_lambda(1-p) exactly. Each W4/W5 signed primitive is homogeneous of degree five in its retained source (the separate original lambda7=1 ear factor is fixed). Consequently the uniformly averaged physical amplitude satisfies K(J lambda)=-K(lambda) for every balanced source in this family. It follows that EVERY line through lambda* is odd, not merely the lines parallel to the observed two-dimensional reflection-odd plane. This is an ear-integration symmetry, not a new graph automorphism. Exhaustive label-preserving incidence enumeration finds only identity and the known reflection R=(1 5)(2 4); R fixes the ear and commutes with J. Thus K(R J lambda)=K(lambda).

For the established midpoint M=(-3,1,-1,1,-1,1,1,1), J M=(2,-1,1,-2,1,-1,-1,1). If A ranges over the existing odd directions U,V, the complete physical polynomial on the translated plane J M+A equals that on M+A, with all coefficients and topology exactly inherited without additional modes. Also the entire balanced hyperplane lambda6=0 at lambda7=1 has K identically zero: the two W5 side shifts coincide and each W4 primitive is divisible by its canonical root source, which is the original lambda6. This factor result does not assume that the background is reflection symmetric.

## Two scaled deviations and exact ear moments

Let E=M-lambda*, viewed in retained coordinates (its ear coordinate is zero), and let A be a fixed reflection-odd direction. Parameterize the new two-dimensional plane as lambda(c,s)=lambda*+c E+s A. The retained source is c E+s A+u H, where u is uniformly integrated on [-1/2,1/2]. The signed degree-five primitive F before ear averaging is homogeneous in the retained source. It includes both W4 and W5 with the established common physical ear/primitive normalization. The root-source/side-difference argument implies F is divisible by q6; on this plane q6=c. R fixes E,H and flips A, so F is odd in s; the local ear spread u is unaffected by R. J flips c,s,u together, and uniform averaging discards odd u. These conditions leave only three monomials:
`(deg_c,deg_s,deg_u)=(4,1,0),(2,3,0),(2,1,2)`.
This is before averaging; there is no fourth-ear-moment term and no linear source term at the ear center.

Let T denote the symmetric five-linear polarization of F. The uniform moments needed are E[u^0]=1 and E[u^2]=1/12. Exact multinomial expansion therefore yields
`K(lambda(c,s)) = c^2 s * [ c^2 P0(A) + P1(A) + s^2 P3(A) ]`,
where
`P0(A)=5*T(E,E,E,E,A)`,
`P1(A)=(5/2)*T(E,E,A,H,H)`,
`P3(A)=10*T(E,E,A,A,A)`.
Here P0,P1 are linear forms in the odd direction A, and P3 is cubic. They are defined by exact primitive polarization, not assumed numerically nonzero. At fixed c,s the ear correction is exactly one twenty-fourth of the second p derivative at the midpoint, since the p-polynomial's even part has only powers 0 and 2. Equivalently it is [F(0)-2 F(1/2)+F(1)]/6. This separates the data needed without introducing extra physical modes unnecessarily.

## Determined and undetermined information

The measured c=1 plane gives P3 and P0+P1, so it also fixes c=-1 by exact evenness in c. It cannot separate P0 from P1 merely by probing more slopes within that same plane. A formal independence witness satisfying precisely the structural constraints is as follows. In retained balanced source variables use the even functionals q6=c and h(q)=q3-(3/2)q6 (so h(cE+sA+uH)=u), and any odd linear functional ell. The two admissible degree-five polynomials q6^4*ell and 12*q6^2*ell*h^2 average to c^4*s*ell(A) and c^2*s*ell(A). Their difference vanishes on the entire measured c=1 plane (and c=-1), while remaining nonzero at generic c. This does not assert the specific physical primitive has that difference; it proves the listed constraints cannot identify the split. One independently verified midpoint-linear coefficient per desired direction gives P0; the old physical average then gives P1. For the general two-dimensional odd projection two independent midpoint/ear-correction linear directions suffice; no new cubic modes are needed on this scaled family.

A nontrivial new physical source line through the ear center is lambda(s)=lambda*+s(E+D). Its exact functional form is `s^3 P1(D)+s^5 [P0(D)+P3(D)]` (no linear term); at s=1 it reproduces the already verified nonzero original physical amplitude. Its cubic and quintic separately remain undetermined by the published c=1 plane. The exact old plane and its J-reflected partner do not have this identifiability gap.

## Published reduced-projector replay paths

On the public research branch research/ht-kernel-frontiers-20261220, the portable W5 receipt/evaluator files are under `explore/circuit-general/subdivided-bipartite/`: `hepp_w5_source_cubic_receipt_replay.py`, `hepp_w5_source_cubic_18mode_assembler.py`, `hepp_w5_source_cubic_verified_second_hermite.py`, `hepp_w5_full_mode_certificate.py`, `hepp_w5_independent_mode_partial_fraction.py`, `hepp_wheel_exact_harmonic_quadrature.py`, and `hepp_w5_final_actual_replay.py`. These exact paths were checked against the branch. The lower-level `gutil.py` and `halfq.py` are in `explore/circuit-general/cores/`; place that directory on PYTHONPATH when replaying the neighboring compact physical receipts. The same analysis directory includes the original source/boundary conventions in `hepp_w5_global_boundary.md`. No newly generated physical data were needed for the joint-scale identities.
