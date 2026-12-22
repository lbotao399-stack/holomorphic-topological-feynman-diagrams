# Angular Jacobian and radial-coordinate covariance at the H2 edge

This supplement is local to the imaginary-detuning joint edge with transported branches. Set A=1+v, E=epsilon(1-v²), a=iA, b=-i(A+E)/(1+iA), and t=E/(A+E). Let X=(x,z,s=y-t)=r omega, where omega has unit Euclidean norm, and let Z=V/r. On the angular chart at the interior V zero, introduce the exact normal variable Z. If the test is localized smoothly within the chart, write the pushed-forward local density as r^-3 Z^(-11/2) B(r,Z) dr dReZ dImZ, including the absolute Jacobian in B.

## Exact normal Jacobian

Let j(r,omega) denote the absolute Jacobian of omega -> (Re Z, Im Z) for spherical area. For any local ambient extension of those two functions,

    j(r,omega)=|omega . (grad Re Z × grad Im Z)|.

Normal components of the gradients do not affect the scalar triple product. At r=0 the two ambient rows are c_0(-1,1,0) and (d_x,d_z,A+E), with c_0=A²/(1+A²) and d_x+d_z=-A. The real row follows from Re V=[A(A+E)/(1+A²)](1-y)(z-x) and 1-y=1-t-r omega_s, so the coefficient at r=0 includes 1-t=A/(A+E); the imaginary row sum follows by restricting V to x=z. Their kernel gives the ray proportional to (1,1,A/(A+E)), and the cross product is parallel to that ray. Therefore on the ray

    j(0,omega)=c_0 sqrt(2(A+E)²+A²).

In particular at A=1,E=1/2 the value is sqrt(22)/4.

For the radial residue in the exact normal chart, use j evaluated at the pulled-back angular point omega(r,Z), not only at r=0 or Z=0. Write its radial expansion as j_0+r j_1+r² j_2+O(r³), and write the remaining smooth density as K_0+r K_1+r² K_2+O(r³). Then the coefficient entering the residue is

    B_2=K_2/j_0-K_1 j_1/j_0²+K_0(j_1²/j_0³-j_2/j_0²).

A test with no constant and linear radial terms has K_0=K_1=0, so only j_0 enters. All expansions in this formula are at fixed exact normal coordinate Z.

## Positive change of radial coordinate

Choose another local radial coordinate rho=r D(r,Z), where D is smooth and strictly positive, keeping the same underlying density, test, support and transported branch. The corresponding exact normal coordinate is W=V/rho=Z/D. For sufficiently small chart the change is locally invertible; its pullback is used in the following comparison. In the original chart, let T_lambda be the normal distribution obtained by continuing |Z|^lambda Z^(-11/2). For the r prescription the regulator factor is r^sigma |Z|^lambda. For the rho prescription it is exactly

    rho^sigma |W|^lambda = r^sigma |Z|^lambda D^(sigma-lambda).

This equality initially holds in the absolutely convergent region and then for the continued integrals. The positive D causes no change in the slit or branch; the displayed equality concerns regulators multiplying the same underlying density, so a new Jacobian is not to be inserted in the pulled-back formula.

Let H_r(0,0) denote the independent-regulator finite part, and R_r(lambda) the residue in sigma. Define L=<T_0,[r²](B log D)>. At lambda=0, expand D^sigma=1+sigma log D+O(sigma²). Only the simple radial pole can contribute a finite change, giving H_rho(0,0)=H_r(0,0)+L. To compute the rho residue, evaluate the multiplier at sigma=0: R_rho(lambda)=<T_lambda,[r²](B D^(-lambda))>. Thus R_rho(0)=R_r(0) and R_rho'(0)=R_r'(0)-L.

For the diagonal |V| prescription the integral germ at sigma=0 in the pullback of the diagonal is the same, since rho^lambda |W|^lambda=r^lambda |Z|^lambda. Equivalently its finite value H(0,0)+R'(0) is invariant under the coordinate change. The two summands need not be invariant separately. For constant D=c the shift L is (log c)R_r(0). For a purely quadratic test L=<T_0,B_2 log D(0,Z)>. In general a D equal to one at r=0 can still have radial jets contributing to L.

The conclusion does not identify different contour prescriptions or permit branch resets; it compares two coordinates for exactly the same localized transported problem.
