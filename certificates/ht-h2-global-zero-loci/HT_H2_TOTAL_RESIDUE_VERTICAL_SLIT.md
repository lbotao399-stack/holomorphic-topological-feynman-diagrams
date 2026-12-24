# Symmetric joint residue and vertical-slit cancellation

Fix A,E>0 and the actual projected numerator on the imaginary-detuning split cube. The regulated pairing uses |UV|^lambda and transported half powers. We discuss the physical constant test but do not identify a physical contour or a physically selected slit.

## Exact signed residue jet

In local edge-centered coordinates X=(x,z,y-t)=r omega, write N=r^6(N_6+rN_7+r²N_8+...), U=r(U_1+rU_2), V=r(V_1+rV_2). Put u=U_2/U_1, v=V_2/V_1 away from the angular zeros. In the symmetric regulator the radial measure is r^(2lambda-3) times a smooth family after angular continuation. Its residue at lambda=0 is one half of the angular pairing of

    (U_1^(-11/2) V_1^(-11/2)) *
    [N_8 - (11/2)(u+v) N_7
     + ((143/8)(u²+v²)+(121/4)uv) N_6].

The powers are individually transported. To justify the angular evaluation, first use the absolutely convergent regulator family; the factors involving u and v come from expanding
(1+r u)^(-11/2+lambda/2)(1+r conjugate(u))^(lambda/2)
and its V analogue. For a compatible exact normal chart the resulting angular continuation is regular at zero. Terms containing conjugate ratios from this expansion have coefficients divisible by lambda. Their angular distributions are also regular at zero: their homogeneous normal degrees differ from -11/2 by integers, and the possible poles after angular Taylor subtraction are half-integers. Thus those terms contribute nothing to the residue angular coefficient at lambda=0. The surviving terms at lambda=0 are precisely the homogeneous extensions of the individual half-integer powers displayed above, not a fresh branch evaluation. Exact unnormalized numerator jets use only the 48, 455 and 1482 literal rows of initial edge degrees six, seven and eight. The other split-cube strata are regular at lambda=0. The two joint residues are equal for matched complement reflection and an even constant test, so the total signed residue is the first-chart angular coefficient, not its half. Reflection by itself does not make that coefficient zero.

## A compatible vertical-slit prescription with zero residue

On the inward projective patch outside the two U-axis poles use rho=x+z, q=x/rho and h=(y-t)/rho. Then the Jacobian is rho² drho dq dh with 0<=q<=1 and h real. In these coordinates

    U_1=t b(aq+1-q),
    V_1=[A²/(1+A²)](1-2q)+i[(A+E)h+d(q)],

where d(q) is a real affine function. U_1 is nowhere zero on the closed q interval. U_2 and V_2 have degree at most one in h. In each literal row at least i+k+p>=5 degrees come from horizontal factors: ax and z are horizontal, and each term of U contains at least one horizontal coordinate. It follows that the degree of N_m in h is at most m-5. This also follows directly from the row expansion; for m=6 the 48 leading rows all have q-exponent zero in the row convention and N_6 is independent of h. (That exponent is unrelated to the projective coordinate q.)

Expand the exact residue jet term by term, and use the affine relation between h and V_1. It is a finite sum of terms

    c(q) V_1^gamma,

with smooth complex coefficients c on the q interval (including the U_1 power), and half-integer exponents gamma<=-5/2. Indeed N_8 has h-degree at most three; multiplying N_7 by one of u,v, or multiplying N_6 by two such factors, gives at most three powers of h before division by any additional V_1. These degree bounds also make the ordinary tails in h integrable. The projective-to-Euclidean radial change is a positive angular change away from the two poles; the radial residue agrees on compact overlapping angular patches. At the poles the Euclidean integrand is absolutely integrable by its order-five support. The tails of the projective expression converge, so angular exhaustion gives the same residue.

Choose the slit for V_1 along a vertical half-line in its complex normal plane and keep the associated branch under transport. The h derivative is tangent to that slit. Off the origin,

    d/dh [V_1^(gamma+1)/(i(A+E)(gamma+1))] = V_1^gamma

in distributions across the slit as well, since the normal component of this derivative on the slit is zero. The identity extends through the origin: both homogeneous normal extensions have the required degree gamma, which is noninteger, so their difference cannot be a point-supported homogeneous distribution. Thus the displayed primitive holds for the continued normal distribution. Multiplying by c(q) commutes with the h derivative. Its primitive tends to zero at both infinite h ends, uniformly in q away from no poles at all for large |h| (the decay exponent is at most -3/2). Therefore its integral over h, including the continued singularity at the interior ray, is zero. A compact h cutoff and integration by parts give the same statement distributionally. One may localize in q near the interior ray and treat the two q endpoints by the ordinary half-strip integral. The first-chart angular coefficient vanishes, and the matched reflected constant-test total residue is zero for this prescription.

The vertical slit can be transported within the local normal chart; the real part of V/r has the fixed sign of z-x off the joint ray, so no crossing of this vertical slit is forced by small radial transport at fixed projective direction. This is a selected local branch convention at each joint, with matching reflected prescription. A different slit crossing the h-lines adds an off-zero branch jump and need not share this cancellation. No equivalence with a physical contour, a fresh principal reset, or arbitrary global slit data is asserted.
