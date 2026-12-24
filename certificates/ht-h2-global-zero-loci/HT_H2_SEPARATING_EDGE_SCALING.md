# Local scaling at the separating H2 joint edge

Fix a compact subset of epsilon>0 and -1<v<1 on the imaginary-detuning data and a smooth fixed cutoff near the joint edge point. Use X=(x,z,s=y-t) with x,z>=0, detuning u, and tau=|u|. The normalized leading stars are
```
U = L_U(X) + O(tau |X|+|X|²),
L_U(X)=t b_0(a_0 x+z),
V = L_V(X)+d u+O((tau+|X|)²),
d=(1+v) epsilon/[1+epsilon(1-v)] >0.
```
Here L_V is the two-real-component linear star at u=0, with Re L_V=c_0(z-x), c_0=(1+v)²/[1+(1+v)²], and its imaginary s derivative is A+E. The offset d follows by differentiating V=(a-T)(y-y_*) on x=z=0, with the exact moving zero. The error estimates include smooth scaled derivative bounds on compact charts. They follow from the polynomial star formulas and smooth parameter factors.

Every full numerator row has i+k+p+q>=6, so after X=tau Y the normalized numerator tau^(-6) N has uniformly bounded smooth jets on compact scaled domains. Also i+k+p>=5 in all rows supplies at least five powers of horizontal distance x+z at the U axis: ax,z and U each have a horizontal zero factor in this neighborhood. Thus that axis uses ordinary absolute angular integrability, with real normal U comparable to horizontal distance. The leading normalized numerator N_6(Y) is independent of the sign of detuning and the longitudinal s variable: the only contributing rows have i+k+p+q=6, and all 48 have q=0, while L_U and all the unvanishing width values at the edge are independent of s. The same degree counts apply in the outer scaled annuli below.

## Uniform fixed-slit local bound

Specify tame transported slits on the single-star normal charts with uniform scaled smooth test data. No physical contour is implied by this prescription. For each nonzero sufficiently small u, one may start by multiplying by |UV|^lambda in its ordinary convergence region and continue to lambda=0 locally. On the U axis the order-five bound is integrable near zero of lambda. At V use its exact complex normal variable. The homogeneous normal Taylor procedure gives possible poles at half-integers 7/2-k, none at lambda=0. The stars are separated at u nonzero, so there is no joint radial pole at fixed u and no scale-generated log from multiplying by tau^(2lambda) in a scaled chart.

In the bounded inner domain |Y|<=C for fixed large C, the zeros of the limiting affine V have horizontal distance bounded below: Re L_V+d sign(u)=0 requires |Y_x-Y_z|=d/c_0. At a meeting with an inward face, one horizontal coordinate is bounded below and the other can be used as a tangential half-line coordinate. For u>0 solve the complex V normal condition in (Y_x,Y_s), leaving Y_z>=0; for u<0 exchange Y_x and Y_z. The real normal derivatives are uniformly invertible. Thus full complex normal disks can be taken inside the first coordinate's positive domain, with the other inward coordinate a tangential half-interval. These exact charts persist for small tau on compact Y domains by the inverse function theorem. Around the U axis V is bounded away from zero in the scaled variables. The standard continued normal distributions are continuous on uniformly bounded smooth tests in these charts and yield a uniform bound for the normalized inner integral. The prefactor in original units is tau^(6-11+3)=tau^-2.

For outer dyadic annuli with radius r>=C tau, scale X=r Y in a fixed radial shell. The rescaled V star is a perturbation of L_V with the offset bounded by d/C, and for large enough C its zero lies in a uniform interior angular chart away from both the U axis and the two inward horizontal faces. On the U-axis charts the other star is uniformly nonzero and the literal horizontal order five again gives an ordinary bound. Smooth dyadic cutoffs have uniformly bounded scaled derivatives. The same measure and numerator orders bound each annular pairing by O(r^-2) at lambda=0. Summing a geometric series gives
```
|local continued pairing| <= C_test |u|^-2
```
uniformly on compact parameter sets, for the specified uniformly tame transported normal-chart prescriptions. The statement is local and conditional on that branch choice; it is not an ordinary unregularized integral.

## Leading scaling coefficient and vertical-slit cancellation

If the chosen scaled slits converge to compatible locally product slits in the affine limit, the normalized pairing tau² times the original one converges to the model pairing of
```
N_6(Y) L_U(Y)^(-11/2)
       (L_V(Y)+d sign(u))^(-11/2)
```
over Y_x,Y_z>=0 and Y_s real, multiplied by the test value at the joint. On compact Y sets the exact normal charts and the smooth density coefficients converge, so does their continued pairing. Outside |Y|<=M the rescaled annular bounds give a uniform O(M^-2) tail. No subleading asymptotic is inferred from this convergence.

For the vertical slit in the limiting affine V normal plane the model pairing is zero. Fix the horizontal variables and let h=Y_s. The numerator and the first star are independent of h. Write W=L_V(Y)+d sign(u)=X_normal+i(C h+D(Y_x,Y_z)), C=A+E>0. The derivative in h is tangent to the vertical slit; its primitive W^(-9/2)/[i C(-9/2)] gives W^(-11/2) also as a distribution. To see this across the normal origin, use the homogeneous continuations; the difference would be a point-supported distribution of the same noninteger degree, and none exists. There is no slit jump in a tangent derivative. The primitive decays at both infinite h ends. This identity can be pushed forward first with compact horizontal support and smooth h cutoffs tending to one. Near the scaled V origin the horizontal domain is a tangential half-line, as above, so no h boundary appears there. Near the U axis the horizontal factor is ordinarily integrable and can be separated from V's normal zero. At large |h| on compact horizontal support the cutoff-derivative term tends to zero by ordinary decay. Finally remove the horizontal cutoff using the O(M^-2) annular tail estimate. Thus for compatible scaled vertical slits the possible |u|^-2 term vanishes and the local contribution is o(|u|^-2). This does not state the first nonzero lower-order term, horizontal-slit behavior, or any equivalence with an analytic continuation of the physical Gaussian contour.
