# Exact pin elasticity: strict monotonicity and sharp endpoint controls

Use the actual fixed pin law T with density (2/pi) sqrt(T)/(1+T)^2 on (0,infinity), A(p)=E[1−exp(−pT)], G(p)=pA'(p), and R=G/A for p>0. This A denotes the scalar pin deficit only, not the physical boundary amplitude.

## Strict monotonicity without quadrature

After x=pT, use the positive probability density proportional to (1−exp(−x)) sqrt(x)/(x+p)^2. Then R(p) is its expectation of the strictly decreasing f(x)=x/(exp(x)−1). The likelihood ratio of this density at p2>p1 is proportional to (x+p1)^2/(x+p2)^2, strictly increasing in x. Equivalently
`R'(p)=−2 Cov_p(f(X),1/(X+p))<0`,
because both variables are strictly decreasing and X has positive full support. This proves strict log-log concavity of A on (0,infinity) and gives rigorous interval propagation for each scalar pin argument. The limits are 1/2 and 0, not merely broad global bounds.

## Exact scalar closed forms

Set E(p)=exp(p) erfc(sqrt(p)). The exact Laplace transform and moment are
`1−A(p)=(1+2p)E(p)−2 sqrt(p/pi)`,
`G(p)=2(1+p) sqrt(p/pi)−p(3+2p)E(p)`.
For the transform, write the square-root pin variable integral with density (4/pi)r²/(1+r²)^2 and differentiate the elementary Gaussian-resolvent formula integral exp(−p r²)/(r²+a²) dr = pi exp(a²p) erfc(a sqrt(p))/(2a) in a. The resolvent formula follows directly by introducing one positive Laplace integral and performing the radial Gaussian integral. The G formula follows by differentiation in p. The separate endpoint inequalities below avoid catastrophic cancellation when evaluating closed forms.

## Sharp small-argument inequalities with a true signed remainder

Put s=sqrt(p), c=2/sqrt(pi). For every p>0 the following two-sided errors hold:
`0 <= A(p)−2c s+3p <= (8c/3) p^(3/2)`,
`0 <= G(p)−c s+3p <= 4c p^(3/2)`.
To see this, compare the exact density (2/pi)T^(-3/2)(T/(1+T))² with its heavy carrier (2/pi)T^(-3/2). The omitted factor is J(T)=1−(T/(1+T))², with 0<J(T)<=2/T. Its finite linear correction is (2/pi) integral T^(-1/2) J(T) dT=3 by the elementary beta integrals. Subtracting that linear part leaves for A the integral of [pT−1+exp(−pT)], and for G the integral of pT[1−exp(−pT)], each nonnegative. Substitute x=pT and J(T)<=2/T. The two elementary remaining integrals are (4/3)sqrt(pi) and 2sqrt(pi) respectively. This proves the displayed upper bounds; dominated convergence using T J(T)→2 also gives these as the sharp leading error coefficients. In particular R=1/2−(3 sqrt(pi)/8)sqrt(p)+O(p). The two-sided A/G inequalities give explicit ratio brackets whenever their denominator lower is positive (e.g. p<=1/16).

## Large-argument inequalities

Put L=1−A and use 1−2T <=(1+T)^(-2)<=1−2T+3T², which follows by elementary Taylor remainder or multiplication by (1+T)^2. Integrating gamma moments gives
`0 <= L−p^(-3/2)/sqrt(pi)+3p^(-5/2)/sqrt(pi) <=45 p^(-7/2)/(4sqrt(pi))`,
`0 <= G−3p^(-3/2)/(2sqrt(pi))+15p^(-5/2)/(2sqrt(pi)) <=315 p^(-7/2)/(8sqrt(pi))`.
Also L<=p^(-3/2)/sqrt(pi) and G<=3p^(-3/2)/(2sqrt(pi)) directly by dropping the denominator correction. These give a stable guaranteed ratio upper G_upper/(1−L_upper) whenever L_upper<1 and the sharp R~3p^(-3/2)/(2sqrt(pi)).

## Precisely what transfers to the seven-moment test

For H_j(p)=delta_j+integral A(p X) dnu_j(X), its elasticity Xi_j=integral G(p X)/H_j equals the A(pX)-weighted average of R(pX), multiplied by (H_j−delta_j)/H_j. Thus on a bin where pX lies in [lo,hi] the scalar elasticity times the local A mass is between R(hi) and R(lo) times that mass; the exact endpoint estimates are usable to clip early/late bins more tightly than [0,1/2]. The entire mode elasticity is not in general decreasing. If delta_j>0 and the covariance measure is nonzero, it starts from 0, is positive, and returns to 0 as the pin grows. Even with zero deficit, arbitrary pin mixes do not preserve the scalar monotonicity: take X=1 or epsilon with equal probabilities. At p=epsilon^(-1/3), the ratio is of order epsilon^(1/3), while at the larger p=epsilon^(-2/3) it is of order epsilon^(1/6), from the displayed endpoint expansions. Thus it strictly increases between those two points for sufficiently small epsilon. This counterexample is to universal mixing, not to the actual covariance mode law. The rigorous gain is a monotone scalar lookup plus sharp certified tails; comparing the correlated D/P mode sums remains necessary to settle T<3/5 in a width cell. No numerical quadrature or root sign is claimed.