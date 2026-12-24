# Worldline parallel-edge stable sum and a five-edge asymmetric master

This note concerns the (H,T)=(0,1) two-vertex worldline multigraph, with m parallel edges all oriented along x=x_1−x_2; see [the worldline wall normal forms](worldline_walls.md), equations (1) and (2). Put P_t(x)=(1/2)erf(x/(2√t)) and G_t=P_t'. The normalized singular mass of the mark i with heat times εt_j is the integral of G_{t_i}(x)∏_{j ≠ i}P_{t_j}(x) dx. One uses x=√ε ξ against a smooth compact test function to isolate this coefficient (localization by the marked Gaussian, absolute primitive ≤1/2). The common overall product of orientation signs can be reinstated.

At any positive t_1,…,t_m and without finite upper cutoff, the sum is the integral of the derivative of ∏P_{t_j}, so it equals (1/2)^m−(−1/2)^m, exactly. It is 2^(1−m) for odd m, zero for even m. For fixed positive *finite* upper cutoffs the limiting singular mass is unchanged, since each smooth upper primitive tends to zero in the marked Gaussian scaling; do not equate this with the full integral of finite-upper kernels. For unrestricted unequal rates tending to zero the summed distributional result follows separately from local L¹ convergence of the bounded primitive product and continuity of differentiation, as in source equation (1). No claim is made about ratios of individual marks along such unrestricted paths, or about color, symmetry factors, mixed HT graphs, or physical counterterms.

## Five-edge family with four identical unmarked times

Use (t,1,1,1,1) and mark the first edge. Write Z for a standard real Gaussian, Φ for its CDF, and ϕ for its density. The mass is M(t)=(1/16) E[F_t(Z)^4], where F_t(z)=2Φ(√t z)−1. For t>0, differentiating under the integral (dominated locally in t by a Gaussian times a polynomial) gives
$$
 M'(t)=\frac{1}{4\sqrt t}\int_{\mathbf R}F_t(z)^3 z\phi(\sqrt t z)\phi(z)\,dz.
$$
Since the derivative in z of ϕ(√t z)ϕ(z) is −(1+t)z times that product, integration by parts and F_t'=2√tϕ(√t z) give
$$
 M'(t)=\frac{3}{2(1+t)}\int_{\mathbf R}F_t(z)^2\phi(\sqrt t z)^2\phi(z)\,dz.
$$
The final product of densities has total integral 1/[2π√(1+2t)] and its normalized Gaussian variance is 1/(1+2t). Under this Gaussian, F_t(z)^2 is the conditional-product average of the signs of √t z minus two independent standard Gaussians. The two differences have correlation t/(1+3t). The same planar wedge calculation as in the three-edge case gives their mean product (2/π)arcsin(t/(1+3t)). Hence
$$
 M'(t)=\frac{3}{2\pi^2(1+t)\sqrt{1+2t}}\arcsin\frac{t}{1+3t}.
$$
As M(0)=0 by bounded convergence, u=√(1+2t) yields the exact definite identity
$$
 M(t)=\frac{3}{\pi^2}\int_1^{\sqrt{1+2t}}\frac{1}{1+u^2}
      \arcsin\frac{u^2-1}{3u^2-1}\,du .
$$
The arcsine is principal, with argument in [0,1/3). Its complement square root is 2u√(2u²−1)/(3u²−1) for u≥1. Thus the only remaining algebraic curve is v²=2u²−1, a genus-zero conic with rational point (1,1); lines through that point rationalize u and v. Writing the arcsine as the continuous logarithm of [2uv+i(u²−1)]/(3u²−1) divided by i gives a rational one-form times the logarithm of a rational function in that parameter. For rational t, endpoints are algebraic. Over the complex algebraic constants, factor this rational function and partial-fraction the differential. Higher poles reduce by integration by parts to rational integrals and logarithms, and each simple-pole/logarithm pair integrates to products of logs and a classical dilogarithm (coincident roots give a log square). This proves an at-most-dilog upper bound, not an indispensable dilogarithm, a transcendence result, or a general five-edge reduction.

Independent endpoint controls: F_1(Z) is uniform on (−1,1) by the probability integral transform, so M(1)=1/80, agreeing with the equal-time stable sum (1/16)/5. The displayed integral without 3/π² factor therefore equals π²/240 at upper endpoint √3. At t→∞, F_t(Z)→sgn Z almost surely, so M(t)→1/16; the same angular integral over [1,∞) equals π²/48. These identities use only bounded convergence and the exact one-dimensional kernel, not numerical fitting.
