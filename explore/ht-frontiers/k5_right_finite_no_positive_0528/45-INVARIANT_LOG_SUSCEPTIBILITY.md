# Universal phase-free Haar log susceptibility and the two-lobe saddle

Scope: actual near-right three-parameter source family a_±=(r±e)exp(±iγ), apex 0, in the established local onset neighborhoods. Define symmetric measured mean threshold m(γ,e), signed half split σ(γ,e) and common detuning s=r−m; r_±=m±σ. Let P=I_+/∫|dI| be the positive fraction of the original radial-Haar signed density. All results cancel any common positive source-only phase. They quantify curvature of a physical mass fraction, not of a coordinate density or a signed Hessian before normalization.

The two previously proved analytic branch constructions also hold jointly in (r,γ,e): their analytic IFT starts at the same two standardized right critical directions; compact complement remains strict negative; the exact axial swap preserves both copies of each, and reflection swaps e and the branches. Therefore the two cutoffs and prefactors are analytic in both shape parameters, and the signed Haar S<0 is analytic. In coordinates (s,σ,γ) let A(s,σ,γ)>0 be the earlier positive prefactor C_+ divided by −S, with branch labeling so its activated distance is s−σ. Coordinate map is locally analytic invertible since ∂σ/∂e=c(γ)≠0. Then exactly
    N=I_+/(-S)=A(s,σ,γ)(s−σ)_+^p+A(s,−σ,γ)(s+σ)_+^p,
    P=N/(1+2N),  p=9/2.
This identity also identifies which aspects below follow without any new physical integral.

## Symmetric active axis: intrinsic detuning/splitting susceptibility tensor

At σ=0, s>0, both branches are active. With A evaluated on that axis, exact differentiation gives
    ∂²_σ log P =
      [p(p−1)/s² − 2p(A_σ/A)/s + A_σσ/A] / [1+4 A s^p].
This also equals P_σσ/P because the first σ derivative vanishes by leg exchange. Meanwhile log P=p log s+log(2A)−log(1+4As^p), so ∂²_s log P=−p/s²+O(1), opening-coordinate derivatives and mixed s,γ remain O(1), and mixed odd-σ terms vanish on the symmetry axis. It follows
    lim_(s↓0,σ=0) s² Hess(log P)
       = −p ds⊗ds + p(p−1) dσ⊗dσ.
Although an unscaled Hessian is not generally a tensor under nonlinear coordinate changes, here the gradient changes the Hessian transformation by O(1/s); after multiplying by s² this term tends to zero. Thus the leading bilinear form is genuine, in the physically measured detuning unit. It determines the even normal and odd splitting responses and annihilates tangent directions to both threshold surfaces.

In original (r,γ,e) at the right critical point, ds=dr−r_c′(π/4)dγ and dσ=c de, with the already exact slope bounds. Hence the signed susceptibility has one negative, one positive and one null direction, without choosing an arbitrary Euclidean metric on source coordinates. The fixed-(r,γ) dimensionless e susceptibility coefficient p(p−1)c² lies in (24.918119,24.918307), while along intrinsic signed splitting the universal coefficient is exactly 63/4. The mixed even r/opening direction is controlled by the measured onset tangent, not by an external source phase.

## Comparable splitting and detuning: both-lobe saddle versus one-lobe rank

On any fixed compact set of scaled coordinates s=t a, σ=t b with t↓0, lying in a single open active region away from either edge and with P>0, analytic prefactors yield
    t² Hess_(s,σ)(log P) → Hess_(a,b) log Φ(a,b),
    Φ=(a−b)_+^p+(a+b)_+^p.
The limit follows by differentiation of the convergent rescaled analytic expression on that fixed active region; it is not merely a claim obtained by differentiating a uniform C⁰ limit. In the two-active region let L=a−b>0 and R=a+b>0. In L,R variables the Hessian is
    p(p−1) diag(L^(p−2),R^(p−2))/(L^p+R^p)
      − p² [L^(p−1),R^(p−1)]⊗[L^(p−1),R^(p−1)]/(L^p+R^p)^2.
Its determinant by the matrix determinant lemma, multiplied by 4 for (a,b), is
    −4 p²(p−1)(LR)^(p−2)/(L^p+R^p)^2 <0.
Thus the invariant limiting response is an actual saddle in the two-lobe sector. In the one-active sector log Φ = p log L or p log R, and the limiting Hessian is rank one negative semidefinite. When the delayed edge turns on, the small positive eigenvalue tends to zero with power p−2=5/2 in the scaled distance to the edge (the other eigenvalue has a nonzero negative limit). This describes the limiting crossover geometry; it does not assert exact zero tangential second derivative at fixed nonzero detuning where analytic prefactors contribute lower-order curvature.

On inactive shapes P=0 and log P is undefined; none of these formulas is to be extended there. The signed-full Haar mass itself remains analytic and negative and has no intrinsic singular Hessian from this positive selection. No new quadrature.

Exact rounded slope and determinant constants, fresh EXIT0:


Replay the normalized Hessian and opening constants with `python 46-check-phasefree-susceptibility.py`. See [the intrinsic triangle-shape quotient](43-INTRINSIC_TRIANGLE_ONSET.md) and [the two-edge mass formula](35-HAAR_CROSSOVER_AND_REGULARITY.md).
