# Nonzero full split-cube principal-reset cut flux

Let F_ord and F_lift be the fresh principal same-point cube amplitude and the analytic-reference branch transport previously defined on a=i+u, b=−a/(1+a), T=0, each including angular J00=2π/1287. Then **these choices differ for sufficiently small nonzero real u**, already to first order, and F_ord is not complex differentiable at u=0. This is an ordinary principal branch-reset obstruction for the complete split cube. It is neither monodromy of the unrestricted analytically continued cube, nor an off-real matched contour theorem.

## Exact reflection and full moving strip

Write m=(x+z)/2, d=(x−z)/2. At a=i,
U₀=d y+i(xz−my), V₀=−d(1−y)+i((1−m)(y−m)−d²).
The reference branch transport ratio of each star lies in a disk of radius 4|u| about 1; thus a flip relative to its transported branch occurs only near its reference negative real axis. For d<0 only U can flip, and for d>0 only V can flip, since the two reference real parts have opposite signs. When either flips, the two powers differ by exactly −1; both cannot flip on the same open half. Complement all split coordinates: positive volume stays unchanged, the signed source is exactly invariant, and both stars swap in both prescriptions. The odd-mask contributions of the two half cubes are equal and add, not cancel.

For d<0 put q=−d, λ=q/m, and y_*=xz/m=m(1−λ²). The reference cut has U₀=−A, A=q y_*>0; V_*=mλ W, W=1−m(1−λ²)−iλ. Its bright normal ordinate derivative of Im U₀ is −m. The analytic parameter derivative of U at this cut is A+iA. For either u=t or u=i t (real t), the ordinate cut therefore moves to y_*+t A/m+O(t²) at each fixed interior x,z. Across this cut H_- denotes the exact source divided by both reference stars with U taken from the lower side; H_+=−H_-. The ordinary-minus-lift branch sign is −2 times its transported integrand on the moving strip. The two signs of t give the same derivative because the strip reverses side and H_+=−H_-. Including reflection the full derivative in each direction is
−4 J00 ∫_(x<z) (A/m) H_-(x,y_*,z) dx dz.

Here it is essential to justify integrating the derivative over the whole moving strip. For sufficiently small |u| a flip requires |Im U₀|≤16|u||Re U₀|; hence y/y_* lies between 1/2 and 2 and |y−y_*|≤32|u|A/m. On that strip |U_a|≍A and |V_a|≍mλ |W|, using |W|≳1−m+λ and |V₀(y)−V_*|≤(q+1−m)|y−y_*|. For the frozen analytic lift these exact magnitude comparisons give the same pointwise bound as principal evaluation. The already verified universal exact lower normal order ten, row scale degree 18, bright/dark pair degree five and reflection dominate the divided strip integral at its potentially troublesome clustered corners:
- λ≤1/2,m≤1/2: D=(x−z)/(2m)=−λ, E=(y−m)/m=O(λ) throughout the strips, so |N_a|≤Cm^18 λ^10 and |W|≳1/2. Strip weighting by A/m and dx dz=2m dm dλ gives an integrable Cm^(7/2) envelope.
- λ≤1/2,m>1/2: reflect to m'=1−m, where q≤m' by physical support. Both normalized reflected normal variables are O(λ/m') and bounded. Exact degree ten there gives |N_a|≤C(m')^8 λ^10. Since |W|≥m', the divided strip has envelope C(m')^(5/2).
- λ≥1/2: bright x,y are O[m(1−λ)], and U is O[m²(1−λ)] in the whole strip. The actual margin i+j+p≥5 therefore yields |N_a|≤Cm^18(1−λ)^5 even for varied a. |W|≥λ, and the factor A/m from the strip leaves envelope C m^(7/2)(1−λ)^(1/2).
These bounds are independent of t and integrable in m,λ. They justify dominated convergence of the full divided strip; they are not extrapolated from a compact localized cut test.

## Exact compact two-chart signed flux

At y=y_*, D=−λ, E=−λ², and write N₀=m^18 P(m,D,E) where P is the validated lower normalized source (algebraic formula applies also to m>1/2). At the cut U_-^(-11/2)=−i A^(-11/2). Put n=(1+λ)m, so 0<n,λ<1 and W=1−n+(n−i)λ. Exact sparse division gives
P(m,−λ,−λ²)=λ^12(1−λ)^5(1+λ)^6[1−(1+λ)m] Q(n,λ)/(1+λ)^5 .
The bidegree of Q is (5,12); there are 78 normalized Gaussian rational terms and its total order at (n,λ)=(1,0) is exactly five. The compiler's intermediate sizes are 154 raw cut terms and 63 pre-compactification residual terms, so all divisions are checked directly. The full directional derivative is 8i J00 M, where
M=∫_(0,1)^2 n^(7/2) λ² sqrt(1−λ)(1−n) Q(n,λ) / [(1+λ)^8 W^(11/2)] dn dλ.
The factor of two from dx dz=2m dm dλ is included; the other factor two was the physical complement, not another branch choice.

A two-dimensional Bernstein sign certificate proves
Im M ∈[47997041003,102928082943]·10^−12, in particular it is strictly positive.

For reproducibility, put t=1−n and use the two corner charts (t,λ)=(r,r j) or (r j,r). Divide Q by its exact r^5. In the first chart W/r=1+(1−r−i)j, in the second W/r=1+(1−r)j−i, both with real part ≥1. The two positive weights are respectively
(1−r)^(7/2) r^(7/2) j² sqrt(1−rj)/(1+rj)^8
and (1−rj)^(7/2) r^(7/2) j sqrt(1−r)/(1+r)^8.
Let A+iB=(Q/r^5) conjugate(W/r)^5, X=Re(W/r),Y=−Im(W/r),R=|W/r|. The bounded rational-radical imaginary quotient on each chart equals
sqrt((R+X)/2)/R^11 · [B + A Y/(R+X)].
Exact Gaussian-rational polynomial coefficients of A,B are converted to integer Bernstein arrays; midpoint de Casteljau splits drive outward interval ranges on a 32×32 grid on each chart. Both projected signs are integrated using the same directed interval; no assumed positivity on each shape. Weights r^(7/2)j^k integrate univariately via exact rational square-root bounds, and the remaining positive weights use directed box ranges. Exact chart brackets in units 10^-12: [9083363486,27367681802], [38913677517,75560401141]. No singular box is omitted; the corner is normalized algebraically prior to interval division. End-to-end geometry/directed replay is about 2 s with one thread.

It follows that the real part of the full ordinary-minus-lift derivative is −8 J00 Im M<0 in both parameter directions. Since the derivatives in the real and imaginary directions are identical nonzero numbers, they cannot satisfy Cauchy–Riemann; subtracting the holomorphic F_lift shows the nonholomorphy of fresh ordinary principal evaluation at the reference. Since the derivative along the real axis is nonzero, F_ord(t)−F_lift(t) also cannot vanish for sufficiently small nonzero real t. Adding the same holomorphic tangent continuation to each does not change their difference. This conclusion concerns ordinary resets of principal powers, not the holomorphic lift's monodromy on its small disk, which has no loop obstruction there.


## Replay

Requires Python with SymPy and NumPy. The source and compact cut coefficients are included. Recompile and verify the directed full integral:

    python3 reduce.py source.tsv regenerated.tsv
    cmp cut_coefficients.tsv regenerated.tsv
    OPENBLAS_NUM_THREADS=1 python3 replay.py regenerated.tsv 10

The 903-row normalized source TSV has SHA-256 1a8231b5af8473a04f43aa63892391b33f9e6472bfae4d60571de35c8ebf7833. The 78-row compact cut coefficient TSV has SHA-256 006c5ba8df2073f308756b924861fbd1e5a0afbe1beb3cd1b814ae18c38fe7e3. A fresh root replay reproduced the exact two-chart bounds. See the [definitions of the two prescriptions](../ht-h2-complex-coefficient-local-branches/README.md).
