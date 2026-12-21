# Exact source phase for every positive integer return count

For the prescribed fixed-exterior, fixed-direction, fully integrated even-return family, **every positive integer return count r** has two ordered gauge thresholds. The number of strictly positive source roots is zero through the first threshold, one after the first and through the second, and two after the second. Each counted root is simple; both branches increase strictly with gauge where present. The two source-axis entries are transverse, and the roots on the axis at equality are excluded.

This is a full count classification of this graph family, not an all-graph theorem, not a result after integrating the fixed exterior, and not monotonicity of the thresholds as the integer r changes. The retained 4r+5 original widths are the 4r path widths, one old return width and four active old widths. They range independently over the entire positive axis. The other exterior parameters stay fixed.

## Directed data and the missing counts

Put t=1/r, P_t(z)=10^28 r^(-7)Q(r,rz,0), w=ξ/r and y=1/g. The physical amplitude in this reduced normalization is G_t(w,y)=E[P_t(w+yX)] for X given by the sum of 2r independent unit uniforms divided by r. The omitted prefactor is nonzero at strictly positive source and gauge. The exact degree of the pure coefficient c_k(t) is at most 7−k. Constant and linear jets, directed pure values at r=1,2,3,4 (with corrected r=3 c5), and the measured jets determine the shared affine Hermite model.

The independently verified directed primitives are:
- T0=[t²]c0, in (−.005881722314866436,−.005881602832142065).
- T1=[t²]c1, in (1.72261976844922,1.72334808044805).
- O5=c0(1/5), in (−.000791382412369560,−.000791342555201607).

Using separate intercept and slope intervals left the origins for r=8–17 unresolved, although the other strip gates passed. O5 was instead integrated from one exactly precombined signed numerator in the common physical basis: J−(4824/15625)T1. The tighter O5 interval is not the difference of two scalar intervals. It closes all ten missing signs. In the exact affine model, T1 enters c1 but cancels from c0 when using O5. Taking independent extrema in reconstructed coefficients would discard useful correlations. Input pins and outward primitive intervals are retained in phase_inputs.json. The replays do not rebuild quadrature moments or require a full-width lattice computation for each count.

## Proof of the phase

For the uniform range r≥45, use h=w+y and q=y/h. On 0≤t≤1/45 and 0≤q≤1, exact tensor Bernstein controls give negative origin, both physical derivatives positive on 0≤h≤.009, positive height through .009≤h≤3.6, both derivatives negative on 3.6≤h≤4.3, and negative height on 4.3≤h≤6. Beyond 6, a strict coefficient tail bound survives the physical expectation because Z=(w+yX)/h is nonnegative with E[Z]=1 and E[Z^k]≤E[Z^7] for k≤7. The two strict windows give both axis roots, all counts and simplicity. In the physical scale derivative use E[X P'_t], so the moment multiplying the jth centered term is μ_j+μ_{j+1}, not μ_j alone. A polynomial certificate on real t encloses its physical integer instances without assuming a noninteger-sum distribution.

For the finite blocks covering r=6,…,44, put δ=1/50 and choose e and v as in replay.py. The exact lower signs give negative origin, P'_t>0 through 3δ and a strictly positive central pure interval. The upper pure tail is strictly decreasing and has a negative witness. The heated polynomial is strictly positive on 0≤w≤δ, δ≤y≤e; both derivatives are strictly negative on 0≤w≤δ, y≥e, with a negative finite high-axis witness. At y≤δ, both heated derivatives in the low-w strip are positive and G(δ,y)>0.

For w≥δ the density cannot see the lower pure sign transition. Any zero there must straddle the remaining pure change from positive to negative. The translated and scaled uniform-sum scores are ordered across that transition. Subtracting the score at the pure zero inside the derivative integral shows both physical derivatives are strictly negative. The scale score's first-piece plateau does not spoil strictness: the right part of the support has strictly larger score and strictly negative P_t at the zero. This prevents an additional upper zero. At high y the sign at w=δ routes the single upper root to one side or exactly to the connecting point; the sign on the axis determines whether it exists. The positive lower strip admits at most its single transverse entrance. On either branch dξ/dg=r G_y/(g² G_w)>0.

The remaining r=1,…,5 cases are the previously verified fixtures: [r=1](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/4e11d7193c4221f62fe731c55c8c7b1be6126c86), [r=2](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/5f510d07d9bb6519f5518f4bc2498161fbeb4963), [r=3 corrected](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/d95c969cabd57abd4630dad566026915fb6335a2), [r=4](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/commit/68da3cd8cf71ee9590f937a2d7a1ec2baa6cd38a), and [r=5](../ht-18-loop-physical-phase/README.md). A separate [r=6 bracket](../ht-20-loop-physical-phase/README.md) supplies gauge and fixed-source values as well. The union covers every positive integer.

## Independent compact replay

Run:
~~~sh
python3 validate_model.py
python3 replay.py phase_inputs.json
python3 score_all.py 4 88
~~~

Only standard Python is required. The model validator checks the exact affine Hermite identities. The phase checker uses independent shifted-power tensor Bernstein conversion and rational arithmetic. The last script constructs uniform-sum splines in integer arithmetic and checks both score curvatures on left interior intervals, using reflection on the right. This covers every spline used in the finite-case proof, since 2r≤88; no score property is needed for the uniform tail. The translated score on the first spline piece is explicit and the scale score on it is constant.
