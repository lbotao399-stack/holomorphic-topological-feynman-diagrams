# What is still missing to identify a physical H2 contour

The nonzero auxiliary nodal period separates homology classes only after the signed longitudinal differential, branch, regulator and relative endpoints have been fixed. It does not supply the original Gaussian integration cycle.

One cannot find a strictly positive real star-width anchor on the prescribed fixed-real-epsilon detuning slice itself. Indeed a=i+w positive real implies w=a-i, so
```
1+w²=a²-2ia,
T=-i epsilon(1+w²)=-2 epsilon a-i epsilon a².
```
For epsilon>0 and a>0, Im T<0. Since b=(T-a)/(1+a), b is then not positive real, while a positive real star-width pair would have T=a+b+ab positive real. Thus the natural strictly positive pair of independent star widths does not lie on this slice. Even if epsilon is allowed complex while retaining this algebraic detuning relation, a strictly positive real pair with T>0 requires epsilon=iT/(a²-2ia)=T(-2+ia)/[a(a²+4)], whose real part is negative. Thus admitting only Re epsilon>0 would still not supply that strictly positive pair on the slice. This observation does not rule out a different positivity domain for a Gaussian or a valid path from independent real parameters; it shows that the given slice alone does not specify such an anchoring path. It also does not assert that analytic continuation may freely complexify a physical cutoff.

For an identification, the missing object is the transported relative cycle of the original Gaussian, along a specified path from its original real convergence domain in the enlarged parameter space where the Gaussian equals the split representation. On that path one must carry convergence/boundary conditions, state the normalization and order of analytic continuation versus cutoff removal, and handle the exact moving common star zero at the detuning crossing (or specify a valid lateral deformation). At the target the induced branch-line pairing and normal finite-part prescription have to be computed, not chosen by local simplicity.

There are two independent comparisons to make:

1. **Off the divisor:** on each chart, compare the transported logarithms of U and V with the stipulated vertical or horizontal logs. When the real parameter point and star values agree, the ratio of their half-integer product powers is (-1)^(n_U+n_V), where n_U,n_V are the integer winding differences of those logarithms. Agreement of this sign is necessary for agreement of the off-zero kernel; a supported contact term cannot fix a sign jump on an open set. This test says nothing about the cycle itself.
2. **At the relative chain and contact prescription:** project the transported longitudinal contour with its marked endpoints to the auxiliary cover and record its signed intersection with the nodal vanishing cycle, any invariant cycle additions, and its consistent regulator/cutoff prescription. The stipulated marked arcs have intersection zero, and a nonzero intersection would add a nonzero period under a loop around the node. If the physical pairing were separately shown single-valued and holomorphic through that loop with no other contributing jump in the identical regulator family, a same-differential candidate with nonzero intersection would be excluded. Even under that hypothesis, zero intersection would not exclude adding the invariant vanishing cycle or changing a finite contact term. Matching off-zero signs alone also would not decide those additions.

Thus the available monodromy is a discriminating test for a proposed physical transport, not an existence, uniqueness, or positivity theorem for it. The exact lateral zero splitting and the certified vertical versus horizontal local residues are compatible with this missing-data statement; neither identifies the Gaussian contour before transport.
