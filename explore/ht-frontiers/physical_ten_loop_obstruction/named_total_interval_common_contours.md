# Named finite total-width interval with uniform actual monodromy contours

This is the exact common-contour supplement to the signed relative-quartic rank39 proof in [the fixed-total relative elliptic obstruction proof](fixed_total_interval_secondary_elliptic_obstruction.md). It replaces “sufficiently short rational interval” by one named interval in the actual ten-loop single-return fixture. It says nothing about arbitrary intervals, all widths, or numerical endpoint periods.

Let r=1000001001/1000 be the path total in the common active scale, fix both crossing leaf widths to 1 and the old return width to 1/1000, and after the exact relative split integral set
```
s in [1/r,3/r].
```
It is a fixed finite nonzero interval, entirely inside (0,1), with the relevant effective active width range
```
b=c0/(1+c0 s) in [alpha,beta]
alpha=333333667/333333668000, beta=1000001001/1000001002000.
```
The branch functions below use b for this effective held width; the determinant coefficient of xy is d, and the determinant coefficient of x is called B_x when naming its endpoint. The checked active precision is exactly the old effective determinant A_b times the harmless nonzero Schur factor; this use of effective geometry does not replace the signed physical residue, which is checked separately.

## First original monodromy: common based upper path and uniform endpoint contour

Let b_m=(alpha+beta)/2 and set w_B=-B_x(0,b_m)/∂_w B_x(0,b_m) (the b-type endpoint root at the midpoint). Use a w circle centered at this rational w_B, radius 10^-10, with basepoint w_B+i·10^-10. Attach it to w=1 by the fixed polygonal path
```
1 → 1+i → w_B+i → w_B+i·10^-10 ,
```
and use the reverse path after the circle. All but the starting point is in the upper half plane. The exact w and zw slopes of every one of the five precision forms are positive uniformly in b on the named interval. Thus along the entire approach their values are nonzero for the straight real z contour; the rationalized x,y formula is the analytic upper germ transported from the actual positive integral. At w=1 the positive precision gives its original sheet. This argument certifies the first based path, not just the isolation of its circle.

At that upper circle basepoint choose the following common deformations. Let z_C be the positive c-type root at the midpoint (b_m,w_B). Replace the real z segment from z_C−10^-6 to z_C+10^-6 by its upper semicircle. The exact derivative sign in w makes the moving c root lie below the real line at the upper w basepoint. The entire moving root remains inside that fixed z disk for every w in the w disk and every b in the interval. The deformation at the basepoint therefore lies in the original straight contour's homotopy class, uniformly for every held b. The other four forms are uniformly nonzero through this detour. On the real z contour outside the small endpoint piece and this detour, a,d,L cannot vanish by preserved signs of their intercepts and slopes (bounds valid for complex w inside the disk); the only c root is inside its removed disk, and the only B_x root is within the local b-endpoint disk. The latter is |z|<10^-4, disjoint from the detour; all its other four forms are nonzero there. Its moving root in w lies strictly inside the common circle (fraction of the w radius <2·10^-10 by the exact replay). Thus the small z endpoint segment is treated by the already checked local log primitive, while its complement is a fixed contour free of all contacts. All leading z slopes also stay nonzero in the disk, preserving the uniform z tail. After the circle the detour can be removed at the same upper basepoint, and the reverse approach transports the obtained variation of exactly the original chain.

The bounds used are rational triangle inequalities uniform in held b. For example if the c root is tracked from z_C, then the maximum displacement is bounded by the maximum possible value of |c(z_C)| divided by the minimum possible |∂_z c|, both taken over the w disk by an affine w perturbation and exact Bernstein interval bounds in b. The coefficient determinant A_c V_c−Z_c W_c has fixed negative sign, which also gives the strict imaginary-root direction for every upper w. Relative sizes of the moving endpoint markers are not inferred by sampling their centers.

## Second original monodromy: common based path for the first variation

After returning from the first loop to w=1, continue that particular first variation (with its transported algebraic branches and endpoint log units) along the fixed path
```
1 → 1+i → w_L+i → w_L+i·10^-9 ,
```
where w_L=−L(0,b_m)/∂_w L(0,b_m). Use the circle of radius 10^-9 about w_L, and reverse the attachment path after the circle. This tests exactly the first variation of the original physical chain, not a freshly selected algebraic branch. A finite algebraic divisor catalogue for its separated z-residue formula consists of the ten z-intercepts/slopes of a,B_x,c,d,L and the ten pairwise z-resultants. Indeed the rationalized endpoint evaluations occur at z=0, z_b=−B_{x,0}/B_{x,1} and z_*=−L_0/L_1, so their evaluations, square roots and relative coincidences use only these factors. Pole terms from the original b variation likewise use these endpoint factors. A factor that is not actually a singularity can safely be included in the exclusion catalogue.

On the three straight approach segments, all 20 catalogue factors are nonzero for every held b, by 60 exact tensor Bernstein positivity certificates for |P|². None required subdivision. On the entire fixed w disk around w_L all catalogue factors *except L0* are bounded away from zero, by Taylor/Rouché triangle bounds at the center uniform in b. L0 is affine in w with one root inside, at fractional distance <2·10^-11 of the fixed radius. The checked real sign rows and 1/4<d(z_b)/d0<13/50 at that moving root are also certified uniformly by exact interval arithmetic. This is the single uncanceled lower endpoint log, with the known orientation; the upper endpoint never pinches. The algebraic residue pieces, if needed, can be killed by the same finite power of this based second loop for every held b at once (bounded algebraic branch degree on the compact interval). The single secondary endpoint loops are not powered, as explained in the separate relative-cycle proof.

These common approaches and contact bounds justify using the same based monodromy words inside the definite b/s integral. The original x,y,z physical branch, its first jump, and the second jump thus have uniformly controlled analytic continuations on the relevant arcs. The imposed additional interval is fixed throughout; no derivative of an interval endpoint or implicit switch of original contour is used.

## Secondary endpoint checks for precisely the same interval

At the above named α and β the six secondary endpoint events (each of the three nonzero b-root labels meeting either endpoint) are finite, simple and pairwise distinct at smooth relative quartic fibers. At each such event the opposite endpoint is nonzero in the relative curve, and the regular base w=1 avoids all six. Their minimum exact mutual separation is
```
3376880522778283714788312048 / 338029117035960070127943550193339742549751520075
```
which is larger than 10^-21. The earlier secondary homology argument therefore applies to this actual named interval with no unspecified shortening. Its relative de Rham/j certificate is unaffected by which of these admissible endpoints is used. The result is ordinary-dlog exclusion for the moving-cutoff function after the exact relative split and this exact finite total integration, not a fixed-value arithmetic assertion.

## Combined standalone contour/endpoint checker

Run `PYTHONPATH=code python explore/ht-frontiers/physical_ten_loop_obstruction/verify_named_total_interval_common_contours.py` from the repository root. Requires Python, SymPy and the pinned htk graph incidence/cycle module on PYTHONPATH. It is deterministic and uses exact rational inequalities only; the last printed decimal deviations are descriptive, not used as proof. Expected output includes `FIRST: uniform w disk...`, `SECOND: all catalogue factors except L0...`, `SECOND APPROACH: ... 60 max depth 0`, `SECONDARY: six distinct ...`, and `named fixed-total interval fully certified`. Run the separate [rank-39 residue checker](verify_fixed_total_secondary_elliptic_class.py) at both primes for the full arithmetic obstruction test.
