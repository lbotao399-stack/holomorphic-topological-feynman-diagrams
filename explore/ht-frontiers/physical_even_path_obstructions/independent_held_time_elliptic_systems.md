# Two-return twelve-loop held period: independent from ten-loop and stable in even families

This concerns the actual elliptic de Rham sections recovered by two physical monodromies of previously verified finite signed graph witnesses. The held variable is the same normalized coordinate τ=t89/10^6 in the finite n10 and n12 fixtures, agreeing at τ=1. No arbitrary relative reparameterization, moving-held-primitive classification at n12, or definite graph period is asserted.

## Finite signed n12 exact order and SL2

Vary only the held old internal edge (8,9) near its original normalized value 1 in the finite two-return twelve-loop graph. The rank-one exterior source remains fixed; both prescribed physical contour inequalities persist locally. In the basis e_i=w^i dw/Y, i=0,1, reduce the actual physical zeroth, first and second held jets by exact Hermite reduction. This uses a single ν=(12+3)/2. The successive common denominators divide L1^(11+k)g^(16+k), k=0,1,2, and exact ranks are 45,48,51. In the fixed w projection the second derivative representative is exactly the previously derived binomial expansion of R/Y, not a numerical derivative of a period.

| Prime | v0 | v1 | det(v0,v1) | v2 | PF a,b | j,j′ |
|---|---|---|---|---|---|---|
| 1000003 | (336673,466242) | (372428,849937) | 926501 | (161945,717977) | (890105,493860) | (564248,603095) |
| 1000033 | (520146,177744) | (173300,392762) | 823080 | (512792,286821) | (602569,48132) | (387311,177745) |

Here v1=Dv0, v2=Dv1. The exact rational coefficients are a=det(v2,v1)/det(v0,v1), b=det(v0,v2)/det(v0,v1), so every flat-cycle period solves p″−b p′−a p=0. The two primes prove cyclicity and genuinely nonconstant moduli over Q. As in the lower-loop proof, a finite algebraic branch-label cover pulls the local system back from the nonconstant Legendre family. The two intersecting nodal vanishing cycles provide nontrivial transvections in every finite-index image, yielding irreducibility and Zariski-dense SL2. The rational Wronskian det(v0,v1)/leading(q) ensures no determinant twist. The cycle-to-germ period map is injective by v0,v1 spanning, so each nonzero flat-cycle period has minimal order two, also after finite algebraic base changes.

## A genuinely independent system over the same held parameter

For both finite n10 (single return) and n12 (two returns), exact factorization gives q=K f1 f2 f3 with each fi=Ai(τ)w+Bi(τ) and Ai,Bi affine. Its finite genuine nodal set is exactly the roots of
```
F(τ)=A1 A2 A3 product_{i<j}(Ai Bj−Aj Bi).
```
The factor Ai marks collision of its root with the fourth branch at infinity in the *fiber* coordinate w, checked by s=1/w and Y_s=s²Y; the determinant factors mark two finite labeled roots colliding. Exact degree-nine squarefreeness for each polynomial means every such collision consists of precisely two branches with locally linear separation and unit quadratic twist, giving a squared Picard–Lefschetz transvection. There are no other genuine finite punctures. The possible apparent singularities of the scalar gauge do not count. The exact gcd of F10 and F12 over Q is 1. Thus at any one of the nine genuine finite points from n10 the n12 system is smooth and has identity monodromy, and vice versa. After a common finite algebraic base change, each lifted puncture takes a positive power; a nontrivial unipotent persists while the identity remains trivial. This proves nonisomorphism of the two elliptic local systems over every common finite base cover. The shared held point infinity is not used.

In fact the joint differential Galois group is SL2×SL2: both projections are dense SL2, and a one-sided nodal loop contributes a nontrivial unipotent in the first factor and identity in the second. The powers give the full one-parameter subgroup, whose conjugates under the first projection generate SL2×1. Surjectivity onto the other factor then gives the direct product, also on common finite covers. In particular the two pairs of cycle-period germs jointly span a four-dimensional space, and any sum of one nonzero period from each system has minimal common-base scalar homogeneous order four. Its monodromy orbit spans the direct sum of the two nonisomorphic irreducibles, while the least common left multiple of their two rational order-two operators gives order at most four. This is a functional independence assertion, not numerical independence at a selected parameter.

## Analytic uniformity near the even-family boundary

The limiting old signed section at τ=1 for one shrinking return e=(0,4) has exact checks
```
p 1000003: det(v,Dv)=79186, j′=272148
p 1000033: det(v,Dv)=704901, j′=570324 .
```
For the two-return boundary e=(0,4),(1,7) the corresponding values are
```
p 1000003: det(v,Dv)=98292, j′=905490
p 1000033: det(v,Dv)=227504, j′=541901 .
```
These are separate checks on the actual normalized old boundary differential, not extrapolation from the finite n10/n12 witnesses. Reproduce them in the old eight-loop held jet script by setting the selected crossing widths to zero and using the already published boundary base pairs. In the single-return arbitrary-even family or the paired two-return family satisfying the crossing-forest overlap test, normalize the physical signed section exactly as in the corresponding ε-limit proof. Its rational residue reduction is jointly analytic in (ε,τ) on a neighborhood of the boundary. This follows from the analytic Schur/Wick coefficients, verified simple contour divisors, analytic expansions on the same local contour choices, and a fixed nonzero Hermite minor at the boundary (degree bounds need not be sharp). The normalized limiting differential equals a nonzero scalar times that old boundary. Hence det(v,Dv) and j′ stay nonzero for all sufficiently small positive ε. A nonzero τ-dependent scalar normalization does not change cyclicity since the wedge scales by its square. Thus every such fixed even-path graph has an open finite-positive parameter region with held order two and SL2, though not a uniform effective threshold or a claim at every positive tuple. The stronger pairwise finite puncture comparison above concerns only the two named finite witnesses; it is not an all-family mutual-distinctness theorem.

## Replay A: n12 physical held jets (both primes)

With the repository `code/` directory on `PYTHONPATH`, run `python verify_two_return_held_time_jets.py 1000003`, with either supported prime.

## Replay B: exact n10/n12 normalized held puncture comparison

The n10 bilinear coefficients below are those already verified by exact determinant interpolation in the dedicated n10 held global checker. This block reconstructs the n12 factors directly from its graph and performs the exact gcd checks. No numerical root proximity test is used.

With the repository `code/` directory on `PYTHONPATH`, run `python verify_distinct_held_time_punctures.py` .

## Replay C: old boundary transversality (choose single or double)

Arguments are prime and `single` or `double`. The zero times here are only the boundary anchors of the separately proved finite-positive existence theorem.

With the repository `code/` directory on `PYTHONPATH`, run `python verify_even_path_boundary_held_jets.py 1000003 single`, with either supported prime and with each of the modes `single`, `double`.
