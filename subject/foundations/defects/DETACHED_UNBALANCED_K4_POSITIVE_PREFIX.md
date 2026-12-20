# Nonzero proper prefix in a simple detached unbalanced K4

In the normalized one-holomorphic, one-real graph setup, use four integrated sites 0,1,2,3 and a single fixed root r at real height A>0. The original edge order is (01,02,03,12,13,23,r0), all oriented forward as written. Work with the **individual signed image channel** in which 01 is reflected and all other edges are direct. The K4 low set is compatible and detached, with all four real positions zero on its low collision locus. It is simple, with no repeated parallel edges. Its ordinary incidence rank is 3, its signed real rank is 4, and there are six low edges, exactly meeting m=r_H+r_R−1. The total low set is instead incompatible at A>0: the direct root edge would require that low site 0 be at A.

Choose holomorphic divergences (−1,+1,0,0) at the four sites, so their sum is zero and the high root edge carries no holomorphic current. The fixed global holomorphic root is zero and there are no antiholomorphic sources. Use bounded real profiles equal to one in a neighborhood of zero for the individual signed channel; their values at the collapsed positions are one.

## Determinant and exact sign

In a low radial slice t_01=1 write a,b,c,d,e,f for the positive conductances, and gauge-fix the holomorphic potentials of the detached block to (0,u,v,w). The oriented ordinary incidence H has rows head minus tail. The real signed incidence R is identical except row 01 is (+1,+1,0,0). Let z=Rx for the real low normal coordinates x=(x0,x1,x2,x3). Choose ordinary cycle rows
```
(1,-1,0,1,0,0), (1,0,-1,0,1,0), (0,1,-1,0,0,1).
```
Write C for their matrix, J=C diag(HV) with V=(0,u,v,w). In the oriented nine-column chart (x0,x1,x2,x3, log t_02,...,log t_23), take the three hol time rows first, then the six signed real rows in the original low edge order. Ignoring positive heat factors, the determinant has upper rows [0 | J on time columns 02 through 23] and lower rows [R | diag(z) on those same columns]. The physical real time columns have a common negative factor (−1/2 for the closed surrogate, −1 for the original). Every term uses exactly two real time columns, so this changes only a positive overall factor. This convention fixes the relative sign at every time; a different global orientation can reverse it everywhere.

Let P=R^T diag(a,b,c,d,e,f) R, which is positive definite. Direct determinant expansion yields the degree-two polynomial
```
−2u (v x0−v x3−w x0+w x2)
    (−u x2+u x3+v x1−v x3−w x1+w x2).
```
Contract it with adj(P), equivalently replace each x_i x_j by adj(P)_ij before dividing by the positive 2 det(P) for the Gaussian contraction. Exact polynomial expansion gives
```
8 a u (b v+c w) [d(u−v)+e(u−w)].
```
Both identities have an exact symbolic replay in check_detached_unbalanced_k4_positive_prefix.py. The holomorphic Gram denominator is positive. Solving the ordinary Dirichlet conductance problem with vertex 0 gauged to zero and injection solely +1 at vertex 1 gives 0<v,w<u: the inverse restricted Laplacian is strictly positive, and v,w are strict convex averages of neighbors including sites 0 and 1. The displayed determinant expectation is therefore strictly positive on the entire open projective time domain, not just on a numerical subregion.

## Genuine proper-prefix period

The low normalization is the one produced by the affine face theorem. Its signed real rank four comes from the actual four real normals at the detached unbalanced collision, with no detached translation. In the separated chart the seven-edge determinant factors into the six-edge low expression and the high real heat time slot. The high direct residual in the head-minus-tail convention is −A, so the original real heat dt factor has fixed positive sign and magnitude A T^−3/2 exp(−A²/T). Its integral on (0,∞) is √π (or half that for the closed surrogate). Spatial/time slot shuffles for this factorization introduce only one fixed global sign.

One may either restrict the inward facet t_01=ε to an open compact projective region with all other low times greater than that of 01, giving a strictly nonzero chart integral, or use the full proper-prefix chain. For the latter, each low facet represents its region of positive time rays with prescribed minimum. Under common time dilation and simultaneous square-root dilation of the real normals, the real heat arguments and forms are invariant; the low hol time row divided by its natural scale is invariant and its common radial contraction vanishes by Σ C_e I_e t_e=0. After factoring the matching Gram homogeneity the low form descends to the projective section. The min-time inward orientations transport to the same radial orientation on t_01=1 (inward dilation has positive component along every minimum face). Thus the full grouped prefix uses this fixed-sign density and cannot cancel between its low facets. Absolute cutoff removal and integrability at the projective boundaries follow from the affine exhaustion theorem for this compatible prefix with full signed/ordinary incidence ranks; the high time integral is additionally explicit. No result here sums physical image coefficients over the full graph, claims a total-collapse term at positive A, or renormalizes a physical contact.

[Exact incidence, determinant and Wick replay](check_detached_unbalanced_k4_positive_prefix.py). The fixed-image and full physical-image-sum statements are deliberately separate.
