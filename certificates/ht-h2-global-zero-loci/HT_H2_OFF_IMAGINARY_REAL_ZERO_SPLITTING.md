# Exact splitting of the common real star zeros off the imaginary ray

Fix epsilon>0 and -1<v<1. Let w=u+i v, a=i+w, T=-i epsilon(1+w²), b=(T-a)/(1+a), and define
```
alpha=1/a, beta=1/b=-(1+alpha)/D,
D=1+epsilon(1-v+i u).
```
These are finite and nonzero for u in a sufficiently small neighborhood of zero. Write U=abxy+axz+byz and V=U(1-x,1-y,1-z).

For positive x,y,z, division by abxyz gives the exact complex-linear reciprocal criterion
```
U=0 iff alpha/x+beta/y+1/z=0.
```
Near u=0, Im alpha<0<Im beta. Thus the positive U-zero locus is the truncated ray with coordinate ratios
```
(x,y,z)=(x,x/k,x/l),
k=-Im alpha/Im beta,
l=-Re alpha-k Re beta.
```
At u=0, put A=1+v, E=epsilon(1-v²). Then k=(A+E)/A>1 and l=1. Both ratios remain positive nearby and k>max(1,l) in a sufficiently small neighborhood depending on epsilon,v. The exact displacement is
```
l-1 = Im[(1+alpha) conjugate(beta)]/Im beta
    = -epsilon u |1+alpha|²/(|D|² Im beta).
```
In particular l crosses one strictly and is not one for nonzero sufficiently small u. For u>0 the positive ray terminates on z=1 before x=1; for u<0 it terminates on x=1 before z=1. Reflecting gives the V ray and its corresponding endpoints.

On a coordinate plane U restricts to its one surviving product, whose coefficient is nonzero. Thus the remaining U-zero locus is precisely the three coordinate axes emitted from the zero vertex, and the remaining V-zero locus consists of the complement axes. Those two sets of axes are disjoint. Two reflected positive rays are parallel, and their affine lines can meet only if their direction is parallel to (1,1,1), requiring k=l=1. An emitted axis can meet the opposite ray only if the other two coordinates of that ray reach the appropriate boundary simultaneously. The necessary equality is one of l=1, k=1, or k=l. For all sufficiently small nonzero u none holds. Therefore the entire real cube has no common U,V zero in this deleted neighborhood, although each individual star still has real codimension-two zero strands. The two joint edge points at u=0 are not stable as real common zeros under nonzero real detuning.

This exact locus statement does not provide uniform single-star estimates as u approaches zero, a finite physical contour, or an equality of transported slit prescriptions.

## Quantitative separation

The distance from the U y-axis to the reflected V ray is exactly |l-1|/max(1,l). Indeed, writing the reflected ray as (1-q,1-q/k,1-q/l), its distance to that axis is the Euclidean norm of its first and third coordinates, because the second coordinate lies in [0,1]. Both of these nonnegative coordinates decrease with q, and the largest q is min(1,l). At that endpoint one first/third coordinate vanishes, and the other is precisely the stated distance. Reflection gives the same value for the U ray to the V reflected y-axis.

All other pairs of components in the two exact decompositions have a positive separation at u=0 and remain uniformly separated for small u, by continuity of their compact endpoints. Thus for sufficiently small nonzero u, the distance between the entire zero loci is the above value. On a compact subset of epsilon>0 and -1<v<1 one may choose a common sufficiently small u interval by compactness. The exact formula yields the uniform lower bound c_K |u| there, with
```
c_K = min [epsilon |1+alpha|² /
           (|D|² Im beta max(1,l))] > 0
```
over the compact parameter set thickened by that closed small u interval. Similarly its maximum gives a finite upper bound. This is geometric separation of zero loci, not a bound for the renormalized amplitude or an exchange of limits.
