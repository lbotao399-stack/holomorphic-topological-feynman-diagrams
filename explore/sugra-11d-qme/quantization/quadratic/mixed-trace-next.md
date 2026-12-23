# First nonlinear transition of the supported trace

The [linear trace](mixed-trace.md) left at most $6347$ coefficients at deviation degree $-3$. **The first nonlinear transition removes them all.** Thus the count-four obstruction on the noncubes has a representative starting at deviation degree $-2$. This assertion concerns the [actual scalar test](mixed-four.md), including all changes from earlier degrees.

## The two successive degrees

Keep the support sequence for $Z\subset U$, now on the two consecutive degrees $-4,-3$ with all higher degrees quotiented out. With the notation of the linear trace these are $N=9,11$. The same argument by the exact sequence of the two degrees gives
$$
          H^3(V)\longrightarrow H^4_Z(U)\longrightarrow H^4(U)\longrightarrow0 .
$$
In fact the individual invariant affine opens and their intersection still have cohomology only in count two. The support group is concentrated in count four. On the overlap the count-two representatives lift from the first degree, and on the support the two-degree coefficients use the same formal slice. The map is restriction of the overlap representatives to this slice, followed by the two-normal residue. With respect to the two degrees it therefore has matrix
$$
                \begin{pmatrix} A_9&0\\ B&A_{11}\end{pmatrix}.       \tag{1}
$$
Here $A_N$ is the linear trace and $B$ is its first correction. We compute the part of $B$ preserving both the rotation pole $u$ and the number $k$ of higher factors.

To justify the use of coordinates, the zero-curvature [anchor](mixed-anchor.md#normalization-and-the-binary-anchor) on the commuting variables is a family of vector fields. On the noncubes its paired columns are independent. Fixing the same number of components gives local formal transverse coordinates by solving for the gauge parameters successively, starting with their linear columns. This is the ordinary formal slice calculation for the involutive distribution, with the torus kept until taking invariants. In these coordinates the differential along the paired directions is de Rham. The two supported translations leave the usual common residue. Integrating out their coordinates is invariant under changing leaf parameters, so the passive Laurent factors transform by substitution into their new transverse coordinates. In particular there is no additional density multiplying those factors. At the two degrees used below all substitutions on poles are their first Laurent derivatives. Terms containing $\gamma$ can only decrease $u$, since $\gamma$ is closed. Thus the part preserving $u$ uses precisely this zero-curvature calculation.

## Moving the Hessian

On the support slice $a=0,b=1$ take $H_2=\rho t^2$, so $h=-2\rho$. For the overlap calculation first invert $d$ and use
$$
 \widehat H(y,t)=d^{-1}H(dy,t-cy/3),\quad
 \widehat P_3=\frac J{27}y^3-\frac I3 y^2t+t^3,\quad
 \widehat H_2=\frac{\rho}{d}(t-cy/3)^2 .
$$
The scaling is an invertible change in the binary action, with the higher rows multiplied by $d$ to restore (2) of the linear trace. For the overlap slice remove the $yt,t^2$ coefficients by translating $y,t$ respectively by
$$
                         \frac{ch}{2Id},\qquad \frac h{6d}.
$$
Indeed the two new coefficients are $-2c\rho/(3d)-2I\,ch/(6Id)$ and $\rho/d+3h/(6d)$. The new quadratic and linear terms from these displayed inputs and $ft$ are
$$
               -\frac{d h}{2I}y^2,\qquad
               \frac1d\left(f+\frac{h^2}{4I}\right)t .            \tag{2}
$$
For the quadratic term use $J=3Ic-c^3$ and $3d=c^2-I$. For the linear term the correction is
$$
 -\frac{2c\rho}{3d}\frac{ch}{2Id}
 +\frac{2\rho}{d}\frac h{6d}
 -\frac I3\left(\frac{ch}{2Id}\right)^2
 +3\left(\frac h{6d}\right)^2=\frac{h^2}{4Id}.
$$
As in the anchor calculation discard the constant and the term in $y$. The induced change on the original pole product at the next degree is
$$
 f^{-r}h^{-s}\longmapsto
                   -\frac r{4I} f^{-r-1}h^{-s+2}.                 \tag{3}
$$
The right side is zero on the supported row if $s\le2$.

## Moving one higher factor

Use a row $x$ of the homogeneous gauge kernel at $\widehat P_3$ in degree $n$. Its original leading function (2) of the linear trace is $d\,x\widehat H_n$, where the row acts on the vector of monomial coefficients. Denote by $D_m$ the matrix whose rows are the [binary gauge outputs](singular-transition.md#the-binary-gauge-action) of degree $m$. For $e=1,2$ denote by $F_{m,e}$ the degree $m-e$ outputs obtained by first variation in $y^2,t$ respectively. Solve for rows $x_e$ by
$$
                x_e D_{n+e}^{\mathsf T}=-x F_{n+e,e}^{\mathsf T}.
                                                                    \tag{4}
$$
One can choose the entries on any invertible column minor of $D_{n+e}$ and set the other entries to zero. This equation makes the corrected function annihilate each positive column on the translated slice to first order in the indicated passive coefficient.

The part of the change linear in higher factors is
$$
 d h\left[
    x\left(\frac c{2Id}\partial_y+\frac1{6d}\partial_t\right)
                   \widehat H_{n+1}
       -\frac d{2I}x_1\widehat H_{n+1}
      \right]
       + f x_2\widehat H_{n+2}.                                   \tag{5}
$$
The first term translates the jet. The other two terms follow by substituting (2) into (4).

Here are the other possible changes at this order. Each translation starts with a Hessian factor and each positive gauge parameter starts with a higher factor. In fact the homogeneous family has independent translation and positive columns into the Hessian and higher coefficients respectively. A translation can change the cubic only through a quartic coefficient, and a positive column has zero cubic component at the homogeneous family. Thus the cubic and its invariant scalars change only in degree at least two. For the Hessian, a second translation applied to a quartic has degree at least three in deviations. The only further degree-two terms in the Hessian require a positive gauge parameter and add a higher factor. The positive columns cannot give a linear output $t$ in first variation of $f$ or $H_2$, since their degree is at least four and the variation drops it by at most two. For a higher jet the other degree-two terms contain two higher factors. Corrections to a gauge parameter acting on the homogeneous cubic are killed by the row $x$. These observations prove that at fixed $u$, terms omitted from (3) and (5) strictly **increase** $k$. The two-degree calculation is triangular in decreasing $u$ and then increasing $k$.

## Homogeneous overlap rows

We explain why evaluating the rational formulas on the three roots still supplies genuine rows of (1). Work at one split value of $J$ with $I=1$ as in the linear trace. In (4) use the same invertible minors at the three roots, since $\widehat P_3$ is the same there. The choices are rational in $I,J$ and homogeneous, since each column and each row of the binary matrix has a fixed weight shift. Complete the omitted, strictly triangular terms by the same formal gauge solution. This needs only finitely many other minors, which may likewise be chosen nonzero at the given normalized cubic by the full column rank there. Equivalently one can lift the overlap coefficient on this localization by the contraction of the gauge pairs. Different solutions of (4) differ by homogeneous rows at the target degree, which are free choices in lifting.

All denominators besides powers of $d$ and the two overlap units can thus be cleared by a homogeneous polynomial in $I,J$ nonzero at the chosen value. Powers of $d$ are cleared by powers of $27d^2\Delta=J^2-4I^3$, also nonzero there. Multiplication by these scalars acts diagonally through the first correction since invariant cubic scalars have no first-degree variation. This produces regular two-degree overlap classes before restriction to the support. To see the clearing directly on cochains, the paired translation coordinates of the slice have denominators given by the indicated minors, and their residues are expanded only through one order. The gauge contraction on the affine overlap identifies their classes with regular passive coefficients. Localization in the invariant cubic functions commutes with this contraction at the two degrees, since the functions act by closed multipliers there.

The same homogeneous multiplier applies to both components of (1). In the weights of the [trace formula](mixed-trace.md#rows-from-the-overlap), (3) contributes weight $-2$ on the new coefficient and each row in (5) changes the coefficient weight from $v+i$ to $v+i-2$ at retained index $i$. Indeed the normalized $y^2,t$ perturbation coefficients have weights two and zero. The translation coefficients have weights $-3,-2$, with the first derivative increasing the input index by one. This change of $-2$ exactly cancels the increase of $N$ by two in the dual column. Thus the two parts are sampled **together** by the same residue exponents. Evaluation is a combination of allowed rows by weighted homogeneity, and the clearing factor gives a common invertible scalar on the three roots. This also allows different products to be sampled together after expanding each separately.

## Coupled ranks

For each $(u,k)$ retain all target profiles left by the linear trace. The [calculation](mixed-trace-next.hpp) uses quotient coordinates from the right nullspace of its sampled rows. For every preceding profile attached to one of these targets the row includes all its $N=9$ columns and each target variation. It first eliminates the $N=9$ part, then takes the rank of the residual rows on the shared target columns. For a repeated degree $n$ changing to $n+e$, if $a,b$ are the respective source multiplicities, the product rule after dividing by the target multinomial coefficient gives $a/(b+1)$ times the sum over the $b+1$ possible target positions. The [generator](mixed-trace-next.py) uses the homogeneous polynomial recursion with $t=1$, checking its unvaried and Hessian columns against the independent monomial recursion and checking (4) for both perturbations.

The [replay](mixed-trace-next.log) gives the following dimensions. In each entry the added rank equals the displayed residual dimension.
$$
 \begin{array}{c|rrrrrrr|r}
 u\backslash k&2&3&4&5&6&7&8&\text{total}\\ \hline
 1&0&7&74&176&115&11&0&383\\
 2&10&386&1588&2153&1373&423&31&5964
 \end{array}
$$
In particular the matrix (1) has full target rank. This is a lower rank test on the whole matrix over the prime field, with (3) and (5) the diagonal blocks in the indicated triangular order. More explicitly, the linear trace already fills the first component. The additional rows used here cancel their first component within each source profile, and their residual diagonal blocks fill the second component modulo its linear rows. All these diagonal calculations use rational rows with invertible denominators at the selected points, so each full block rank lifts to characteristic zero. The omitted triangular terms do not affect full rank. The largest shared quotient has $2153$ coordinates and the largest linear profile has $1145$, keeping all accumulated products within unsigned 64-bit range.

Combine this with the preceding degrees of the linear trace and lift boundaries in the deviation filtration to obtain the assertion at the start. The next degree and the higher symbols, including the [quartic example](mixed-shear.md#character-computation), are separate tests.

Run with Python FLINT and C++20 from this directory.

```sh
build=$(mktemp -d)
c++ -std=c++20 -O3 mixed-trace.cpp -o "$build/trace"
python3 -IB mixed-trace.py > "$build/rows"
python3 -IB mixed-trace-next.py > "$build/variation"
"$build/trace" "$build/variation" < "$build/rows" | cmp - mixed-trace-next.log
```
