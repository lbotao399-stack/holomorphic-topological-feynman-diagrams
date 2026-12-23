# A fourth root test for the frame degree seven

On the [affine mixed charts](mixed-simple.md#affine-comparison-on-1), with support as in [the common lift](cone.md), consider the scalar calculation after removing a subset of the three closed frame generators of degrees $5,7,9$. Write $h_0$ for the degree of the subset. In ordinary degree $D$ and principal weight $5T$, this calculation has zero cohomology unless
$$
                       7T-5(D-h_0-16)=0\pmod4 .              \tag{1}
$$
Here the scalar calculation adjoins $e_3$ to the relative complex. In the quotient by relative cochains use this assertion on **nonempty** subsets. The test holds also on the intersections of the charts.

Indeed, use the finite filtration and five translation residues of the [three-pole computation](mixed-two.md#keeping-all-jets-and-the-three-passive-poles). To read a character on its linear page, use supplementary spatial weights
$$
                    (3,3,0,2,6)\qquad\text{on }(x^1,x^2,y,t,z).
$$
These supplementary weights are needed only modulo four. The volume weight is $14$. Subtract seven on form letters and five per ordinary degree, giving total $7T-5D$ by the same determinant compensation. The first jet has weight zero and the intrinsic cubic coefficients have weights $-6,-4,-2,0$. The weights of $I,J$ are $-4,-6$, respectively. Thus all normalizations using $\alpha I^3+\beta J^2=1$ and its shear slice are homogeneous modulo four.

The determinant-one element
$$
  (x^1,x^2,y,t,z)\longmapsto(-\mathrm i x^1,\mathrm i x^2,y,-t,-z)
$$
preserves these slices. Its action on the even scalar symbols remaining on the linear page is multiplication by $\mathrm i$ to the supplementary weight of the symbol. Here is a check including the use of the $x$ directions. A linear form cycle at $dz\wedge d(q+zy+P_3)$ reduces by horizontal division to a potential with the common $dz$ factor. Given a potential term divisible by $x^1,x^2$ or $z$, use a vector with the corresponding $x$ or $y$ component equal to the quotient and correct divergence by integration in $t$. Its action on $q+zy$ removes the term. The error from $P_3$ has higher ordinary Taylor order at fixed original spatial weight, so this reduction terminates. Thus higher even classes are represented by binary potentials. The extra even class in the rotation-basic comparison uses $dy\wedge dt$. The passive constant and transverse Hessian use the same binary coordinates. The element acts on these representatives by the phase of the displayed spatial weights because the additional reflection of $x^2$ fixes them. The subtracted weight of a degree-one form is twelve, invisible to this phase. For example the coefficient of $y^j t^{n-j}$ in a binary potential has phase $(-1)^{n-j+1}$. Since the reduction is a surjection onto linear cohomology, taking relations preserves the character. In choosing lifts and the supported splittings one may average under the remaining finite action. In particular binary representatives at constant and quadratic order are understood modulo the translation directions, and at cubic order modulo the two slice directions.

A paired supported residue is invariant. Its weight including the support shift is $-10$ for a translation residue and zero for a vector-over-equation residue, since the differential preserves the spatial weight and increases the degree by one. The three passive shifts contribute $-15$. The absolute scalar group is computed by adjoining $e_3$ and keeping the kernel of the rotation curvature square with this factor, by [surjectivity](mixed-two.md#the-absolute-obstruction). This uses another $-15$. Both $e_3$ and the frame generators are invariant, as are their corrected representatives from the invariant traces. Thus the condition for the remaining symbol to be invariant is exactly (1). All finite frame invariants are exact, and the supplementary weights are used on the already finite linear calculation.

At $D=T+11$ condition (1) reads
$$
                        2T+25+5h_0=0\pmod4 .
$$
For odd $T$, $h_0=7$ fails, while $5,9,21$ pass. In particular both lower inputs have zero degree-seven component on the two affine charts **and on the overlap**. For the obstruction in ordinary degree $T+12$ and Čech degree one, use $D=T+11$ on the overlap. Thus the same test also excludes its degree-seven Čech contribution.
