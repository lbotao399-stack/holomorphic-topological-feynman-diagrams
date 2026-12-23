# The two physical insertions on a regular pencil

Use the [regular rational pencil](comparison.md) with simultaneous support at $f=A=0$. There is a vanishing statement for the full absolute group involving the lower equations. Let $U,V$ be the two evolutionary derivations of [the physical pencil calculation](../origin/physical-pencil.md#transferring-the-previous-two-equations), so that
$$
         QU+UQ=0,\qquad QV+VQ=-U^2 .
$$
They increase the cochain degrees by three and five and principal weights by ten and twenty. They are odd, and extend to the supported row and the indicated open. If supported cochains $a,b$ obey
$$
              Qa=0,\qquad Qb=-Ua,
$$
then **the absolute class of $Ub+Va$ on this open is zero**. Here $a,b$ can include all linear fields. The same assertion holds after projection to any number of linear frame primitives. It suffices for the cochains to have been lifted to simultaneous support on the open itself.

For an actual order-seven application this requires compatibility with the two preceding equations on the same support. In particular the known lift to $f=0$ alone does not give this result for arbitrary classes coming from $f=A=0$. We describe the comparison needed to distinguish the two assertions.

## A test without frame ghosts

Fix an arbitrary point $H_*=dQ_*\wedge dR_*$ of the regular open. Take the completion at this test field with all vectors zero and other form jets zero. Keep the Laurent support in $f,A$. In addition to the ten passive and shift coordinates of [the regular calculation](comparison.md#a-nonlinear-map) there are now variations of the quadratic coefficient itself modulo the linear-field orbit. The completed absolute cohomology with this support has just one parity. Parity counts exterior vector letters plus support degree.

Indeed the linearized complex is given by the adjoint action of $H_*$. The normal part of the quadratic coefficient pairs with the independent order-four vector equations. The tangent directions along the orbit pair with the linear-field ghosts since the order-one vector kernel is zero. The remaining three directions in the quadratic coefficient are even. By [the adjoint calculation](adjoint.md) no other vector survives. On the supported row the forty normal pairs and five translation pairs keep their classes of the form $\xi/c$, for odd $\xi$ and supported even $c$. There are fifty support coordinates in all. Hence the parity is $45+50=1$ modulo two. All passive entries are even, including the five passive first-form poles.

One can also perform this calculation on formal coordinates. In the substitution (2) of [the regular comparison](comparison.md#a-nonlinear-map), restrict the quadratic base to a formal transverse slice to the linear orbit at $H_*$. Set the linear field to zero, leave all passive slots and keep the five translations $\tau$. The differential of the shift $s$ is $\tau$ and the remaining coordinates are closed. This is a chain map by direct differentiation. On the ordinary completed generators the linear map is surjective with acyclic kernel. Choose the ten ambient support coordinates identifying the first variation of $(s,B_1)$, where $B_1$ denotes the five passive first forms. Use these coordinates and their translation pairings on both sides, including a choice of passive linear combinations. The forty other support coordinates agree to first order with the forty exact normal coordinates. Filtering by signed degree in deviations gives the same forty-coordinate Čech descent as in the regular comparison. No lower filtration term occurs since $H_*\wedge H_*=0$.

For convergence one can use formal completed coefficients and the completion of the Laurent row by signed count. At fixed principal weight minus three times cochain degree, the pole excess, higher jets and vector count are bounded by the $P-3d$ estimate of that comparison. This difference is compatible with centering $H$ because its cost is zero. In the formal slice the same estimate applies to $s,B_1$ and higher passive slots. Thus convergence in the deviation count in each of these rows allows no unbounded Laurent orders. The linear comparison therefore suffices, and the remaining cohomology has the five translation residues with their ten support shifts, still of odd parity.

## Detection of every absolute coefficient

The [moving frame operation](../frame-insertion.md#projection-to-a-group-degree) applies to these supports. Use the full group $SL_5$ and retain all degrees of its scalar exterior cohomology, taking separate projections if a degree has multiplicity. Extend the operation to the localized complex before completing at a fixed point. The two support spaces transform linearly, and the invariant open is preserved. One may use the frame coaction on the explicit regular comparison itself. The substitution is equivariant and changing the frame adds the group Maurer form to the linear slot. The passive and translation entries transform tensorially.

In the regular comparison every class is a sum of invariant passive coefficients multiplied by linear primitives and the translation residue. To see detection, pull the group component of a prescribed exterior monomial to the left and complete the jet coefficient at $H_*$. The term in which every primitive has gone into the group gives exactly the selected invariant passive coefficient on the slice. All terms retaining some linear primitive in the jet coefficient map to zero there since the slice sets the linear field to zero. Equivalently apply the frame substitution and then set the jet linear field to zero. This reads the scalar exterior coefficients in the group cohomology. A regular passive coefficient vanishing on the slices at all $H_*$ is zero, by evaluation in its finite pole and polynomial bundles on the smooth base. These tests therefore detect the full absolute class, including the positive linear primitives absent in the relative calculation.

The frame operation commutes with $U,V$ on the jet coefficient, ordering the group forms on the right. The variations defining the two evolutionary derivations are equivariant and independent of the shift by a linear vector, by [the varied-vertex argument](../frame-insertion.md#projection-to-a-group-degree). They prolong by spatial derivatives, which commute with a spatially constant frame. The conclusion extends to the augmented support complexes by the quotient rule. On completion at $H_*$ a derivation decreases the ordinary deviation count by at most one, and an individual application increases the pole order by at most one. It is continuous on the rows used here. No preservation of the chosen slice by either derivation is needed.

## The two-step equation

Apply a fixed frame projection to the three cochains and complete as above. Write $a,b$ again for the projected cochains. They have the same parity on each homogeneous summand. If this is odd, the closed output $Ub+Va$ is even and hence exact by the one-parity calculation. If it is even, write $a=Qe$. Then
$$
          Q(b-Ue)=0,\qquad
          Ub+Va=U(b-Ue)-QVe .
$$
The first expression $b-Ue$ has even parity and is therefore itself exact. The second expression is exact by $QU+UQ=0$. Detection proves the assertion simultaneously for every group coefficient. In the physical degrees $(18-h,35)$ and $(20-h,45)$ after projection by any odd frame degree $h$, the second case applies since parity equals degree minus principal weight modulo two.

## Why forgetting first-form support loses the test

In the formal scalar comparison the ten support coordinates can instead be taken to be the two linear scalar coefficients $u,v$ before quotienting by translations. The scalar $X$ is affine and $F=dU_0\wedge dV_0$ for two scalar potentials $U_0,V_0$. On the slice use the ordinary linear coefficients after the spatial shift. They are coordinates by the invertible first variation in the regular comparison. The support $f=0$ alone then pulls back to $u\wedge v=0$.

The map from the origin support in these ten variables to the latter support has zero image on the translation residue. In fact the punctured rank-one cone is smooth of codimension four and the affine cone is cut out set-theoretically by seven equations. For the latter assertion choose seven linear combinations of the ten minors whose common projective kernel misses the Grassmannian of decomposable two-forms. This is possible since a projective plane and a six-dimensional variety in projective nine-space have dimension sum eight. The equations thus detect every possible nonzero value of $u\wedge v$. In the characteristic-zero completed scalar ring a seven-coordinate augmented Čech model therefore suffices. The horizontal differential adds one of five translation letters. The sum of translation count and Čech degree on this target cannot exceed twelve, whereas on the source the top translation residue has count $5+10=15$. The map preserves this auxiliary count in cohomology. Passive coefficients contribute count zero. This explains why the original simultaneous-support comparison cannot be replaced by the existing lift to constant-form support alone.
