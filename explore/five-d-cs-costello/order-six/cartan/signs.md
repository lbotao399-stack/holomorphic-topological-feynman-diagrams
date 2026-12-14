# Exact signs on the 2,530 oriented sixth-order disks

Use the [original disk formula](../planar/triangle/README.md#disk-formula)
with corner 1 moving away from corner 0. The following is a complete
classification **before any integration**. A fixed sign is strict
at every positive setting of the eighteen lengths. Both signs
means the density takes strictly positive and strictly negative
values on the positive orthant.

| Support | Positive | Negative | Both signs | Identically zero |
|---|---:|---:|---:|---:|
| No separating triangle | 14 | 15 | 23 | 0 |
| Supported cut enclosing one vertex | 8 | 23 | 0 | 0 |
| Supported cut enclosing three vertices | 0 | 2 | 0 | 0 |
| Supported cut enclosing five vertices | 3 | 9 | 0 | 0 |
| Excluded by the [support theorem](../planar/triangle/disk_support.md) | 0 | 0 | 0 | 2433 |
| **Total** | **25** | **49** | **23** | **2433** |

The 74 fixed signs also hold for their individual full periods.
The [negative subtotal of the 45 disks with cuts](height_upper.md)
and [positive subtotal of the three fan disks](fan_bounds.md)
allow cancellation within those two sets. The 23 changes of
sign alone do not determine their full periods or the total sum.
Changing to a [centroid representative](../planar/triangle/moving_sign.md)
changes the pointwise problem.

## Disks without cuts

The left column uses the [trivalent dictionary](disk_map.md).
The last column uses the [strict sign-reversing rays](../planar/triangle/moving_sign.md).
The middle columns use the indicated proofs.

| Class | Positive | Negative | Both signs | Fixed signs |
|---:|---|---|---|---|
|647|1724|1009, 1548|988, 1677, 1722|[Endpoint](offset.md), [apex](shift_apex.md)|
|648|1022, 1101|2065, 2185|983, 1120|[Replaced edge](patch.md)|
|680| | |1095, 1600, 1620| |
|794|1603|2064|1593|[Quartic](quartic.md)|
|800|2123|1552|1532|[Two poles](internal_pair.md)|
|802|1015|2159|1069|[Quartic](quartic.md)|
|823| | |1004, 1621, 1627| |
|1095|596, 1017|542, 1709|1333, 1783|[Terminal cubic](terminal.md)|
|1099|539, 2033|611| |[Fan](fan.md)|
|1196| |1082|1151, 1213|[Two chains](twin.md)|
|1903|555, 1139|575, 1543|1093, 1815|[Replaced edge](patch.md), [end correction](patch_end.md)|
|1905|581, 1102|551, 1601|1126, 1835|[Endpoint](offset.md), [chain start](last_pole.md)|
|2135| | |1153| |

## Why no supported cut can change sign

The [cut identity](../planar/triangle/disk_support.md#one-separating-triangle)
gives two odd elementary pieces, each of size one, three or five.
Write $W_i,W_o$ for the inner and outer columns of signed Pfaffian
minors on the respective fixed-position shapes. Write $M_i$ for
the inner grounded matrix and $L_1$ for the inner harmonic column
to corner 1 of the cut. If $\xi$ represents the velocity
$P_1-P_0$ by coefficients summing to zero on the three cut
vertices, the only possible zeros are those of
$$
                 (W_i^t M_i L_1)(\xi^t W_o).                 \tag{1}
$$
Here outer weights include the positive effective transfers of
the inner network. The remaining factors in the identity are
regular and nonzero on the positive orthant. Indeed all faces
are nondegenerate by the positive harmonic embedding, so the
position rows have full rank by propagation across triangles.
The change of lengths adds the effective weights on the cut,
and the positive relative scale supplies the missing dilation.
The same computation works if a cut edge is exterior, with
that edge simply absent from the grounded outer matrix.

For either piece the [height calculation](../planar/triangle/rooted_chains.md#odd-pieces-without-a-designated-interior-root)
gives $W$ parallel to the height $h$ of the actual edge stresses,
with zero heights on the corners. Choose the common sign of
$h$ so its continuous affine interpolation on the faces is
concave. Indeed the jumps in normal derivative across edges have
a common strict sign by positivity of the weights. Along a line
crossing edges transversely the slopes strictly decrease at
each crossing, and concavity extends to arbitrary lines by
continuity. Every interior height is strictly positive since
the function is nonnegative, concave and nonconstant. Therefore
$h_i^t M_i L_1>0$ by the positive incident weights at corner 1.

The cut is a face of the outer piece. Its affine height plane
has value zero at corner 1 and strictly positive value at corner
0. To see strictness take a generic segment from inside the face
to corner 0. It crosses at least one edge transversely before
reaching the corner, since 0 lies off the face. The plane
therefore lies strictly above the endpoint height zero.
Evaluating the affine difference with $\xi$ gives
$\xi^t h_o<0$. Thus (1) cannot vanish provided both odd
columns are nonzero everywhere.

### The odd columns at positive weights

For one vertex the Pfaffian minor is empty and equals one.
For three vertices the only elementary disk is the octahedron.
Number its interior vertices opposite the three exterior
vertices. Let $M$ be the grounded matrix and $B$ the matrix of
weights to the three corners. Then $B$ has zero diagonal and
strictly positive off-diagonal entries. The harmonic matrix
$Y=M^{-1}B$ has every principal minor nonzero. Its entries
are positive, $\det B>0$, and $Y^{-1}=B^{-1}M$ has negative
diagonal by the negative diagonal and positive off-diagonal
entries of $B^{-1}$. This proves the claim for the remaining
two-row minors as well.

At fixed planar positions the variations $dM$ form a
three-dimensional linear space containing $M$. The dimension
follows from the six independent position rows on nine
lengths and injectivity, since $dB=dM\,Y$ recovers all other
variations. If all three Pfaffian minors vanished, the curvature
on the two shape directions would vanish. With the radial
direction already in the kernel this means all
$M^{-1/2}dM\,M^{-1/2}$ commute. Three independent commuting
symmetric three by three matrices span the full diagonal
space in a common orthonormal basis. Therefore some $dM$
is rank one, say $r r^t$. But the missing opposite spokes
force $r_j(Y^t r)_j=0$ for all $j$. Restricting to the nonzero
entries of $r$ contradicts the corresponding invertible
principal minor. This proves strict nonvanishing.

For five vertices all twelve elementary disks have dual graph
one of the [three five-loop quotients](height.md#polynomial-factorization).
The [replay](signs.py) checks this by actual isomorphisms to
the dual graphs after contracting the one-vertex fillings in
classes 97, 204 and 232. The respective counts are 3, 6, 3,
with 1035, 948, 912 cotrees. The three degree-two vertices are
the exterior slots, up to permutation. As in the
[change of cycle basis](disk_map.md#matching-forms-with-their-signs),
the dual currents are the edge differences of the harmonic
positions up to an invertible linear change of the two
components. The two full holomorphic blocks give the position
volume, so simultaneous vanishing of the five signed minors
is invariant under this identification.

In the notation of the quotient calculation the fifteen
contractions of the minor column are a common nonzero factor
times
$$
                 W Z_e,\qquad Z_e=[J_e,A_{\mathrm{tail}(e)}].
$$
Here the scalar polynomial $W$ of that calculation has nonzero
coefficients all of one sign on each quotient. Also the $Z_e$
cannot vanish simultaneously. Indeed $A_v-A_w=t_e J_e$ for
oriented dual edge $vw$, so either endpoint can be used in
the bracket. At a degree-three vertex the three corresponding
planar differences span the plane. Vanishing of all brackets
would force $A_v=0$ at each such vertex. There are adjacent
degree-three vertices, contradicting the nonzero current
on their connecting edge. Thus the minor column cannot vanish.
This finishes the proof of (1) at every positive setting.

### The 45 orientations

It now suffices to test each orientation at unit lengths. These
are the resulting strict signs on the original eighteen variables.

| Sign | Disks with a cut |
|---|---|
| Positive | 486, 505, 549, 568, 661, 873, 1073, 1508, 2002, 2057, 2263 |
| Negative | 489, 500, 590, 592, 663, 766, 947, 954, 957, 989, 1000, 1001, 1054, 1055, 1147, 1150, 1230, 1232, 1242, 1384, 1385, 1466, 1468, 1533, 1588, 1691, 1718, 1751, 1756, 1782, 2116, 2150, 2151, 2230 |

These agree with the [integrated pair tests](disk_split.md),
[three against three](three_cut.md), [exact disk 1385](disk_map.md)
and [remaining cuts](height.md). The [receipt](signs.json)
lists $8\pi^3 U^{15/2}$ times each original cut density at ones
with $U$ the grounded determinant. It also checks the partition,
the first orientation controls of every fixed elementary proof,
and both endpoints of all 23 sign-changing rays.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B signs.py | cmp - signs.json
~~~
