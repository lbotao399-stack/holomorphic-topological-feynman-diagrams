# A map-rank-one restriction allowing singular ternary cubics

Keep the [rank-one frame and support](one-cubic.md) and write $Q(z,y)=Q_3(y)+zQ_2(y)+z^2Q_1(y)$ as there. In projective three-space with coordinates $[z:y]$ impose that the three quadrics
$$
                             \partial_{y_i}Q,\qquad 1\le i\le3,
$$
cut out eight reduced points. Also require that the quartic invariant of $Q_3$ defined below be nonzero. On this affine cubic chart the supported relative cohomology vanishes whenever ordinary degree minus principal weight is odd. In particular it vanishes at $(15,20)$. The chart contains **every singular $Q_3$** with the eight-point property. The restriction here and the one for smooth $Q_3$ are separate. A statement on their union would require the overlap map in the preceding degree.

## Affine parameters

For a ternary cubic use the tensor of its third derivatives. Take four copies, assigning to copy $i$ the three column labels in $\{1,2,3,4\}\setminus\{i\}$ in increasing order. In each column contract its three entries in increasing row order by the inverse volume tensor. The resulting quartic is a relative invariant under changes of $y$. It vanishes for a cubic using at most two variables, so its nonvanishing gives three independent partials of $Q_3$. On this principal open the shear normalization of $Q_2$ in [the weighted calculation](one-cubic.md#coordinates-and-the-weighted-filtration) applies. It is important to perform the splitting on an affine base in $Q_3$ before restricting in the other parameters.

The eight-point condition is also principal. In the space of triples of quadrics the incidence of a projective common zero with dependent gradients has irreducible closed image of codimension one. At each point vanishing imposes three independent equations and dependence is one determinant on the remaining independent three by three derivative matrix. Projective projection gives a closed image and its generic fibre is finite, since a triple with a finite nonreduced intersection exists. For example use $X_0^2,X_1^2-X_3^2,X_2^2-X_3^2$. The image is therefore a hypersurface. Its complement consists exactly of reduced complete intersections of length eight by the Jacobian criterion and Bézout. Pull back its equation to the three partials. This open is invariant under the shear translations and the remaining frame group.

Any singular point of $Q_3$ gives a common zero at infinity. Independence of the three projective derivatives there requires rank two of the Hessian in the two local directions at infinity, so the singularity is an ordinary node. In suitable coordinates $(u,v,w)$ put the node at $[0:0:1]$. Then
$$
                             Q_3=uvw+g(u,v).
$$
The quartic contraction requires four occurrences of $w$ and each copy can supply at most one. Consequently its value is the same as on $uvw$, namely $24$ in this orientation. This proves the assertion about singular cubics.

## A finite Morse point

The common zeros at infinity are finite. Two general linear combinations of the three partials there have no common component, hence at most four intersection points. Thus at least four of the eight points are on $z=1$. Each is a nondegenerate critical point of $Q(1,y)$. The four horizontal partials of $R=x^2/2+Q(z,y)$ form a regular sequence by the dimension of the projective intersection. In particular all the division and low-order wedge arguments in [the rank-one calculation](one-cubic.md#linear-calculation-at-the-weighted-form) still apply. For the low $dx$ potentials one may also restrict first to $z=0$. A homogeneous linear or quadratic $P$ with $dP\wedge dQ_3=0$ would satisfy $P^3=cQ_3^{\deg P}$ by Euler's identity. The cubic is reduced, so this forces $P=0$. Remove a power of $z$ and repeat.

Use just one of the finite critical points with critical value $c$. Put $t=R-cz^3$. With $z\ne0$ scale $x$ by $z^{3/2}$ and $y$ by $z$, then take formal Morse coordinates in the four scaled variables. Writing $q=t/z^3$ the volume is $z^{9/2}J\,dz\,d^4u$ in the Morse variables $u$, where $J(0)\ne0$. The formal rotation average in [the critical-point test](../quadratic/common.md#volume-condition-at-a-critical-point) gives the density in $z,t$
$$
                       \rho=z^{-3/2}t J_0(t/z^3),\qquad J_0(0)\ne0 .
$$
The two components of a preserving divergence-free vector have a polynomial Hamiltonian $h(z,t)$ by division. They must satisfy $h_t\partial_z\rho-h_z\partial_t\rho=0$. Take a weighted homogeneous nonconstant term with lowest $t$ power $z^b t^m$, normalized to coefficient one. The coefficient of $z^{b-5/2}t^m$ is
$$
                              -(3m/2+b)J_0(0),
$$
which cannot vanish. The use of $z^{1/2}$ is harmless on the indicated open. Thus the vector kills $z,R$ and is a wedge boundary by horizontal division.

In the weighted frame there is now no exceptional column. The four translations in $y,z$ pair with independent quadratic $dz$ potentials. Independence follows from the three independent gradients and the absence of any preserving translation. Together with the $x$ translation this gives five translation residues. After removing the low $dx$ wedge pairs there are three constant and five first potential supports left. The remaining ordinary pairs have constant ranks by vector exactness and split on the affine cubic chart at each weight. Thus the adjoint page has only commuting variables with eight support shifts. Its parity is even. The finite signed-count filtration and the exactness of frame invariants prove the stated vanishing.

For an explicit point take
$$
          Q=uvw+z(u^2+v^2+w^2).
$$
The [replay](one-points.py) checks the three points at infinity, the origin in the finite chart and the four finite triples of signed twos with product $-8$. Their Jacobian minors in the chosen charts are $-2,2,-2,8,-32,-32,-32,-32$. It also checks the quartic contraction.

Run `python3 -IB one-points.py | cmp - one-points.log` here.
