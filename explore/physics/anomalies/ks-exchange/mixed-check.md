# Two transverse vectors and two gauge letters

This is an independent check of the lower mixed coefficients in the
[propagating sector](README.md). Use the four ordered external labels
$(u,k),(v,l),(X,p),(Y,q)$, with $u,v$ vector polarizations, $X,Y$ gauge
colours, $k+l+p+q=0$ and $u(k)=v(l)=0$. Set
$$
 a=u(p),\quad b=u(q),\quad c=v(p),\quad d=v(q),\quad
 D=\det(k,p,q)=\det(k,l,p).
$$
Thus $u(l)=-a-b$ and $v(k)=-c-d$. Divide all expressions below by
the common gauge tensor $\kappa(X,Y)$ in the sense of extracting
its coefficient. This assumes
$\operatorname{Tr}_{\rm ad}(\operatorname{ad}X\operatorname{ad}Y)=
C_A\kappa(X,Y)$, which holds for the simple algebra in question.
The constants $H,\rho,N$ are the disk, closed edge and geometric
loop normalization of the exchange calculation.

Use $B\det(u,v,w)$ for the polarized primary sphere on ordered
vectors with incoming momenta $k,l,r=-k-l$. At the next order
allow the polarized sphere
$$
 T\,u(l)v(r)w(k).
$$
The latter is alternating on conserved transverse inputs. Both
constants specify polarized vertices, so the corresponding cubic
actions include the usual $1/3!$.

## Inventory

With $L$ graph cycles, $d_0$ disks and $v_0$ sphere vertices, the
two external closed letters give
$2c_0=d_0+3v_0-2$ closed edge ends. The order of an uncorrected
diagram is $n=L+(d_0+v_0+2)/2$. Replacing a primary sphere by
the correction raises the order by one. At $n=2$ the only diagrams
are a pair of disks on an open edge and a sphere and disk on a
closed edge. At $n=3$ an uncorrected tree would require four
interaction vertices. A one-loop box has $d_0+v_0=2$. A sphere
in a box would need two closed edges and an external vector,
so one sphere and one disk cannot occur since they would have
only one closed edge. Two spheres and no disk would disconnect
the sectors. At two cycles no vertex is available to receive a
vector. This leaves the box with two external vector disks and
the tree with the corrected sphere.

## Ordered trees

Use external slots $0,1,2,3$ and edge slots $4,5$ in tail-head
order. At a disk the first slot is the vector and its factor is
$H$ times the second open momentum minus the first, evaluated by
the vector. In words $[0,2,4][1,3,5]$ and $[0,3,4][1,2,5]$ the
signs are $-,+$. The open-edge contributions are
$-4H^2ad$ and $+4H^2bc$. The remaining words
$[0,1,4][5,2,3]$ have positive sign. In these words the closed
edge is oriented from sphere to disk with current $y=k+l=-p-q$.
Identifying the ordered alternating tensor with the cross product
in a unit-volume frame, the sphere receives $\rho H(q-p)\times y$.
The primary and corrected trees therefore contribute, respectively,
$$
 \rho B H(u\times v)\cdot((q-p)\times y)=2\rho B H(ad-bc),
 \qquad
 \rho T H\,u(l)v(-y)\det(q-p,y,k)=-2\rho T H(a+b)(c+d)D.
$$
There is one labelling per indicated partition after the tree
symmetry divisor. The order-two cancellation fixes $B=2H/\rho$.

## Box

Direct the edges $i\to i+1$ cyclically and order the vertex flags
external, incoming, outgoing. The word sign is minus for the
identity assignment. The kernel is $-D/6$. Under each of the
24 assignments the two signs change together. The remaining
colour contraction is the quadratic adjoint trace. At a vector
vertex $i$ the derivative evaluates the negative sum of the
currents before and after it.

For assigned momenta $p_0,\ldots,p_3$ in cyclic order, put
$s_i=\sum_{j=0}^i p_j$. For normalized edge times $x_i$ the
current on edge $i$ equals
$s_i-\sum_j x_j s_j$ by conservation and the cycle law. Average
the two derivative factors together over the simplex using
$\mathbb E(x_i x_j)=(1+\delta_{ij})/20$. The table gives **five
times** the resulting mean with $H^2$ omitted. Display one start
per cyclic order.

| Order | $ac$ | $ad$ | $bc$ | $bd$ |
|---|---:|---:|---:|---:|
| 0123 | −2 | −1 | −5 | −2 |
| 0132 | −2 | −5 | −1 | −2 |
| 0213 | −1 | 1 | 1 | −1 |
| 0231 | −2 | −5 | −1 | −2 |
| 0312 | −1 | 1 | 1 | −1 |
| 0321 | −2 | −1 | −5 | −2 |

Including four starts, divisor eight and the kernel factor gives
$$
 \frac{4 N H^2 C_A D}{8\cdot 6\cdot5}
  (-10)(a+b)(c+d)=-\frac{N H^2 C_A}{6}(a+b)(c+d)D.
$$
Adding the corrected sphere tree fixes
$$
 T=-\frac{N H C_A}{12\rho}.
$$
For $\mathfrak{so}_8$ with defining trace $C_A=6$.
This is a mixed-sector correction and cannot enter the third-order
four-open result.

Run `python -B mixed_check.py` with SymPy to verify the two tree
identities and all 24 box assignments. The calculation uses
$(k,p,q)$ as the reference frame with free $a,b,c,d$.
All formulas extend to singular frames by polynomiality and
density of the full-rank transverse configurations.
