# Transport of the two free currents in the scalar equation

Consider four spinors at determinant nine and zero vector arguments. In the [resolution with two copies of the cycles](../higher/cycles.md#a-resolution-with-two-copies-of-the-cycles) take the filtration by number of second-copy cycles. The statement below is on the transport page of an individual layer.

Write $D,C_4$ for the two free closed currents in that copy and $s,r$ for their counts. The remaining coefficient is the no-cycle gauge cohomology of degree
$$
                           Q=18-2s-4r
$$
with the four spinor arguments included as coefficients. In degree zero of point transport at spatial determinant nine the following assertions hold.

* Every layer with $r\ge1$ vanishes, allowing arbitrary derivatives on both currents.
* For $r=0,\ s\ge2$ the only possible spinor orders on the associated symbol calculation are 26 and 27.

The assertions do not assume that transport on a quotient of the current jets splits. Nor do they separately remove an inhomogeneous term coming from an earlier layer.

## Separating the active factors

Eliminate one unrestricted spinor momentum by parts. Vector transport at the point acts on the remaining spinor jets as on scalar arguments, since the undifferentiated transport of the full integrand integrates to zero. The gauge differential includes the three positive shifts of spinor momentum. Use the shifted exterior copy and the independent symmetric copy of the cycle complex, with Koszul differential given by the difference of the two multiplications. This is the split diagonal resolution before taking gauge cohomology. The positive spinor shifts act by the product rule with respect to cycles. The integrated comparison here requires no translation splitting on open paths, since one spinor is unrestricted and its momentum has already been eliminated. All constructions at the point commute with transport.

In the associated layer take gauge cohomology. The second copy gives the genuine jets of $D,C_4$. On the remaining coefficient filter by its own spatial derivative degree. Nonlinear vector actions decrease this degree, and the currents retain their full Lie derivative. Thus a nonzero transport invariant requires one with just linear action on the remaining coefficient. To bound its linear types filter that coefficient further by spinor order $l$. The order-preserving gauge differential is positive splitting and the exterior-copy multiplication. Hence the [no-cycle bounds](cap.md) apply with a further tensor product by three symmetric powers of $E$, the five-dimensional first-jet space. The full linear types are subquotients of those tensor products. Complete reducibility at fixed weight suffices.

Let $\mu$ be the no-cycle spatial partition before those three powers. Necessarily $\mu_1\le9$. We may therefore use an independent passive tensor of type $\mu$ and three covectors representing the three powers. All passive factors transform by the Jacobian alone. This is valid for arbitrary invariant coefficients, by taking the linear projections on the passive tensor before substitution. The spatial degree of the coefficient including the three powers is $|\mu|+l$.

## One kind of current

When $s=0$ write $C_4=\iota_Y\Omega$ using the fixed volume $\Omega$ and a divergence-free vector $Y$. Straighten $Y$ on $Y(0)\ne0$ in volume coordinates. Indeed in straightened coordinates the volume density is independent of the coordinate along $Y$, so a change in a transverse coordinate makes the density one. This is a formal construction on each finite jet. Only undifferentiated $C_4$ remains. The three symmetric powers contribute at most three horizontal strips. Pieri interlacing with the final five-row rectangle requires
$$
                \mu_2+r\ge9 .
$$
For $r\ge2$ we have $Q\le10$ and $2(9-r)>Q$, contradicting the first bound. At $r=1$ the second bound gives $|\mu|\le15$, also impossible since $\mu_2\ge8$.

With $r=0$ use [volume-preserving Darboux coordinates](../../isotropy.md#the-stabilizer-of-a-constant-form) on the rank-four locus of $D$. Then $\mu_2+s\ge9$. For $s\ge2$ this gives $\mu_2\ge Q/2$ with $Q\le14$. Thus $|\mu|=Q+i$ with $i=0,1$, and
$$
                 45=|\mu|+l+2s,\qquad l=27-i .
$$
In both arguments point invariance integrates to invariance under the connected finite-jet changes of coordinates. Polynomiality extends vanishing from the open set.

## A plane transverse to the three momenta

Now $s,r>0$. Then $Q\le12$ and $\mu_1+\mu_2\le Q$. Take $D$ constant of rank four as above. The common annihilator of the three covectors is generically a plane $H$ on which $D$ is nondegenerate. Choose a symplectic horizontal four-plane containing $H$, with the other two horizontal directions in its symplectic complement. Write $y$ for the four horizontal coordinates, $z$ for the fifth along the kernel. Each covector has zero component in $H$.

Under scaling the two directions of $H$ a nonzero monomial needs weight eighteen. The passive tensor contributes at most $\mu_1+\mu_2$, by the weight bound for a Schur module. The $s$ constant forms contribute at most $2s$, and writing each $C_4$ as $\iota_Y\Omega$ contributes $2r$ from the volumes. These are counts of components before fixing the nonzero entries of the constant form. In particular the remaining vector jets must carry weight at least
$$
                  18-Q-2s-2r=2r .                              \tag{1}
$$

Polarize the $r$ copies of $Y$. In slot $i$ use an exponential with horizontal momentum $p_i$, vertical momentum $u_i\ne0$, horizontal vector $v_i$ and vertical component $-p_i(v_i)/u_i$. These tests detect every finite divergence-free jet functional. In one slot the polynomial symbols vanishing on the transverse hyperplanes are multiples of the momentum covector, by the identities of their two-by-two minors and coprimality of the momentum coordinates. These are precisely divergence relations. Independence of the slots gives the polarized assertion.

Write $P$ for the restricted symbol. It is polynomial in the components of $p_i$, with rational coefficients in the $u_i$, and multilinear in the $v_i$. In a component with $t$ of the $v_i$ in $H$ and all others in the complementary horizontal plane, let $d$ be the total degree in the two momentum components on $H$. The substitution for the vertical polarization preserves the weight, so (1) becomes $d-t\ge 2r$.

## Stabilizer equations

Use tangent fields of order at least two preserving $D$ and the volume. They act trivially on all passive factors. For $x,y'$ the two coordinates on $H$ let $\partial_{i,1},\partial_{i,2}$ differentiate the corresponding two momentum components. A vertical shear $x^a(y')^b\partial_z$ acts on the horizontal part of the vector by $x^a(y')^b\partial_z Y^{\rm hor}$. Thus
$$
    \sum_{\substack{i=1,\ldots,r\\\text{vector slots}}}
            u_i \partial_{i,1}^{a}\partial_{i,2}^{b} P=0,
                         \qquad a+b\ge2 .                        \tag{2}
$$
For distinct basis directions $j,k$ of $H$ use the Hamiltonian field with component $(y^j)^2$ in direction $k$. The bracket with $Y$ gives
$$
 \sum_{\substack{i=1,\ldots,r\\\text{vector slots}}}
  \left[
       p_{i,k}\partial_{i,j}^2P
         -2 v_i^j \partial_{i,j} P(v_i\leftarrow (e_k)^a)
  \right]=0 .                                                  \tag{3}
$$
Here $(e_k)^a$ is the $k$th coordinate vector in the indicated slot, with $a$ its vector index. The direction labels $j,k$ are fixed. The two terms are transport of the exponential and differentiation of the Hamiltonian field, respectively. The vertical component is still determined by divergence at the same nonzero frequency. These equations preserve the set of slots polarized in $H$. In (3) each input group of degree $d$ maps to degree $d-1$.

## Finite bound

For generic $u_i$ the pure equations in either direction of orders $2,\ldots,r+1$ have maximal polynomial degree $n=r(r+1)/2$. Indeed the symbols in one direction, with variables $z_i$, form a regular sequence. At a common zero group the nonzero $z_i$ by their distinct values. Using as many consecutive equations as groups gives a Vandermonde matrix times their nonzero squares. Hence the sum of $u_i$ in each group must vanish, impossible for generic $u_i$. This gives the complete intersection Hilbert series
$$
                \prod_{\substack{j=1,\ldots,r\\\text{degrees}}}
                              (1+z+\cdots+z^j)
$$
by the successive nonzero-divisor sequences. The dual space under differentiation gives the required solutions.

The [calculation](plane.py) in divided powers first imposes these pure systems independently, then the mixed equations (2) through order $r+1$. It uses the first $r$ entries of $(1,3,11,41)$ at primes 1009 and 997. Each pure kernel is checked against the displayed Hilbert polynomial. All differentiated kernel columns are verified after expansion. For (3) split by the first momentum degree minus the number of first-direction polarizations. The replacement term changes both numbers by one. In the differentiated direction use the coordinates of the pure kernel, leaving the multiplication direction unrestricted.

| $r$ | Largest $d$ after (2) in the test | Bound on $d-t$ after (3) | Columns at tested degrees in (3) |
|---:|---:|---:|---|
| 1 | 1 | 1 | none |
| 2 | 3 | 2 | 4 |
| 3 | 6 | 4 | 22, 7, 14 |
| 4 | 10 | 6 | 222, 121, 242, 48, 96, 192, 11, 22, 44, 88 |

The [joint kernels](plane.log) above the bounds are zero. In each case only the first $t$ slots need be tested in $H$, since permuting the independent frequencies gives the other generic statements. A full column rank after imposing successive equations over the prime field is full column rank of the original stacked system there. Its nonzero minor is nonzero for generic frequencies in characteristic zero. In particular this argument does not lift a basis of a modular kernel to characteristic zero. The bounds are all strictly less than $2r$. This contradicts (1) and proves the mixed-current assertion.

~~~sh
python3 -IB plane.py | cmp - plane.log
python3 -IB plane.py 997 | sed '1s/997/1009/' | cmp - plane.log
~~~
