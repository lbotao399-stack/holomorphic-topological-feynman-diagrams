# The fourth-order heat insertion on a general normal jet

Use the [planar bracket](README.md) at unit coupling. For the traceless endomorphism $M$ of the three normal directions put $d=-\operatorname{tr}(M^2)/2$ and $V=(\operatorname{tr}(M^3))^2$. With four balanced planar momenta let $x=[01],\,y=[12],\,z=[20]$ be their pair determinants. For the three cyclic choices of $(x,y,z)$ write
$$
 j_{mn}=\sum_{\substack{(x,y,z)\\\mathrm{cyclic}}}x^m(y-z)^n,
 \qquad J_{mn}=j_{mn}+j_{nm}.
$$
On the three vector waves $u_i=(p_{iz},-p_{iw})$, $i=0,1,2$, and the unit planar two-form at $p_3$, the marked heat term is
$$
 1024\cdot24^3\pi^{10}\mathcal O'_2(I)J
 =-\operatorname{tr}(M^2)V
 \left(\frac{6200209}{91662070500}J_{19}
       +\frac{323}{1351350}J_{37}\right).
 \tag{1}
$$
The normal slots here are on the diagonal with the Taylor divisor $8!$. Subscripts $19,37$ mean the pairs $(1,9),(3,7)$. The fourth-order coefficient of the action on this projection is forced to be
$$
 \boxed{\displaystyle c_4=\frac{d^4}{280}-\frac{6200209}{45831035250}\,dV.}
 \tag{2}
$$
An unrestricted fourth primitive, if it exists, must give (2). We show below why this coefficient is already realized by a solution modulo the tenfold product of constant-form actions.

## Two normal legs at the marked vertex

Compute first with one planar vector $u_0$ and three mixed forms $p_i\wedge e^{i+1}$, $1\le i\le3$, using the ordered normal frame with dual covectors $e^2,e^3,e^4$. Denote this response by $H$ and the response of (1) by $T$. For the eight other forms use transverse waves $q\wedge a=\iota_v\omega$, where $\omega=e^2\wedge e^3\wedge e^4$. Their normal matrices are $v\otimes q$. These span the traceless matrices by the [six-leg argument](../../third-order/constant-forms/planar-nine/README.md#six-transverse-waves-and-four-planar-labels).

Only theta graphs contribute. With 13 edges and 12 vertices of valence at least two the valence excess is two. A pair of cycles that share at most one vertex, possibly joined by a path, has a diagonal period matrix in the two circuit coordinates. Its [real Pfaffian](../subdivision.md#splitting-the-schwinger-time) is zero. In a theta graph the real two-form occupies the two projective path-length directions. On the remaining ten path-fraction directions the holomorphic rows give columns $(p,0),(p,p),(0,p)$ according to path, up to scalar time factors. Indeed the current difference of consecutive edges is exactly the interior injection $p$, also when an endpoint has a source. More than five interior slots on one path force zero. This leaves the [five original shapes](../../../collaboration/five_theta/README.md).

Each ordinary normal leg occupies its own interior column in that determinant. Seven such columns lie in the six-dimensional sum of the two normal blocks and are dependent. Thus at least two normal legs sit at $J$, excluding $J_1$.

For $H$ the 35 momentum powers, eleven potentials and one vector require nine volume determinants. Their 27 normal entries are exhausted by the eleven potentials and two powers of each normal momentum. The latter bound follows directly from the graph. Each ordinary normal leg supplies one power in its field strength and another in its own column of the ten-column heat determinant. At the [five-input vertex](../../README.md#closing-the-vertex-under-the-cubic-differential) omit an internal momentum in both four-momentum determinants. This supplies two powers per external normal leg there. Thus the transverse balancing correction on the planar legs drops out. Every current component beyond the stated normal powers is planar.

Exactly six regular normal legs must supply the six normal rows of the ten-column determinant. A normal leg at $J$ has already used both its powers, so its momentum cannot enter this determinant. Consequently **each contributing assignment places two normal legs at $J$**. The other three flags there are either three internal edges or two internal edges and a planar leg. This leaves exactly the old ten-slot graphs, without any change to the planar current equations.

For the two normal waves write $q\wedge a=\iota_v\omega$, $r\wedge b=\iota_{v'}\omega$. Write $\phi(c)=\det_\omega(q,r,c)$ and let $k,l,-k-l$ be the planar momenta on the other three flags. The common factor multiplying the original cubic is
$$
 [k,l]^2\phi(a)\phi(b)
 =-[k,l]^2\,r(v)q(v')
 =-[k,l]^2\operatorname{tr}((v\otimes q)(v'\otimes r)).
 \tag{3}
$$
Indeed each determinant with final potential $c$ gives $[k,l]\phi(c)$ up to the same ordering sign. In $J_3$ the only surviving field strength belongs to the third potential. In $J_5$ let $c_1,c_2,c_3$ be the three remaining potentials. In the last volume determinant both differentiated flags must come from these three. Pairing $a,b$ in the first two determinants gives three copies of (3) times the original cubic. Pairing $a$ with a $c_i$ gives one more copy by
$$
 \sum_{\substack{1\le i\le3\\\mathrm{potential\ slots}}}
 \phi(c_i)\det_\omega(c_1,\ldots,c_{i-1},b,c_{i+1},\ldots,c_3)
 =\phi(b)\det_\omega(c_1,c_2,c_3).
$$
Exchanging $a,b$ adds the fifth copy, absorbed by $1/5$. The two inserted potentials are even and the odd Wick order is unchanged. The [vertex replay](marked.py) tests these reductions on all $5^3$ polarization triples for three ordered pairs of normal waves. Averaging over independent momentum signs extracts the desired even powers, since after the two common determinants at most one more power of each wave can occur.

## The two signs and the factorial

The [Ward actions](../README.md#the-ten-constant-two-form-actions) give $T=-H$. Explicitly denote by $U$ the response on $u_0,u_1$, the normal basis vector $(e_2)$ at $p_3$, and $p_2\wedge e^2$. The constant form $e^3\wedge e^4$ acting on $u_0,u_1,p_2\wedge e^2$ and the planar volume gives $T+U=0$. Apply $p_2\wedge e^3$ to $u_0,u_1,p_2\wedge e^2,p_3\wedge e^4$. The normal legs cannot contribute, since a converted vector would need two derivatives in addition to its field-strength momentum. The first two contributions use the alternating response on the mixed polarizations, and the last converts the form into $-[23]\,(e_2)$. Thus
$$
 -\big(p_2(u_0)+p_2(u_1)\big)H-[23]U=[23]\,(H-U)=0 .
$$
Polynomiality extends the identity through $[23]=0$.

On diagonal normal jets the unordered choices in (3) give $\binom82\,6!/8!=1/2$, hence the multiplier $-\operatorname{tr}(M^2)/2$. The [unrooted insertion](../README.md#the-fourth-coefficient) already sums over the twelve vertex positions. The six regular normals still give a conjugation invariant of degree six. The cube of the quadratic trace is excluded by vanishing on normal waves with momenta in a two-plane, where the heat determinant is zero and the quadratic trace need not vanish. Thus only $V$ survives. Two labelled copies of each cyclic wave of the [original test](../../third-order/constant-forms/planar-nine/theta.md) have polarized $V=72$.

## Integration and the Jacobi equation

For each assignment multiply its existing integrand by the sum of $[k,l]^2$ over the vertices. Only the two endpoints and four planar slots contribute. At an endpoint take the currents of the first two paths, and at a planar slot take its incoming current and external momentum. The [moment integration](marked.cpp) uses the original Wick polynomials, expanding to degree twelve in the four initial planar current coordinates, with the same path and conductance laws. A common denominator uses the product $13\cdot15\cdots35$ and the least common multiple of the three path rising-factorial products in total degree twelve. Fixed-width arithmetic uses signed overflow traps. The final sums use GMP integers.

For $p_0=(1,0), p_1=(0,1), p_2=(2,s)$ take $p_3$ by balance. The [five shape means per frame](marked.log) are divided by the original kernel denominators and automorphism factors in the weighted sum. In the table $V$ is on the diagonal after conversion from the polarized test.

| $s$ | Weighted sum before normal and heat factors | $J_{19}$ | $J_{37}$ | Scaled $H/(\operatorname{tr}(M^2)V)$ |
|---:|---:|---:|---:|---:|
| 3 | $66026123/48498450$ | $408240$ | $21168$ | $264104492/8083075$ |
| 4 | $666755381/72747675$ | $3044160$ | $58800$ | $5334043048/24249225$ |

The last column uses $(-1/2)(-1024\cdot24^3/4096)/72=24$. The planar degree is $35-16+1=20$, including the vector polarization. By the same Ward identity as at six normal legs, the coefficient is alternating, of degree ten in $(y,z,x,0)$ modulo common translation. Dividing by the Vandermonde leaves symmetric degree four on the centered variables. The degree-four elementary symmetric function and the square of the degree-two one span this space. The two cyclic polynomials are alternating by exchange of the four momenta, and the displayed minor is $-40434266880$. This proves (1) for every planar quadruple and every traceless normal jet.

The order-four tree part in the unit planar form sector is
$$
 c_4 J_{19}+c_1c_3 J_{37}+c_2^2j_{55},
 \quad c_1=d,\quad c_2=\frac3{10}d^2,\quad
 c_3=\frac3{70}d^3-\frac{323}{675675}V.
$$
The $d^4$ terms cancel for $c_4=d^4/280$ by the Moyal identity. The mixed coefficient of $J_{37}$ is $323\operatorname{tr}(M^2)V/1351350$, exactly opposite to (1). The $J_{19}$ equation gives (2).

To see that this coefficient occurs on a Ward cochain, use [exactness at arity twelve](../endpoint.md#the-induced-differential-on-the-quotient) for the closed $R_4$. There is an eleven-input cochain $C$ in the simultaneous Ward space such that $R_4-QC$ belongs to the tenfold product image. Order the anticommuting constant-form actions with $D_{dw\wedge dz}$ outermost. On a planar Hamiltonian wave the induced field strength is $-p\wedge p=0$, and on a planar two-form the induced vector is zero. On a normal first jet the induced vector is linear and discarded. These evaluations annihilate the whole product, since each intermediate action preserves the positive jet bounds. Therefore $R_4=QC$ on these tests. Applying the [binary closure calculation](README.md#closure-on-these-fields) to the action with this subtraction gives the displayed tree equation. Its nonzero $J_{19}$ coefficient forces (2). The kernel of restriction can still contain an obstruction.

Run in this directory with GMP development headers and libraries on the compiler path.

~~~sh
clang++ -std=c++17 -O3 -ftrapv marked.cpp -lgmpxx -lgmp -o /tmp/planar-marked
python3 -IB marked.py /tmp/planar-marked | cmp - marked.log
~~~
