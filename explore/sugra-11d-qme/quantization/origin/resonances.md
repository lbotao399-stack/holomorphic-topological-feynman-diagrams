# Distinct resonant eigenvalues on the invertible stratum

At $T=11$ the [generic support reduction](generic.md) extends to every invertible three-space pencil **except**
$$
                 (1,1,-2),\qquad (2,1,-3)
$$
up to scale and permutation of the eigenvalues. The first exception includes nondiagonal Jordan forms. This is a statement about the image of the global obstruction group $H^{23}_{f=0}(E(5|10))_{55}$ in cohomology on the open, including gluing. We give the calculation on the entire affine spectral parameter, since restriction to a single matrix would miss possible torsion.

## A normal Lie algebra on a spectral chart

Work on the normalized ordered cover of [the moving family](generic.md#the-normalized-moving-family). Each additional resonance with distinct nonzero roots has primitive integral spectrum, up to permutation and scaling,
$$
          M_0=\operatorname{diag}(N-l,-N,l),\qquad
          N\ge3,\quad 0<l<N,\quad \gcd(l,N)=1 .
$$
Indeed trace and the extra resonance are independent integral linear equations on the eigenvalues. Choose the sign with two positive entries. On the normalized affine spectral curve retain this point and the generic open, deleting the other exceptional points. Write $M$ for the actual diagonal matrix varying on this chart, so $\det M=1$ and the selected point is a scalar multiple of $M_0$.

We use the positive Lie algebra of Hamiltonians $P^i Q^j$ with
$$
             i,j\ge0,\qquad i+j\ge3,\qquad i-j\equiv0\pmod N.
$$
Here $P,Q$ are auxiliary normal variables independent of the physical plane $p,q$. These are the invariants of the cyclic action with characters $1,-1$ modulo $N$. Put $k=((N-l)i+lj)/N$, an integer at least one. Lift the Hamiltonian to the following normal field, preserving the second coordinate:
$$
     (y^2)^{k-1}\!
     \left(i(y^1)^{i-1}(y^3)^j\partial_{y^3}
                 -j(y^1)^i(y^3)^{j-1}\partial_{y^1}\right).
 \tag{1}
$$
A zero multiplier omits its term. The field has divergence zero, commutes with $M_0y$ and has order $i+j+k-2$. Bracketing the two lifts with labels $(i,j),(u,v)$ gives $(iv-ju)$ times the lift with label $(i+u-1,j+v-1)$: the new second exponent is the sum of the old two. The action of $My$ is diagonal. Its eigenvalue on (1) is $(i-1)\lambda_1+(k-1)\lambda_2+(j-1)\lambda_3$, where the $\lambda$ are the diagonal entries of $M$. This is zero at the chosen point. Away from that point it is nonzero in the needed orders unless $i=j$.

Use (2) of [the generic comparison](generic.md#the-normalized-moving-family), now with $U$ and $Y-My$ independent odd and even series in (1), respectively. Use the indicated right normal torus action also on these two fields, by $Z(y)\mapsto k_0^{-1}Z(k_0y)$ for a torus element $k_0$. In place of the differential on their coefficients use
$$
       DU=-[U,U]/2+b(Y-My),\qquad DY=-[U,Y].
 \tag{2}
$$
The notation $DY$ means the coefficient differential with $M$ fixed. The frame, translation and planar differentials are unchanged. The square on $U,Y$ is $b[My,-]$, as required by the right torus action. The two extra bracket terms in (2) give precisely the terms of the spatial differential in (1) of [the commuting test](toric.md) that had vanished by commutativity. Thus the supported substitution is still a chain map.

For the [all-jet comparison](generic.md#comparison-with-all-jets), only the higher normal linear test changes. At the selected point the normal adjoint homology is given by divergence-free fields commuting with $M_0y$, modulo the multiples $h M_0y$ for $M_0(h)=0$. Indeed the commutator is diagonal, and the divergence contribution on its zero eigenspace gives every such multiple, by taking a suitable multiple of the Euler field. For the even quotient the same multiples are removed directly. The second component of every commuting field is divisible by $y^2$: a monomial not divisible by it would have nonnegative weight and cannot have weight $-N$. Subtracting a unique allowed multiple of $M_0y$ sets this component to zero. The resulting field has a polynomial Hamiltonian in $y^1,y^3$ with $y^2$ a parameter. Commutation imposes exactly (1). In fact a Hamiltonian monomial with exponents $i,j$ in the two variables must have exponent $k-1$ in the parameter. At orders at least two this gives precisely $i+j\ge3$, since $N\ge3$. At other points of the chart the nonzero eigenvalues pair off the extra modes between the vector and form copies. The diagonal modes $i=j$ are the line of the generic comparison, with diagonal representative $\operatorname{diag}(1,0,-1)$ up to a nonzero factor. The local linear comparison now follows on each fibre at the same count step. On that step the complexes in consecutive degrees are locally finite free, so exactness on all fibres implies exactness of the comparison cone by splitting unit entries. This proves comparison on the chart, with the spectral parameter retained.

## Positive weights and the plane constant

After integrating the supported shift $s$, denote the coefficient of (1) in $U$ by $c_{ij}$ and that in $Y-My$ by $\xi_{ij}$. Write $\delta c_{ij}=\xi_{ij}$, $\delta\xi_{ij}=0$. Define the odd derivation $H$ by
$$
                   H\xi_{ij}=(i+j-2)c_{ij},\qquad Hc_{ij}=0 .
$$
The quantity $i+j-2$ is additive in every nonzero bracket of (1). If $d$ denotes (2) at $b=0$, then $[d,H]=0$. On a form coefficient the two terms cancel because weighting the output of the vector bracket is the same as weighting its two inputs and summing. The term with $My$ contributes zero since $H$ kills the vector coefficients. Thus
$$
       [D,H]=2Rb,\qquad [\delta,H]=2R,\qquad
       2R=\sum_{\mathrm{normal\ slots}}(i+j-2).
 \tag{3}
$$
Here the total differential includes the contraction on frame forms. For positive total weight the same homotopy as in [forgetting the plane support](generic.md#forgetting-the-plane-support-in-positive-index) proves injection into the ordinary test at $b=0$. The index-zero computation is unchanged.

At $b=0$ one may forget planar basicity injectively as before. Taking torus invariants is exact. On frame cohomology the right action is trivial, so the remaining normal words have charge zero, $\sum(i-j)=0$. Indeed the torus character of (1) has exponent triple $(i-1,k-1,j-1)$ modulo the constant triple. It follows that the three sums of these exponents are all $R$, an integer. The total of Taylor order minus one is $3R$. Thus with frame degree $a$, number $h$ of exterior normal slots and planar degree $n$, the planar weight and degree remain
$$
             2(11-R),\qquad n=6+2R-a-h .
 \tag{4}
$$
On these words $[d,\delta]=0$, since its value before taking invariants is the infinitesimal $M$ action. The ordinary test class $P$ lies in $\ker\delta$ on cohomology. Indeed it extends to the ordinary $b$ complex, so its first variation equation kills $(\delta+\iota_M)[P]$. The frame contraction induces zero as in [the linear insertion](toric.md#two-insertions-on-the-normal-vectors), using right invariant representatives in frame cohomology and the charge-zero normal words.

The projectors $\delta H/(2R)$ and $H\delta/(2R)$ now split the normal complex. In particular $P$ is detected by $HP$ in the cohomology of $\ker H$, at normal exterior degree $h+1$. Over the generic open the class is zero by the previous result. We therefore test only possible torsion over the spectral curve. This use of $H$ on cohomology is essential: a dimension bound for all normal words would include many more terms.

## Torsion and the special ranks

The normal complex on the chart at fixed $R$ is finite free over its parameter ring. On a fixed monomial occupation list let $m_\alpha$ be the total number of letters of label $\alpha=(i,j)$, counting both parities. At each occupied label either no letter or exactly one letter is exterior. Then $H$ is exterior multiplication by the vector with coefficients $(i+j-2)m_\alpha$. Hence in exterior degree $u$ the dimension of $\ker H$ on $s$ distinct occupied labels is $\binom{s-1}{u-1}$, with degree zero contributing nothing. Free bases are obtained by applying $H$ to each choice of $u-1$ exterior labels excluding the first occupied one. Reading the coefficients containing that first exterior letter is injective on this space.

Let $d_u$ be the dimension of this kernel in degree $u$ at weight $2R$, charge zero, and $t_u$ the same count with only diagonal labels $i=j$. In the generic fibre, filter by total length. The linear commutator with $My$ pairs all off-diagonal labels, so restriction to the commuting diagonal algebra is an isomorphism on cohomology. This comparison commutes with $H,\delta$ and hence with the two projectors. Thus the generic outgoing ranks on $\ker H$ satisfy
$$
                    b_0=0,\qquad b_u=d_u-t_u-b_{u-1}.
$$
If the rank at the selected point is still $b_h$, the image in degree $h+1$ is a direct summand locally, by the unit minor. The cohomology in that degree is then torsion-free. This suffices to kill $HP$.

Here are the degree exclusions before the rank test.

* The two planar translations bound $R\le12$. By [the planar ranks](toric.log), only $R=4,7,11,12$ can contribute for $R\ge3$. At $R=1,2$ the planar weights twenty and eighteen have zero groups. At $R=4,7$ test relative degrees $9,7$ respectively. The possible absolute degrees three higher are detected by the [planar frame comparison](toric.md#two-consequences-of-the-moving-frame), which applies unchanged, before projecting on the normal factor. At $R=11$ keep degrees $0,4,7$. The possible degree three is detected from degree zero. At $R=12$ keep degree two, since five is detected from two.
* By [the ambient frame map and lower-degree vanishing](toric.md#lower-global-groups-at-weight-fifty-five), for $a\ge12$ only $15,17,24$ need testing. Indeed ordinary degrees at most eleven vanish and the only puncture degrees are $-2,5,7,14$, so $22-a$ must be among them.
* At $h=0$, a cohomology class embeds as a submodule of the free cochains, hence is torsion-free. For $h>0$ the detecting group at $h+1$ must have a word with an off-diagonal label. Otherwise the kernel space is entirely diagonal and its generic cohomology already exhausts its dimension. Off-diagonal labels of opposite charge require total weight at least $2(N-2)$, so $N>14$ is excluded.

Using (4), the [enumeration](resonances.log) leaves no candidate for $9\le N\le14$. At the other spectra with $N\ge4$ the following table gives both the generic rank and the proved special rank on $\ker H$. A dash means there is no test.

| $N$ | $(R,h)=(4,2)$ | $(7,3)$ | $(7,4)$ | $(11,4)$ | $(12,4)$ |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 26 | 1 | 360 | 1015 |
| 5 | 1 | 4 | — | 35 | 104 |
| 6 | — | 1 | — | 5 | 18 |
| 7 | — | — | — | 1 | 4 |
| 8 | — | — | — | — | 1 |

At the special point the linear commutator is zero. For ordered labels $\alpha<\beta$ with $[Z_\alpha,Z_\beta]=f Z_\gamma$ in (1), add $-f c_\alpha c_\beta$ to $d c_\gamma$ and $-f(c_\alpha\xi_\beta-c_\beta\xi_\alpha)$ to $d\xi_\gamma$. The [calculation](resonances.py) uses the free bases above and reads the first-occupied coefficients in the target, in each total length. Reduction at $1009$ supplies lower bounds, and specialization cannot exceed the generic rank. This proves the table over the rationals. At $N=3$ the first rank test gives only $29$ against generic $30$. We leave this spectrum separate.

## Gluing on the ordered curve

The base curve on which the preceding global-image tests are zero is the normalized ordered affine curve with collisions and $N=3$ deleted. Denote the common generic open by $V$. Cover the curve by $V$ and the opens $V_i$ adjoining one omitted good point at a time to $V$. All the intersections are $V$. We check that primitives glue in total degree twenty-three. This requires the **preceding** cohomology groups in degree twenty-two.

On $V$ the comparison of [the generic calculation](generic.md) can use any one determinant-zero diagonal direction $B_i$ with eigenvalues $1,0,-1$ in any order. Here it is a representative modulo $M$, independent of $M$ since the latter is invertible. For $V_i$ use the representative preserving the second coordinate in (1), in its chosen ordering. Over $V$, restriction of its normal complex to that diagonal representative is the linear-pair comparison above. All these models have zero index-zero group in degree twenty-two. For positive $R$, the generic group in degree twenty-two in a chosen representative is the kernel of $\delta$ in the $b=0$ **planar basic** cohomology, with coefficients regular on $V$. Indeed multiplication by $b$ is zero on ordinary cohomology by (3). In the exact sequence for reduction modulo $b$, reducing the connecting morphism once more gives $\iota_M+\delta$ on cohomology. This second reduction is injective, and $\iota_M$ induces zero, also before forgetting basicity by the injectivity after forgetting. Thus the kernel is exactly the image. It is a finite direct sum of constant vector spaces tensored with regular functions, graded by $R$ and then by total nonlinear length $m$.

We detail why the resulting filtrations agree for different diagonal representatives. For any class on $V$ evaluate on the family with **both** traceless diagonal directions in every slot as in [the commuting restriction](toric.md). The two insertions there apply also to local coefficients by the quotient rule. At the first nonzero pair $(R,m)$, in increasing lexicographic order, (6) of that calculation removes every vector direction proportional to $M$. The form directions proportional to $M$ also vanish at this step, by the following extension of [the Euler variation](companion.md#the-normal-euler-variation-and-the-translation-area) to nonzero $U$.

In that variation write $U^1=y^1 u_1(t)$ and $Y^1=y^1\lambda_1(t)$. Then $\chi=\mathcal L_U\gamma=t^r u'_1(t)\,d_{\rm sp}t/\lambda_1(t)$. Choose an odd diagonal field $Z$ with $\iota_Z\iota_Y\nu_3=\chi$ by the same cross product as in the vector insertion. Add $-KZ$ to the inserted vector, with the Hamiltonian $K$ of the Euler variation. In the form component the new term $-d_{\rm sp}(K\chi)$ from $\mathcal L_U d_{\rm sp}(K\gamma)$ is cancelled by the insertion of $-KZ$. In the vector component the additional terms are $[U,V_N]$ and $-\omega Z$, where $V_N=t^r E_y/(3r+3)$. The bracket uses a term of smaller length at the same index. A term of $Z$ using index $j$ from $U$ and additional indices of sum $L$ has index $r+j+L-1$, so it uses only the preceding total index. The same holds for the form derivative multiplied by the area, including differentiation of the lower coefficient in $M$ when the mode index drops to zero. Vanishing of the lower coefficient on the normalized curve implies vanishing on the unnormalized open as well, by a constant determinant-one block change and a local cube root. This proves the stated removal of each radial direction.

Consequently the first nonzero pair is independent of the diagonal representative, and on each associated quotient the change is multiplication by the $m$th power of the scalar relating the two directions modulo $M$. This scalar is regular and invertible on the entire ordered curve, since both directions remain independent of $M$. This argument only uses injectivity into the unrestricted frame test. In particular it does not assert that the original jet differential is linear over the spectral curve.

In its own representative the image from $V_i$ in the generic degree-twenty-two group contains all sections extending to $V_i$ and vanishing to sufficiently high order at its added point. Indeed the normal model there is a complex over the parameter ring, finite in the relevant degrees after taking left frame invariants by Cartan insertion and reductivity. The action commutes with the support, right group conditions and (2). Localization to $V$ commutes with cohomology, and the map to the indicated generic representative is linear over the parameter ring. Clearing denominators on a finite basis proves the assertion.

Given differences of primitives, regard them as classes on $V$, one per $V_i$. We must approximate all of them by a single degree-twenty-two class on $V$, modulo the respective images from $V_i$. At the first pair $(R,m)$ this is ordinary interpolation on an affine curve with prescribed finite pole parts and finite jets at distinct points. Indeed allow a common divisor of poles at those points and use the Chinese remainder theorem on its module of sections. The associated changes of representative are units as just proved. Subtract the common class and then subtract a class from each $V_i$ realizing its remaining sufficiently vanishing leading coefficient with zero earlier coefficients. Continue through the finite filtration. This proves surjectivity onto the Čech differences. Since all intersections are $V$, there are no higher Čech obstructions, as also follows by adjoining the opens one at a time. Finally the finite ordered pullback is injective by trace. This proves the support reduction stated at the start.

Run `python3 -IB resonances.py | cmp - resonances.log` for the spectral enumeration, the lifted brackets and the special ranks.
