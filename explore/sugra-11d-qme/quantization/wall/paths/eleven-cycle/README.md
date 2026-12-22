# Five vectors and one closed current at determinant order eleven

Use the [two-copy resolution](../higher/cycles.md) with its first complex $G$ and cycle space $V$. At gauge degree $q=22$ and vector count $h=5$, the one-cycle term is
$$
           H^{20}(G)\otimes H^2(V)
$$
with the vector arguments and total translations understood. We prove that its integrated transport cohomology vanishes at determinant order eleven. There are no further cycle terms since $H^r(G)=0$ for $r<19$ and each cycle costs at least two. Together with the [no-cycle calculation](../eleven/) this eliminates the position $(q,h)=(22,5)$ in every associated complex for the second-copy filtration. Take that filtration first, then gauge and transport cohomology in this order within each graded term. The filtration is valid on the total complex with transport since Lie derivatives preserve cyclic words and act by derivations on their products. No splitting of the transport module of gauge cohomology in the unfiltered complex is required.

## The translation generators of gauge degree twenty

Let $E$ denote the five first-jet directions. Every generator type of the free translation module $H^{20}(G)$ occurs in one of
$$
 \begin{aligned}
 &(\det E)^3\otimes\Lambda^4 E\otimes\Lambda^2 E,\\
 &(\det E)^4\otimes\Lambda^k E,\qquad 1\le k\le5.
 \end{aligned}                                                     \tag{1}
$$
Only support is asserted. To prove it we show that point types are horizontal extensions of
$$
 (5,5,4,4,3),\qquad (5,5,5,5,4),\qquad (5,5,4,4,4),\qquad(5,4,4,4,4).
                                                                    \tag{2}
$$
Work in any spatial type outside these extensions. Use the [four distributions at excess three](../twenty.md#the-four-distributions-of-the-extra-letters). The [endpoint comparison](../endpoint.md) requires no earlier test at head excess eighteen, since there the minimum excess is three. In all four distributions include the product $\Xi$ of the fifteen even-head singletons, taking determinant power three. A hole denotes an omitted factor in this product.

**One hole.** Write $D$ for the even-even doubletons, $s,U$ for the scalar and traceless mixed columns, $P$ for the vector of signed Pfaffians, $Y=P^iU_i$ and $p=2P^is_i$. In the [auxiliary lift](../higher/low.md#lifting-to-three-auxiliary-variables) take the highest degree $l$ in the three traceless variables $z$. The one-hole Pfaffian contraction $b$ at degree $j$ in $Y$ has remaining degree $5+l-2j$ in $D$. Every $l\ge2$ descends by the [two-divisor and binary tests](../higher/low.md#the-two-possible-poles) since $3l>3+2$. This part of the proof there uses only the degree in $D$, with the other spatial labels arbitrary.

At $l=1$, $j\le3$. By invariance under the traceless colour group, $b$ is linear in $z$ with matrix in the span of $I,\operatorname{ad}Y,Y\otimes\langle Y,-\rangle$ over the scalars in $D,s,\langle Y,Y\rangle$. Here the pairing is the trace pairing. This follows by contracting the two free labels and the copies of $Y$ with the invariant metric and alternating three-tensor. With $M=pI+\operatorname{ad}Y$, the equation $(M\partial_z)\wedge b=0$ makes the matrix times $M^{\mathsf T}$ symmetric. Since $\operatorname{ad}Y$ is skew, this gives
$$
                      b=fMz+gY\langle Y,z\rangle .
$$
Subtract the full differential of $f\langle z,z\rangle/2$. The remaining $g$ has $D$-degree two and is independent of $Y$. It vanishes at rank-two $D$ by the [binary test on a pencil](../higher/low.md#a-binary-calculation-at-rank-two). Indeed, take $D=xD_1+yD_2$ with two independent rank-two blocks, $s$ annihilating the common null line and nonzero on each block. Pair with one nonisotropic colour direction, with both $Y$ and $z$ on that direction. After removing the two factors of $P^iu_i$ in this test, $xy$ divides $g$. For fixed $D_1$ and generic $s$ such a complementary block exists, by choosing its null line in the kernel of $s$ on the complementary three-space. Taking $y=0$ gives the claim.

The kernel of restriction to decomposable forms in $\operatorname{Sym}^2(\Lambda^2 E)$ is $\Lambda^4 E$ by the quadratic Plücker relations. Restoring $\Xi$, removing one determinant for the Pfaffian contraction and adding two for $Y^2$ thus gives $(\det E)^4\otimes\Lambda^4 E$ before the horizontal strip on $s$. This is excluded in our chosen type. Descend to $l=0$ by [Pfaffian injectivity](../twenty.md#cohomology-of-the-leading-term).

At $l=0$, $j\le2$ and invariance gives $b=fY$ with $f$ of $D$-degree three. Take the part of the uncontracted one-form linear in $U$, with matrix $R$ on the spatial directions. The [rank-two trace argument](../eleven/#one-omission) gives
$$
 RD=-DR^{\mathsf T},\quad P^{\mathsf T}R=fP^{\mathsf T},\quad
 \operatorname{tr}R=f,\quad
 (\operatorname{tr}R)|_{\operatorname{rank}D=2}=3f|_{\operatorname{rank}D=2}.
$$
Hence $f$ vanishes on rank two. In $\operatorname{Sym}^3(\Lambda^2 E)$ the paired-row types in dimension five are $(3,3)$ and $(2,2,1,1)$. Restriction is injective on $(3,3)$ since a cube of one entry survives. Including the determinant cube, this leaves the first shape of (2) before the horizontal strip. Thus $b$ vanishes and the full one-hole term is removed as in the cited descent.

**No holes.** Use the remaining terms in the order of the [degree-zero equations](../twenty.md#the-three-remaining-distributions). At each stage the leading coefficient is a polynomial in $D,s,Y$ times the marked exterior path. For the odd-odd singleton $\Theta$ it has degree three in $D$ before extracting $Y$. Colour invariance and $2\deg_Y\le3$ force independence of $Y$. Write this term as $f^j\Theta_j$.

Use also the equation for the mixed doubleton $T$ at one hole. Fix rank-four $D$ and generic $s$ with $p\ne0$. Choose $U$ so that $\operatorname{ad}Y$ has eigenvalues $0,p,-p$, possible since $P\ne0$. Test the hole by $P^i v$ for a nonzero left null vector $v$ of $M$ with respect to the trace pairing. This kills the diagonal differential by $P^iD_{ij}=0$ and the exterior relations by $v^{\mathsf T}M=0$. The [joining of $X$ with $\Theta$](../frame.md#the-coupled-equation) therefore gives
$$
                              P^iT_{ij}f^j=0
$$
for every skew pair $T$ in a colour component pairing nontrivially with $v$. Thus $f^j=P^jg$ on the rank-four open. The local quotients by nonzero entries of $P$ agree and extend polynomially since the complement has codimension three. The remaining $D$-degree is one. Pairing $P$ with $\Theta$ contributes a determinant, so the type before the $s$ strip lies in $(\det E)^4\otimes\Lambda^2 E$. This removes the entire $\Theta$ term in our chosen type.

For the mixed doubleton the $D$-degree is two. Its traceless part can only pair with a single $Y$, again giving $(\det E)^4\otimes\Lambda^2 E$. The remaining scalar part has coefficient $f^{jk}$ skew in its two spatial labels and independent of $Y$. Use the one-hole equation for the even-even triple. The joining of $X$ and the scalar mixed doubleton has nonzero traceless colour. Indeed contract either head of the symmetric pair with the tail of the identity matrix. This returns the symmetric pair in the two remaining head slots, with the two terms adding by symmetry. For the $11$ input only the $11$ summand of the identity contributes and the exterior jet word is the concatenated triple. Under the alternating identification of symmetric pairs with traceless matrices the operation is therefore a nonzero scalar times the identity. Testing as above now gives
$$
                            P^i B_{ijk} f^{jk}=0
$$
for every exterior triple $B$, so $P\wedge f=0$. On the open of rank four this gives local solutions of $f=P\wedge w$. On intersections they differ by multiples of $P$. These differences split by the [vanishing of first structure-sheaf cohomology](../twenty.md#a-polynomial-lift-of-the-one-hole-equation) on this open. Extend the resulting global solution polynomially and retain the homogeneous part of degree zero in $D$. This leaves $(\det E)^4\otimes E$ before the $s$ strip. Finally the even-even triple alone has traceless colour and degree one in $D$, too small to supply any $Y$. This proves (2).

**Freeness.** If a primitive has partition $(a,b,c,d,e)$, every horizontal extension occurs at the point. Taking second row $a$ gives $a\le5$, and (2) gives $a\ge5$, $e\ge3$. If $e\ge4$ the primitive occurs in the second line of (1). If $e=3$, the primitive itself requires $b=5$, $c\ge4$, $d=4$ by (2). Extending its fourth row to $c$ while keeping the fifth row three forces $c=4$. The remaining shape $(5,5,4,4,3)$ occurs in the first line of (1) by Pieri.

## Transport with a current

Eliminate translations on $H^{20}(G)$ and use the [filtration by generator degree](../eleven/#passing-from-point-rows-to-transport-coefficients). At the associated level the generator is a tensor in (1) on which nonlinear vector fields act trivially. The extra two-form current has its full Lie derivative, since the [cycle representative](../../current.md#relative-colour-calculation) is the trace of the exterior product of two differentiated scalar inputs. We must compute point transport for divergence-free fields vanishing at the origin, with this additional closed two-form argument.

Let $C$ be an invariant closed five-cochain. It vanishes on two vector inputs of Taylor order at most two. The remaining three vector arguments and the derivatives of the current give four horizontal strips. Before these strips the width is at most $5+2+2+1=10$, including the exterior current. This cannot reach the fifth row of length eleven. As in the [six-vector proof](../vectors/#the-six-vector-term-as-a-point-cochain), invariance and perfectness of the linear traceless algebra give zero on one linear field. For quadratic fields set $F(X)=\iota_X C$. Cartan's identity gives
$$
              \mathcal L_X F(Y)-\mathcal L_Y F(X)=0
                              \qquad ([X,Y]=0).                    \tag{3}
$$
Conversely any invariant four-cochain $T$ vanishes on one linear or quadratic insertion by the same width argument. Thus $\iota_X d_X T=\mathcal L_X T$, with $d_X$ the transport differential. It suffices to prove that (3) implies $F(X)=\mathcal L_X T$. Indeed then $C-d_X T$ has zero contraction by every linear and quadratic field, so is zero by generation and Cartan's identity.

## Five independent momenta

Use the [frame coordinates and quadratic basis](../vectors/#coordinates-on-five-momenta), now with four vector arguments $u_i(e^{p_i(z)}-1)$, $p_i(u_i)=0$, and a potential $\varepsilon e^{p_5(z)}$ for the current. Its exterior derivative represents the current and $\varepsilon$ is taken modulo $p_5$. These symbols separate the jets, by the divergence equation and exactness of the polynomial Koszul complex on the components of $p_5$. Let $B$ have the five momenta as rows.

Number the first module in (1) by $0$ and the others by $k$. Factor out the indicated determinant twist. The residual determinant power $n$ is eight for type zero and seven otherwise. Covariance gives the symbol at an invertible frame as $(\det B)^n$ times the array at the identity frame evaluated on
$$
        Bu_i,\qquad B^{-\mathsf T}\varepsilon,\qquad
        (B^{-\mathsf T})^{\wedge r}D_r,\qquad B Y(B^{-1}z).
$$
Here $D_r$ tests each exterior factor of degree $r$ in (1), and the last input occurs only for $F(Y)$. The array has sign $\operatorname{sgn}^{n+1}$ under simultaneous permutations of the four vector and coordinate labels fixing label five, in addition to exterior reordering. At the identity there are four allowed basis choices per vector and four per potential. Extend by zero along the forbidden components. In particular the array annihilates gradients.

Every array for $T$ gives a polynomial positive-jet cochain. By complementary minors each exterior factor uses just one inverse determinant. Even with the potential, at least five determinant factors remain, or three with the inserted quadratic. The degree in the momenta for $T$ is $5n+4-1-\sum_r r$, counting the actual exterior factors with multiplicity. Adding one for the potential polarization and the weight of the generator in (1) gives $55+4$. For $F$ one momentum degree is lost and the quadratic insertion contributes two, giving $55+5$. Exactness for the polynomial gradient relation realizes the current symbol on closed two-forms, preserving the positive vector degrees.

Use the [differentiation rule](../vectors/#differentiating-the-test) with the four vector terms and the new potential term. For the polynomial field $z_\beta z_\gamma e_\alpha$ the latter contributes, up to the same common sign,
$$
 \left[
 (p_5)_\alpha\partial_{(p_5)_\beta}\partial_{(p_5)_\gamma}T
 +\varepsilon_\alpha\partial_{(p_5)_\gamma}T\big|_{\varepsilon=e^\beta}
 +\varepsilon_\alpha\partial_{(p_5)_\beta}T\big|_{\varepsilon=e^\gamma}
 \right]_{B=I}.
$$
Here $e^\beta$ is the dual coordinate covector. The two plus signs follow from the Lie derivative of a one-form, which commutes with the exterior derivative. The matrix unit acting on the potential replaces label $i$ by $\beta$ with a minus sign, just as on every exterior label. It acts also on the fixed quadratic input when present. The bracket with the subtracted constant of each vector yields only a linear term, already invisible.

## Exact ranks

For each module test (3) on the same 825 commuting basis pairs as in the six-vector case. The [integer and modular checks](check.cpp) give the following ranks, with the middle column counting the coordinates of $F$.

| Type | Incoming rank | Coordinates | Rank of (3) |
|---:|---:|---:|---:|
| 0 | 2184 | 150208 | 148024 |
| 1 | 240 | 15376 | 15136 |
| 2 | 444 | 30160 | 29716 |
| 3 | 412 | 29584 | 29172 |
| 4 | 192 | 14512 | 14320 |
| 5 | 36 | 2848 | 2812 |

The composition vanishes over the integers on every tested equation. The incoming map has full column rank. Adjoining coordinate equations for its independent rows gives full rank on the $F$ coordinates modulo both $1009$ and $1013$. In three sparse passes expensive rows can be dropped. The remaining pivot equations are solved by descending substitution, then the original equations are evaluated on that free space until all columns pivot. Arithmetic with delayed reductions uses fewer than $2000$ products of entries bounded by $1012$ before reduction, or uses the checked absolute row sum below $10^6$ times $1012$. Both are within signed 32-bit range. The checks give rational lower bounds, and the composition gives the opposite inequalities. Hence (3) implies the asserted exactness.

Run the [replay](replay.sh) with a C++17 compiler and compare its output with the [two-prime record](replay.log).
