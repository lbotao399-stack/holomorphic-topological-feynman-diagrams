# Smooth transverse cubics at the odd coefficient

Use the [smooth transverse cubic base](../quadratic/transverse.md) $\mathcal B$ of
$H=F_2=dz\wedge dR$ with $R(0,x)$ smooth projectively in the four horizontal variables $x$. Let $\mathcal C$ be its [Morse open](../quadratic/common.md) and let $\mathcal Y$ be the exceptional locus where a shear makes $R=R_3(x)$ modulo $z^3$. As in the common-factor comparison, take the ambient opens removing the respective complements in $H\wedge H=0$. Write the bases for these opens in the following restriction, with $f=F_0$, $A=F_1$ and $\mathfrak h=\mathfrak{sl}_5$:
$$
 H^{15}_{f,A}(\mathcal B,\mathfrak h)_{20}
      \longrightarrow H^{15}_{f,A}(\mathcal C,\mathfrak h)_{20}
 \quad\text{is injective}.
 \tag{1}
$$
Hence the [zero restriction from simultaneous support](zero-regular.md) holds on the entire smooth transverse base. The point to check is the extra vector cohomology on $\mathcal Y$. Two of its higher vectors can occur together. Their contribution is a boundary at the next step.

## The adjoint calculation along the exceptional locus

Use the [common-factor filtration](../quadratic/common.md#comparison-with-supported-cochains) by signed count outside $H$, plus ordinary degree. The first differential imposes $H\wedge H=0$. Its independent equations are regular on $\mathcal B$ by the [dimension calculation](../quadratic/transverse.md#geometry-and-the-first-normal-derivative). The next is the adjoint differential of $H$, including translations. Call its cohomology the adjoint page. Work with invariant horizontal sections. The affine resolution of the ambient open has the same auxiliary de Rham differential at the adjoint step as on $\mathcal C$. It leaves ordinary sections over the affine $\mathcal B$. At fixed ordinary degree $d$ and principal weight $P$, the difference $P-3d$ bounds all signed counts outside $H$ by [the filtered comparison](../quadratic/comparison.md#filtered-comparison). Before imposing the separate scaling of $H$, these are finite coherent calculations over $\mathcal B$ in each such difference and count. Global sections and the relevant group invariants are exact.

The six constant and twenty-six first directions paired by wedging with $H$ have the cancelling residues of the common-factor calculation. Four horizontal translations pair with four first directions by differentiation of $R_3$, also along $\mathcal Y$. They contribute ordinary degree eight and principal weight $-12$. There remain four supported constant and ten supported first directions. At $R=R_3$ their potentials, modulo pure $z$ powers, are
$$
     P_1(x),\qquad P_2(x)\bmod\langle\partial_i R_3\rangle,\quad zP_1(x).
$$
Here $P_b(x)$ denotes a horizontal polynomial of degree $b$ and the span uses all four horizontal partials. A potential $W$ represents $dz\wedge dW$.

For the higher orders remove the constant-rank pairs first. The [exceptional vector calculation](../quadratic/transverse.md) leaves one exterior coordinate $\eta_p$ at each vector order $3p$, $p\ge0$, including the remaining translation. Its vector at the exceptional point is
$$
                          Y_p=R_3^p\partial_z .
$$
The ten normal coordinates $N_i$ of $\mathcal Y$ are the six remaining coefficients of $R_2$ and the four of $R_1$ in $R=R_3+zR_2+z^2R_1$. With $r_i$ the Laurent dual variables of the ten first directions, the remaining adjoint differential near $\mathcal Y$ has the form
$$
 \eta_0\Big(\sum_{i=1}^{10} N_i r_i\Big)
   +\sum_{p\ge1}\eta_p\sum_{i=1}^{10} N_i\partial_{U_{p,i}} .
 \tag{2}
$$
The first term is multiplication. The sums use the ten normal directions and the higher exceptional vector orders. $U_{p,i}$ are ten ordinary form coordinates at order $3p+1$. All other form coefficients are spectators at this step.

Indeed each remaining column generates the normal ideal and has ten independent first derivatives. Take ten entries with independent derivatives, change basis to the $N_i$, and subtract their multiples from the other rows. This works over the local ring by the invertible coefficient minor. Signs and the nonzero constants in the derivative formula are absorbed in the paired bases. At $N=0$ the ten directions for $U_{p,i}$ have potentials $R_3^p P_2$ and $zR_3^pP_1$, by [the normal derivative formula](../quadratic/transverse.md#geometry-and-the-first-normal-derivative). All these descriptions can also be taken in the completion along $\mathcal Y$. There the calculation in the $N_i,r_i,U_{p,i}$ is a constant polynomial calculation over the local frame on $\mathcal Y$, completed in the $N_i$. In particular its fixed normal-degree layers are locally free over $\mathcal Y$. The changes of basis may be taken homogeneous at the exceptional point for the torus below, by splitting its weight spaces.

The first term of (2) alone has cohomology
$$
                 \eta_0\, M/\Big(\sum_{i=1}^{10}N_i r_i\Big)M
$$
for the polynomial module $M$ in all remaining letters. Projection to this quotient is a comparison for (2) by filtering by the higher exterior count. The quotient without exterior factors is torsion-free over the base. Indeed the equation cuts a vector bundle over $N\ne0$, and the locus $N=0$ has codimension ten before the equation. This gives a generically reduced hypersurface with one component and no embedded components. Thus the part containing just $\eta_0$, a kernel in this quotient, has no base torsion.

## Two degree restrictions

At $H=dz\wedge dR_3$ combine principal weight with three times the determinant-one spatial weight $(1,1,1,1,-4)$ on $(x,z)$ and divide by five. This fixes $H$, and the required total of the combined weight is four. If $z^k P_{j+1-k}$ is a potential of form order $j$, its combined weight is $j-2-3k$, with $0\le k\le j$. The weights on $\eta_p$ and on the two sets of normal coordinates are $3p+2$ and $-3,-6$, respectively. The horizontal translation residues have weight zero. The remaining simple poles contribute
$$
                          4\cdot 2+6\cdot1+4\cdot4=30 .
$$

Write $a,b$ for the excesses in the first and constant directions, with $c$ of the $a$ in the $zP_1$ directions. Let $n_{jk}$ count higher potential slots of order $j\ge3$ and $z$ exponent $k$. Write $I$ for the occupied indices $p$ of the $\eta_p$ and $t=|I|$. On a normal-degree layer let $\nu_2,\nu_1$ count the factors from $R_2,R_1$. Since $P-3d=-25$ and the horizontal residues and simple poles together contribute $-42$, the two conditions read
$$
 \begin{aligned}
 B&=a+2b+\sum_{j,k}(j-2)n_{jk}
      =\tfrac12\Big(17-\sum_{p\in I}(6p-5)\Big),\\
 \sum_{j,k} k n_{jk}-c+\nu_2+2\nu_1
      &=\tfrac13\Big(26+B+\sum_{p\in I}(3p+2)\Big)
       =\tfrac12(23+3t).
 \end{aligned}                                                    \tag{3}
$$
The first sums group the allowed Taylor terms. The second condition applies fibrewise to invariant sections. In particular $t$ is odd. Five indices cost at least $35$, so the only possible torsion has $I=\{0,p,q\}$, $0<p<q$. The pairs and their respective $B$ are
$$
           (1,2):7,\qquad (1,3):4,\qquad (1,4):1,\qquad (2,3):1 .
$$

A factor $U_{h,i}$ costs $3h-1$. None of these pairs allows such a factor with $h\notin\{p,q\}$. Hence this is the top exterior degree in its block of (2), graded by the degree in each $U_h$ plus the occupancy of $\eta_h$. If one of the two $U$ degrees is zero, all $N_i$ kill the quotient, by differentiating a single $U$ in the absent group. With both positive the only possibility is $(1,2)$ with one of each, using all seven units.

In this last case the normal degree is at most one. To see this, dualize first in a fixed normal degree and in $U_1$ using the differentiation pairing, ignoring the other relations for an upper bound. An element dual to the quotient is killed by $\sum_i u_i\partial_{n_i}$, with $u,n$ dual to $U_1,N$. This operator and $\sum_i n_i\partial_{u_i}$ form the raising and lowering pair for $\mathfrak{sl}_2$, with Cartan weight $\deg u-\deg n$. A highest weight has nonnegative weight, so $\deg n\le\deg u=1$. Now each of the two paired inputs has $k\le1$, giving at most $1+1+2=4$ on the left of the second equation (3), whereas sixteen are needed.

Consequently every possible invariant torsion contribution has normal degree zero. Since $k\le j\le3(j-2)$, only $(1,2)$ has $3B\ge16$. Furthermore
$$
 k\le 2(j-2)+\mathbf1_{(j,k)=(3,3)} .
$$
Thus each possible monomial has at least two factors with potential $z^3P_1$. No order above five occurs. Indeed an order $j\ge6$ gives at most $j+3(7-(j-2))=27-2j<16$ in the second equation. The [enumeration](zero-transverse.py) leaves twenty degree profiles before the horizontal tensor quotients.

## The incoming differential

Fix such a monomial, with its exterior factor $\eta_0\eta_1\eta_2$. Omit $\eta_2$ and replace one coordinate testing $z^3P_1$ by the corresponding coordinate testing
$$
                           z^2 R_3^2 P_1
 \tag{4}
$$
at form order eight. This gives an adjoint cycle. At nearby points use the paired bases (2). There are no $U_h$ with $h\ge2$ among the new inputs, since (4) has order eight and the others have order at most five. The $\eta_0,\eta_1$ terms of (2) already have their exterior factors. The new cycle has ordinary degree fourteen and the same principal weight, using the inverse map on dual coordinates with its dependence on $R_3$.

Here is the required variation in the form quotient. For $V=R_3+W$ vary $dz\wedge dV$ by $Y_p$, allowing the infinitesimal correction of the vector to have $z$ component $V^p$ and horizontal part of divergence $-\partial_z V^p$. This correction to $Y_p$ acts on $H$ by an adjoint boundary. With $W=z^kP_b$ and horizontal Euler field $E_x$, the first-order horizontal correction is
$$
           -\frac{p R_3^{p-1}\partial_z W}{4+3(p-1)+b}\, E_x .
$$
The term $d(V^p)\wedge dV$ is zero. Since $E_x R_3=3R_3$, the induced potential is
$$
 R_3^p\partial_z W
  -\frac{3p}{4+3(p-1)+b}R_3^p\partial_z W
    =\frac{b+1}{b+3p+1}R_3^p\partial_z W .
 \tag{5}
$$
For $p=2$, $W=z^3 P_1$ the coefficient of (4) is $3/4$.

Both the low and high directions used here inject into their respective quotients. Multiplication by $R_3$ is injective modulo horizontal divergence-free variations by [the horizontal quotient](../quadratic/transverse.md#a-horizontal-quotient). No linear $P_1$ is the derivative of a cubic by a polynomial field. For any remaining pure potential variation the $z$ component of its vector is a function of $z,R_3$ by division. Its effect modulo the horizontal variations is a sum of monomials in $z,R_3$ by the Euler formula there. Neither horizontal degree one nor seven is divisible by three. The two spaces in (5) are therefore identified up to the nonzero coefficient on the stated inputs. Choose the dual of (4) to extend the indicated functional on that subspace and vanish in other $z$ degrees. Only $k=3$ at order three can produce its $z$ degree.

For completeness consider the entire next differential in the $\eta_0\eta_1\eta_2$ projection at $N=0$. It is the quadratic action on the adjoint representatives. The first Koszul equations were in $H$ alone, with their independent exterior coordinates of order four. The adjoint differential fixes $H$ and has no linear term on those order-four vector coordinates. Thus correcting a lift by the Koszul primitive of an error divisible by the equations adds no term in this projection. Ordinary adjoint boundaries project to zero. One can equivalently choose the form representatives $dz\wedge dV$ and the vectors $Y_p$ directly at the exceptional point. All these forms wedge to zero.

* A new exterior letter must supply $\eta_2$, except for bracket terms. The vectors $Y_p$ commute at $R_3$, and $[Y_2,\partial_i]$ for a horizontal translation has order five. No such bracket projects to a retained vector or to one of the supported vector pairs of orders two and three. Brackets involving $Y_1$ alone cannot supply $\eta_2$.
* The order-six field $Y_2$ cannot vary $H$, a low pole coordinate, or the low residue pairs. Thus there is no derivative of the chosen coefficient along the base, and no trace from those pairs. On an order-$j$ spectator its input would have order $j-5$. For $j<5$ this is absent, and for $j=5$ it is a constant form with potential $P_1(x)$, whose variation (5) vanishes. The corresponding compensating vector in that case has order four, so it does not change a low residue pair.
* The remaining term is (5) on (4). No other allowed exterior triple or positive normal layer is needed in the invariant target. In the normal-degree-zero projection the term is precisely the starting monomial times $3/4$, up to the common cochain sign. This construction on polarized tensors works also with repeated low slots.

## Global sections and higher steps

We detail the passage from the last local calculation to global coefficients. The next differential on the adjoint page is first order in base coefficients. This follows directly from the derivation on the original cochains, since both earlier steps are linear over the base after the Koszul equations. Its symbol on a coefficient is multiplication by the projected differential of that coefficient. Let $\mathcal K$ be the kernel of this symbol in the source of the incoming differential. This is a coherent submodule, and the differential on it is linear over $\mathcal B$. The local cycles just constructed belong to $\mathcal K$ even near $\mathcal Y$. Indeed the only vectors that can vary $H$ have orders at most three. After the adjoint reduction the only possible exterior factors from them are $\eta_0,\eta_1$, already present. The horizontal translation residues are full, and multiplication by a paired coordinate vanishes on the corresponding residue.

The image of this incoming differential is torsion, since away from $\mathcal Y$ the adjoint page has only the single translation factor $\eta_0$ after the four horizontal residues, hence only odd $d-P$. Write $\mathcal T$ for the base torsion of the target and $\mathcal I$ for the ideal of $\mathcal Y$. The calculation (2) shows that $\mathcal T$ is supported on $\mathcal Y$ and has a finite normal filtration. In each local frame its layers are constant-rank modules on $\mathcal Y$ as above. In particular (3) excludes invariant sections of $\mathcal I\mathcal T$, layer by layer.

On $\mathcal Y$ the vertex line of the cone $R_3$ is intrinsic, since the transverse cubic is smooth. This gives the splitting into the horizontal hyperplane and that line, with the torus used in (3) acting algebraically in those frames. The admissible weights of $\mathcal T/\mathcal I\mathcal T$ form subbundles there. The preceding replacement is a local algebraic lift of every allowed tensor into $\mathcal K$ modulo the target ideal. In fact the injections in (5) have constant ranks and split locally, and the normal-degree-zero computation uses no choice of derivatives of the lift. The same calculation with unrestricted coefficient functions in these frames gives the lift of local sections. Thus every invariant target section modulo $\mathcal I\mathcal T$ belongs to the image sheaf of this linear map. Affineness gives a global lift, and reductivity of $SL_5$ and the grading torus gives one at the required invariance and weight. Any invariant remainder lies in $\mathcal I\mathcal T$ and vanishes. This proves that all possible adjoint torsion is removed in the bidegree of (1).

Finally on the Morse open the adjoint page is already final by the [relative parity calculation](../quadratic/common.md#comparison-with-supported-cochains). A class restricting to zero must therefore have an adjoint leading coefficient vanishing on this dense open, hence a torsion coefficient. The incoming calculation removes it. Repeating in the finite signed filtration proves (1), including classes with lower or higher terms. No extension across the singular transverse cubics is used.

Run `python3 -IB zero-transverse.py | cmp - zero-transverse.log` here.
