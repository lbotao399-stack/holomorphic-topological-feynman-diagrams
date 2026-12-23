# Restriction of the odd coefficient at zero first jet

Write $E=E(5|10)$, $\mathfrak h=\mathfrak{sl}_5$, $f=F_0$ and $A=F_1$. Use the ambient opens of the [regular common factors](../quadratic/common.md) and the [simple-root quadratic pencils](../quadratic/comparison.md). For either open $\mathcal U$, restriction is zero:
$$
 H^{15}_{f,A}(E,\mathfrak h)_{20}
 \longrightarrow H^{15}_{f,A}(\mathcal U,\mathfrak h)_{20}.
 \tag{1}
$$
This concerns classes already lifted to simultaneous support. It leaves the singular quadratic locus and the passage from nonzero first jets to zero first jet open.

In both [comparisons](../quadratic/comparison.md#the-two-calculations-on-the-model) the relative calculation injects into the absolute one on the open. Indeed the filtered map from horizontal invariants keeps the same coefficient in linear-field degree zero, and the absolute calculation has no subsequent differential there. For the [common factors](../quadratic/common.md#comparison-with-supported-cochains) the affine resolution gives the same map. Thus we can use absolute tests and project to linear-field degree zero. Equivalently the affine tests on relative classes use horizontal invariants throughout.

## Common factors

For $F_2=dz\wedge dR$ use the [test over moving lines](../quadratic/common-image.md#the-affine-test-over-moving-lines). Its detection and polynomial extension arguments precede specialization of the degree. Write $L$ for the tautological line generated locally by $z$. With translation count five, pole excesses $b,a$ in the constant and first forms, cubic degree $h$, higher degree $n$ and linear-field degree $l$, a leading section has
$$
 15=5+l-a-b+h+n,\qquad
 L^{15+b+a-h-n}=\mathcal O(-5-l).
$$
On the smooth projective quadric of allowed lines the latter has no global sections. Density and the domain property in the moving-line test give (1).

## Simple-root pencils

Use the [two-scalar test](../quadratic/image.md#why-the-test-uses-polynomials)
$F=dU\wedge dV$. The scalars are taken modulo constants, with linear coefficients $u,v$, Hessians $Q,R$ and homogeneous Taylor terms $U_j,V_j$. Write $r,s$ for the Laurent duals to $u,v$, so multiplication by a linear coordinate is minus differentiation in its dual. In linear-field degree zero a nonzero restriction would have a nonzero leading polynomial in
$$
 \left(\mathbb C[Q,R,r,s,(U_j,V_j)_{j\ge3}]/(Qr+Rs)\right)^{SL_5\times SL_2}.
 \tag{2}
$$
The groups act on the spatial variables and the scalar pair. The test selects the largest Hessian degree $q$ after the translation quotient. Its [detection argument](../quadratic/image.md#why-the-scalar-restriction-detects-the-image) applies here before the choice of degrees. In particular the leading dependence at each higher order factors through the quotient by the Lie variations of $F_2$. Regularity in (2) is essential. The Hessian base of the polynomial test deletes only pencils with some nonzero combination of rank at most one, a locus of codimension at least nine.

Let $a$ be the degree in $r,s$ and $n_j$ the degree at Taylor order $j\ge3$. At translation count five,
$$
 \begin{aligned}
 15&=10+\tfrac12(q-a+\sum_{j\ge3}n_j),\\
 20&=-5+\tfrac12(a+3q+\sum_{j\ge3}(4j-5)n_j),\\
 a&=5-\sum_{j\ge3}(j-2)n_j,\qquad
 q=15-\sum_{j\ge3}(j-1)n_j.
 \end{aligned}
$$
Here and below the sums group the Taylor orders. The spatial determinant exponent is $(2q+\sum_{j\ge3}j n_j-a)/5=5$. On a diagonal pencil, the [sign calculation](../quadratic/image.md#restrictions-on-the-individual-taylor-orders) gives one axis sign for each odd higher slot and none for an even slot. Thus
$$
 5\le a+\sum_{\substack{j\ge3\\j\ {\rm odd}}}n_j\le5 .
$$
Only cubic slots remain, with $a+n_3=5$.

Write $D_i=(Q_{ii},R_{ii})$ for the diagonal doublets. The five axes are external labels. On the translation quotient set
$$
                 (r^i,s^i)=z_i(R_{ii},-Q_{ii}).
$$
Under scaling the $i$th spatial coordinate by $t$, the doublet $D_i$ scales by $t^2$ and $z_i$ by $t^{-3}$. All substitutions give polynomials, using an invariant lift through (2) by reductivity.

Polarize the cubic terms. For generic diagonal pencils it suffices to evaluate them on pure cubics $x_j^3 H_j$ with $H_j$ a doublet. Indeed each slot annihilates $(YU_2,YV_2)$ for every divergence-free quadratic vector field $Y$ by [the leading variation equation](../quadratic/image.md#excluding-four-or-fewer-hessians). For three distinct axes the fields $x_jx_k\partial_i$ and $x_ix_k\partial_j$ span the two colours of the mixed cubic. For $i\ne j$ take
$$
        x_i^2\partial_j,\qquad
        x_i x_j\partial_i-\tfrac12 x_j^2\partial_j .
$$
Their images span the two colours of $x_i^2x_j$ modulo pure cubics since $D_i,D_j$ are independent. The sign bound is saturated, so the pure cubics occupy distinct axes, with one $z_i$ on every unoccupied axis. After extracting these $z_i$, scaling gives degree one in $D_j$ on each occupied axis and degree four on every other axis.

For an occupied $j$ write $C(H)$ for the value on $x_j^3 H$, and $C_i(H)$ for the value on $x_i^2x_j H$, keeping the same other slots and the same monomial in the $z_i$. The last two fields give
$$
 C_i(D_j)=0,\qquad C_i(D_i)=\tfrac12 C(D_j).
$$
The first identity implies $C_i(H)$ is a polynomial multiple of the binary determinant $[D_j,H]$. Hence $[D_j,D_i]$ divides $C(D_j)$ for each $i\ne j$. The four pairwise nonassociate irreducible factors have total degree four in $D_j$, whereas $C(D_j)$ has degree two. Thus $C(D_j)=0$. Each pure slot contributes a factor $[D_j,H_j]$ with no further dependence on $D_j$.

Two occupied axes can now be exchanged together with their polarized slots. The resulting expression is symmetric, contradicting the odd determinant exponent unless it vanishes. With one occupied axis, the remaining alternating four quartics transform as $\Lambda^4\operatorname{Sym}^4\mathbb C^2$, isomorphic to $\operatorname{Sym}^4\mathbb C^2$ under $SL_2$, with no invariant. With no occupied axis the alternating five quartics give a single line. Its value is a multiple of
$$
                 \prod_{i=1}^5 z_i\prod_{1\le i<j\le5}[D_i,D_j].
 \tag{3}
$$
The products run over the axes and their unordered pairs. Diagonalization on the dense simple-root open and the domain property of (2) determine the class from this value.

## One quadratic vector

To test (3), extend the scalar substitution to
$$
              X=\tau+\omega x+Y,\qquad F=dU\wedge dV,
$$
where $\tau$ is the translation ghost, $\omega$ the traceless linear ghost and $Y$ a divergence-free quadratic ghost. Quotient by all products of two $Y$ coefficients. This is a chain substitution. The scalars transform by minus Lie differentiation modulo constants, $F\wedge F=0$, and the only higher vector term is quadratic in $Y$. Retain the full linear differential, including the term from $[\tau,Y]$ in the variation of $\omega$.

This enlarged test still has polynomial representatives in the degree needed. Count every scalar coefficient once, including the Hessians, with signed powers on the Laurent row. The differential preserves this count. At (3) it is $15-5-10=0$, with the last ten from the simple poles. The support shift is ten, so the exterior plus sheaf degree is five at ordinary degree fifteen. For each exterior count the ten-coordinate Laurent row is free over the Hessian polynomial ring. Across the deleted locus of codimension at least nine its sections extend and higher sheaf cohomology vanishes in degrees one through seven. The Čech spectral sequence therefore computes this degree by polynomial cochains, also with one $Y$. This argument uses the absolute test, where the linear ghosts are ordinary exterior variables.

At $Y=0$ the polynomial calculation in degree five is the translation quotient with no linear ghosts. Indeed the leading translation sequence $Qr+Rs$ is regular, and its cohomology is concentrated in translation count five. The remaining linear differential gives the invariant quotient. By reductivity choose a representative $\tau^1\cdots\tau^5 f$ with $f$ invariant under both groups. Lift the change by a boundary to the enlarged test by using the same primitive there. Write $f_0$ for the term in $f$ involving only $Q,R,r,s$, and $f_1$ for the term linear in the cubic pair with no other higher inputs.

In the coefficient of one $Y$ and five translations with no $\omega$, the variation of $f$ by $Y$ must be a translation boundary. At vanishing higher scalar jets that boundary belongs to $(Qr+Rs)$, since only the translation of the linear terms survives. Here $U_2=x^{\mathsf t}Qx/2$, $V_2=x^{\mathsf t}Rx/2$. The variations of these quadratics use $u(Y),v(Y)$, and those of the cubics use $YU_2,YV_2$. Thus, on $Qr+Rs=0$,
$$
 -\sum_{\substack{1\le i\le j\le5\\1\le k\le5}}
  (\partial_i\partial_jY^k)
  \left(\partial_{Q_{ij}}\partial_{r^k}
            +\partial_{R_{ij}}\partial_{s^k}\right)f_0
       +f_1(YU_2,YV_2)=0 .
 \tag{4}
$$
The sum uses independent symmetric Hessian entries and vector components. The relative sign is from the Laurent pairing.

No homogeneous variation equation is assumed for $f_1$. Nevertheless its pure cubic value on the diagonal is zero. The coefficient after extracting the four $z_i$ is alternating of degree four on each of the other axes and linear in each of $D_j,H_j$. The four quartics give $\operatorname{Sym}^4\mathbb C^2$, whereas the two doublets give only $\operatorname{Sym}^2\mathbb C^2$ and a scalar. Their product has no $SL_2$ invariant. This polynomial identity holds also at repeated eigenvalues.

## A polynomial lift and a double eigenvalue

Define $\Psi$ as the determinant of a fifteen by fifteen matrix. Its first ten columns are
$$
 \begin{pmatrix}
 Q&0\\ R&Q\\ 0&R
 \end{pmatrix}.
$$
For the last five columns put
$$
 (E_0,E_1,E_2)=\left(Rr,\tfrac12(Rs-Qr),-Qs\right),\qquad
 M_{jh}=\frac{\binom2j\binom2{h-j}}{\binom4h}\,E_{h-j}
 \quad(0\le j\le2,\ 0\le h\le4).
$$
Here $M_{jh}$ is a five-entry column block, zero outside $0\le h-j\le2$. This is invariant under the two special linear groups. In fact for the colour doublet $L=\mathbb C^2$ the first columns multiply by the pencil from spatial vectors tensored with $L$ to covectors tensored with $\operatorname{Sym}^2 L$. The three $E_j$ are the symmetric product of the rotated pencil $(R,-Q)$ with the dual pair $(r,s)$, contracting the spatial slots. The last columns polarize $\operatorname{Sym}^4 L$ into two symmetric squares and contract the second with this dual quadratic. These are equivariant operations in determinant-one representations.

On the diagonal the wedge of the two pencil columns of axis $i$ gives the row $(R_{ii}^2,-Q_{ii}R_{ii},Q_{ii}^2)$. The three $E_j$ on that axis give $z_i$ times the same row. The binomial convolution gives (3) by the Vandermonde determinant, with orientation checked in the replay. Thus $f_0-c\Psi$ belongs to $(Qr+Rs)$ for a scalar $c$. Choose an invariant preimage under the leading translation differential by reductivity and subtract its full boundary in the enlarged test. This sets $f_0=c\Psi$ exactly. It may change $f_1$, whose pure cubic value still vanishes by the preceding argument.

Take
$$
 \begin{aligned}
 Q&=\mathbf1,\quad R=\operatorname{diag}(0,0,1,2,3),\\
 r&=(0,0,1,2,3)^{\mathsf t},\qquad s=(-1,-1,-1,-1,-1)^{\mathsf t},\\
 Y&=x_1^2\partial_2-x_1x_2\partial_1+\tfrac12 x_2^2\partial_2 .
 \end{aligned}
$$
This point lies on $Qr+Rs=0$ in the large Hessian open. The field has zero divergence and $(YU_2,YV_2)=\tfrac12 x_2^3(1,0)$. Write
$$
 B_{ij,k}=
     (\partial_{Q_{ij}}\partial_{r^k}
         +\partial_{R_{ij}}\partial_{s^k})\Psi .
$$
The [exact determinant calculation](zero-regular.py) gives
$$
 B_{11,2}=108,\qquad B_{12,1}=-108,\qquad B_{22,2}=0.
$$
For each mixed derivative it sums single-column mixed variations and ordered distinct-column variations. Equation (4) requires
$$
       0=c(2B_{11,2}-B_{12,1}+B_{22,2})=324c .
$$
This eliminates (3), completing (1).

Run `python3 -IB zero-regular.py | cmp - zero-regular.log` here.
