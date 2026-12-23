# Common-factor quadratic restriction at eighth order

The zero restriction of [the seventh-order calculation](common-image.md) also holds at order eight:
$$
           H^{25}_{f,A}(E(5|10))_{65}
                    \longrightarrow H^{25}_{f,A}(\mathcal U)_{65}
          \qquad\text{is zero}.                                \tag{1}
$$
This is the full regular common-factor open $\mathcal U$ of [the cubic calculation](common.md), with support retained. It removes this open from the source of the ordinary image by the support exact sequence. It does not address singular cubic factors or the other quadratic components.

At $T=13$ the preceding argument excludes $l\ge5$. In the remaining degree $l=3$ the moving-line coefficient is a section of $\mathcal O(2)$ on the quadric $z(p)=r(z,z)=0$. Keep the letters of that argument. The cubic $R$ satisfies $r\mathbin{\lrcorner}R=0$, and the coefficient is invariant under $R\mapsto R+z^3$. The polynomial degrees obey
$$
        h-b=17+a-n,\qquad
        a+2b+\sum_{j\ge3}(j-2)n_j=17,\qquad
        n=\sum_{j\ge3}n_j .                                    \tag{2}
$$
The sums count higher Taylor slots of form order $j$, whose scalar potentials have degree $j+1$. We first prove $h-b\le14$, then exclude the remaining terms, all with $n\ge3$.

## Eight cubic arguments

Use the spatial vector space $E_0=W^*$ and fix nondegenerate $r\in\operatorname{Sym}^2 E_0$. Let $A_r$ consist of the cubic polynomials killed by contraction with $r$, and $B_r$ of the quadrics killed by that contraction. Write $K_p$ for the kernel of the surjection $A_r\to B_r$ by contraction with a nonzero vector $p$. Its surjectivity is proved in [the line-degree-zero case](common-image.md#vanishing-also-at-line-degree-zero). For generic $p$ the moving quadric $D_p$ is a smooth surface $\mathbb P^1\times\mathbb P^1$, and $K_p$ is spanned by the cubes of its covectors.

Polarize the $h$ cubic arguments of the section. We claim that inserting eight elements of $K_p$ gives zero. Insert $z_1^3,\ldots,z_8^3$ with $[z_i]\in D_p$ and leave every other argument fixed. The value, as a function of the moving line and the eight chosen lines, has bidegree $(2,2)$ in $z$ and $(3,3)$ in each $z_i$. It vanishes when $z=z_i$ by invariance under adding $z^3$ to $R$. For eight generic points there is a unique line of bidegree-$(2,2)$ sections vanishing at all of them. Its generator is the determinant of the nine evaluations at $z,z_1,\ldots,z_8$ on a basis of the nine-dimensional section space.

The proportionality factor to this determinant is regular on the eightfold product. In fact the locus of eight dependent evaluation vectors has codimension at least two. To verify the dimension assertion inductively, a generic set of at most seven independent points leaves a linear system with finite base locus. This holds for some seven independent points by intersecting two general $(2,2)$ divisors. The eight transverse intersection points impose seven independent conditions by the ideal sequence of a complete intersection, using $H^1(\mathcal O(-2,-2))=0$. Take seven independent evaluations among them. Subsets preserve finiteness of the base locus. Now given $i-1$ independent points with $i\le8$, placing the next point in the generic base locus has codimension two. On the exceptional locus of earlier independent points the base locus still has dimension at most one, giving total codimension at least two. Dependent earlier points are already covered by induction. This proves the assertion. Thus the ratio, regular off that subset by a nonvanishing minor, extends by normality.

The ratio is alternating in the eight points since the original tensor is symmetric. Its bidegree is $(1,1)$ in each point. It therefore belongs to the eighth exterior power of a four-dimensional space and is zero. This proves the claim.

## Varying the vector $p$

Over $\mathbb P(E_0)$ let $\mathcal Q$ denote the quotient of the constant vector space by the tautological line. The sections of $\mathcal O(2)$ on $D_p$, varying with $p$, form the bundle $\mathcal F=\operatorname{Sym}^2\mathcal Q/\langle r\rangle$ by the relative quadric sequence. This formula also holds at degenerate restrictions of nondegenerate $r$. Similarly
$$
     K^*=\operatorname{Sym}^3\mathcal Q/(r\mathcal Q),\qquad
     0\longrightarrow B_r^*\otimes\mathcal O(-1)
        \longrightarrow A_r^*\otimes\mathcal O
        \longrightarrow K^*\longrightarrow0 .
$$
Indeed the annihilator of $K_p$ consists of multiples of $p$ and $r$ in degree three. The section is of degree $b$ in $p$ at fixed cubic and higher inputs. Filter its $h$ cubic slots by the displayed sequence. The leading nonzero coefficient with $k$ arguments from $K_p$ would give a section of
$$
       \mathcal O(b-h+k)\otimes\mathcal F\otimes
                    \operatorname{Sym}^k K^*
$$
times constant factors from the other arguments. The previous calculation gives $k\le7$. Here $k$ is a slot count in this calculation alone. Left exactness on global sections suffices for this implication.

Restrict to a general rational normal quartic in $\mathbb P(E_0)$. The pullback of $\mathcal Q$ is $\mathcal O(1)^4$. Indeed for the parameter vector $(u^4,u^3v,u^2v^2,uv^3,v^4)$ the quotient matrix has rows with adjacent entries $(-v,u)$. Every splitting summand of $\mathcal F$ on this curve has degree at most three and every summand of $K^*$ has degree at most four. To check the bounds, the two quotient presentations on the curve are
$$
 \begin{aligned}
 0&\longrightarrow\mathcal O\longrightarrow
                    \mathcal O(2)^{10}\longrightarrow\mathcal F\longrightarrow0,\\
 0&\longrightarrow\mathcal O(1)^4\longrightarrow
                    \mathcal O(3)^{20}\longrightarrow K^*\longrightarrow0 .
 \end{aligned}
$$
Twist the first by $-4$ and the second by $-5$. Injectivity on first cohomology of the left arrows is equivalent by duality to the independence of the three projected coefficients of $r$ in $u^2,uv,v^2$, and of their twelve products by the four coordinates, respectively. For $r=\operatorname{diag}(1,2,3,4,5)$ the [integer checks](eight.py) give nonzero minors of sizes three and twelve. The conditions are open, so hold for a general quartic with any nondegenerate $r$ by change of basis.

A nonzero section remains nonzero on a general such curve, since the family sweeps out the base. Its largest possible degree is $4(b-h+k)+3+4k$. Thus
$$
                  h-b\le 2k\le14 .                              \tag{3}
$$
Equation (2) now gives $n\ge3+a$.

## Higher slots on a curve of bidegree $(1,4)$

For fixed generic $p,r,R$ restrict the moving quadric to a curve
$$
           z(t)=z_0+t z_1+t^4 z_4+t^5 z_5 ,
$$
where the four independent covectors give a Segre frame of the quadric. These curves sweep out the surface. The line-degree-two section becomes a polynomial of degree at most ten. Its coefficients at $t^3,t^7$ must vanish since neither power occurs in a quadratic expression in the four entries $1,t,t^4,t^5$.

For each scalar potential order $d'=j+1\ge4$, let $\mathcal K_{d'}$ be the subbundle of its constant dual space on the parameter line whose generic fibre annihilates the vector variations defining $S_j$. Take the saturated extension on the projective line, so a polynomial section satisfying the generic conditions lies in the subbundle everywhere. This follows by projecting to the locally free quotient. The polarized coefficient is a section of the tensor product of these bundles twisted by degree ten.

A section $T(t)$ of one such factor twisted by degree $e<5$ necessarily annihilates $YR$ for **all** divergence-free homogeneous vectors of order $j-1$, at every $t$. For $Y=w\ell(Z)^{j-1}$ with $\ell(w)=0$, it annihilates $YR$ when $z(t)(w)=0$. For generic $w$ these are five distinct roots, forcing the polynomial of degree at most $e$ to vanish. Such vectors span by the argument in [the previous calculation](common-image.md#vanishing-also-at-line-degree-zero). The coefficient also annihilates
$$
                         z(t)^{d'-3i} R^i,\qquad
                   0\le 3i\le d' .                             \tag{4}
$$
Indeed use the Hamiltonian $h=z^{d'+1-3i}R^i$ and a divergence-free lift with $Yz=h_R$. After subtracting the kernel variation $(h_R,-h_z)$ in [the form calculation](common.md#division), the potential $YR+h_z$ must be annihilated. Here and below $h$ in a Hamiltonian derivative denotes that Hamiltonian, independently of the cubic count in (2).

Use just these necessary equations, defining the corresponding subbundle $\mathcal L_{d'}$ by annihilation of all $YR$ and of (4). We will verify
$$
 \begin{aligned}
 H^0(\mathcal L_{d'}(2))&=0 &&(d'\ge4),\\
 H^0(\mathcal L_{d'}(4))&=0 &&(d'\ge6)
 \end{aligned}                                                 \tag{5}
$$
on a generic curve for the finite orders required. Thus every summand of $\mathcal K_{d'}$ has degree at most $-3$, and at most $-5$ if $d'\ge6$, by splitting on the projective line. With $n\ge3+a$ only $n=3$, $a=0$ can remain. Each potential order is four or five. The second equation of (2) then forces an odd number of order-four slots. Up to order these triples are $(4,4,4)$ and $(4,5,5)$.

In a contributing triple each individual splitting summand has degree $-3$ or $-4$, since a more negative one already takes the total below $-10$. Its inclusion in the constant bundle is therefore an individual section of twist three or four, subject to the necessary equations above. Consequently the triple section lies in the tensor product of the corresponding $\mathcal L_{d'}$ twisted by ten. We check that projection to the two missing coefficients $t^3,t^7$ is injective there.

## Exact calculation of the necessary equations

All assertions needed here are injectivity of finite linear systems with entries polynomial in $R,z_0,z_1,z_4,z_5$. In particular for a triple one can impose the annihilator identities in each slot directly on a degree-ten polynomial, along with the two missing coefficients. It suffices to exhibit a specialization giving injectivity. The data of a generic cubic and four independent frame covectors are allowed. Indeed let $p$ annihilate their span and prescribe the restriction of $r$ to that span to be the Segre equation. Its extensions differ by $p\odot w$ for a vector $w$. For generic $R$ the equation $r\mathbin{\lrcorner}R=0$ determines $w$ uniquely because $p\mathbin{\lrcorner}R$ is invertible. The resulting $r$ is generically nondegenerate. In a basis with $p$ the first axis, choose $r$ the identity, the frame adapted to the transverse null cone and $R=4x_0^3-3x_0\sum_{i=1}^4 x_i^2$ as an example of both invertibilities. Thus the incidence data dominate the space of cubic and frame parameters. A rank specialization itself need not have every geometric regularity of the generic data.

For the specialization use $R=\sum_{i=0}^4 x_i^3$ and the four integral columns in [the replay](eight.py). In the quotient of polynomials by the variations $YR$ the relations
$$
        x_i^2\partial_j P-x_j^2\partial_i P=0,\qquad i\ne j,
$$
come from elementary divergence-free vectors. A monomial with some exponent equal to two modulo three vanishes. Transfer powers of three from that coordinate to any other until its exponent is two, then take $P$ independent of the first coordinate. The other monomials have exponents $b_i+3k_i$, $b_i\in\{0,1\}$. For fixed total degree they reduce to one symbol for each possible $b$, with multiplier
$$
             \prod_{i=0}^4\prod_{a'=0}^{k_i-1}(b_i+1+3a').
$$
This follows by the same transfer between two coordinates. Using only these relations is sufficient, since any additional relations further restrict the dual. Multiplication by $R$ on the symbols of degree $s$ gives the scalar $s+5$ and retains $b$. At degrees $s\ge3$ the residue patterns for $s,s+3$ agree.

Reduce (4) by these multipliers. At each degree $d'$ let $L_{d'}$ be the resulting bundle of annihilators on the parameter line in this symbol model. Expanding the annihilation of (4) on a polynomial of degree at most $e$ gives the following nullities modulo $1009$.

| $d'$ | $e=2$ | $e=3$ | $e=4$ |
|---:|---:|---:|---:|
| 4 | 0 | 7 | 15 |
| 5 | 0 | 1 | 10 |
| 6, 7, 8 | 0 | 0 | 0 |

This gives (5) through the required range because the equations at $d'+3$ include those at $d'$ under the same symbols. Only $d'\le20$ is needed by (2), so the indicated scalar factors are units.

For the ordered triples take a basis of degree-three sections and complete their products by the two linear monomials to a basis in degree four. Since no degree-two sections occur, the first basis gives the summands of degree $-3$ in the splitting of $L_{d'}$. The extra vectors give those of degree $-4$, up to the previously chosen summands. In twist ten the only products are three degree-three sections with a linear monomial, or two degree-three sections with one extra degree-four section. This spans the entire indicated triple section space by the splitting theorem, also over the prime field.

| Ordered potential degrees | Columns | Rank at powers three and seven modulo $1009$ |
|---|---:|---:|
| $(4,4,4)$ | 833 | 833 |
| $(4,4,5)$ | 504 | 504 |
| $(4,5,5)$ | 127 | 127 |
| $(5,5,5)$ | 26 | 26 |

Thus the direct polynomial systems have zero kernel even in these enlarged symbol spaces. Injectivity over the prime field proves the rank lower bound at this specialization in characteristic zero and hence for generic data. No constancy of a kernel dimension under specialization is assumed. The two missing powers eliminate the last triples, proving (1).

## Other primitive degrees

The two additional rows of the table make the result uniform for line degree two. For odd $T\ge11$ with $l=T-10$ the first equality of (2) is unchanged. In the second equality the right side is $T+(3l-1)/2=(5l+19)/2$. The only possible change after (3) and (5) is the parity of the number of order-four inputs in the triple. All four possibilities are excluded in the table. Since $l\le21$ the required potential orders are bounded by $65$. The scalar factors used in passing from $d'$ to $d'+3$ remain units modulo $1009$. Together with the [nonpositive line degrees](common-image.md), this excludes every leading term at $l\ge T-10$. Larger orders can still receive terms at positive line degrees starting with four.

Run `python3 -IB eight.py | cmp - eight.log` with NumPy and python-flint.
