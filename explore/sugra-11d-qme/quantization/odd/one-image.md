# Which low-length overlap classes can extend in rank one?

In the [overlap calculation](one-overlap.md) write $S=U\cup V$ for the smooth or nonzero-quartic open. Let $X$ be the larger open where the three partials of the ternary cubic are linearly independent. It contains $S$, as well as the cuspidal and tangent-conic cubics. Keep the same relative rank-one support, principal weight twenty, and degree fifteen.

There is a restriction-compatible quotient of the complex, defined below, for which the induced images satisfy
$$
 \begin{aligned}
   \dim\operatorname{im}\big(H^{15}(S)\to H^{15}_{\rm low}(S)\big)
           &\ge1516,\\
   \dim\operatorname{im}\big(H^{15}(X)\to H^{15}_{\rm low}(S)\big)
           &\le226.
 \end{aligned}                                                    \tag{1}
$$
Thus at least $1290$ independent directions of the overlap test cannot be reached from a class on the full rank-one locus. The upper bound refers to this quotient only. There is no assertion that all $226$ directions occur, nor that these lengths detect a prescribed physical obstruction.

## Keeping the translations and the shears

Start with the [weighted rank-one frame](one-cubic.md#coordinates-and-the-weighted-filtration). Eliminate the indicated supported pairs including the low $dx$ potentials but keep all the $y,z$ translations and the three shears $z\partial_{y_i}$. The cubic is now
$$
                    Q=Q_3(y)+zN(y)+z^2 M(y)
$$
with **all six** coefficients of the quadratic $N$ and all three of the linear $M$. Write $R=x^2/2+Q$. A ternary cubic on $X$ is reduced, since a repeated linear factor would leave at most two independent variables. Thus the horizontal gradient ideal of $R$ in $x,y$ has height at least three by restriction to $z=0$. The low $dx$ wedges are injective by the [degree-one and degree-two test](one-points.md#a-finite-morse-point).

We spell out the partial reduction needed to define a common filtration. Retain all scalar potentials $dz\wedge dW(z,y)$ modulo potentials in $z$ alone. In particular do **not** quotient fourth-degree potentials by quadratic vector variations. Pair away non-pure form directions and the positive powers of $x$ as follows.

* Horizontal division through exterior degree two gives closed forms in the wedge kernel as $du\wedge dR+dz\wedge dW$. The horizontal relation on $u$ is $u\in\mathbb C[z,R]$, by division in degree one. Consequently at each spatial weight the rank of the wedge and the number of independent $u$ directions are constant over $X$. Use vector fields with specified $z$ component and horizontal divergence compensation to remove those $u$ directions.
* For the remaining powers of $x$ use the [horizontal compensation](one-cubic.md#linear-calculation-at-the-weighted-form) decreasing the $x$ power by two. The removed multipliers and the $x$ powers form triangular blocks. The low support blocks are just the preceding supported pairs. In the higher blocks the scalar coordinates and their differential, or the wedge ghosts and their differential, are ordinary contractible pairs. Use the count contraction as in the [formal calculation](triangle-nonlinear.md#computing-the-required-higher-actions). One can split at $N=M=0$ first, respecting the two spatial weights, and continue in $N,M$. Their negative $L$ and zero $E$ make the expansion finite at fixed weights.
* Splittings of the constant-rank maps can be made on the affine bundles of their linear splittings. Use the relative de Rham resolution on these bundles before eliminating the pairs, as in the [frame comparison](rank-three.md#taking-the-relative-frame-before-separating-the-translations). In a split chart this just adjoins coordinates and their differential. Changing charts differentiates the coordinate change as well. The scalar and vector blocks at the base are the same invertible blocks after adjoining the differential forms. De Rham contraction in the affine fibres gives the comparison on the length-preserving step and then on the finite filtration. This implements the reduction over $X$ and its restrictions with the same choices. One can take only the finitely many homogeneous blocks needed at the weights in question.

The even field with exterior coordinates zero is exactly the pure form with these potentials, since its self-wedge vanishes identically. Thus in the reduced differential the scalar variation starts with one exterior coordinate, and the vector variation starts with two. This includes the differentials of splitting parameters. Indeed the wedge of a correction of exterior count two with the base lies in the eliminated wedge image in the two-ghost equation. The two leading actions are the tangent action and the bracket of moving lifts modulo wedges, as in [formula (1) there](triangle-nonlinear.md#computing-the-required-higher-actions).

Here are the low residual vector spaces before taking their action on the retained scalar potentials. A vector $Z$ has $Zz$ in $\mathbb C[z,R]$, since its variation is a pure potential. A spatial weight on vectors computed with weights $3,2,2$ on $x,z,y$ is even modulo the eliminated wedges. To check the odd case, $Zz=0$ and $ZR$ must be zero, since a potential independent of $x$ has even weight. Its $y$ components are odd in $x$. If the highest term is $x^m Y(y,z)$, tangency fixes the associated $x$ component to $-x^{m-1}YQ$. Divergence gives $\operatorname{div}_yY=0$. Write its contraction with the three-dimensional volume as $d_y\alpha$. Subtract the wedge with horizontal contraction $d_hR\wedge d_h(x^{m-1}\alpha)$, with sign chosen to cancel the top term. Descending in $m$ proves the assertion.

Let $c$ be half this even vector weight and let $h$ be the $z$ exponent including $-1$ for a $z$ derivative. These agree with the [weight table](triangle.md#the-weights) on the indicated representatives. At $c=-1$ the fields are the four translations. At $c=0$ the linear fields, modulo the omitted Levi algebra, are the three shears. At $c=1$ the fields are precisely the space $G$ in [the fourth-degree variation](one-overlap.md#the-fourth-degree-test) modulo the three wedge directions $\nabla_y Q\times a$ for constant triples $a$. In fact the $z$ component is $u z^2$, the $x$ component is $-uzx$ and the quadratic $y$ field has divergence $-uz$. The three wedge directions are the image of the $dx$ constant potentials. Other retained vectors have $c\ge2$. The shears act on the quotient of $G$ by their ordinary bracket and the change of $Q$. The wedge subbundle is stable under this combined action. For an upper bound on sections of the dual quotient it suffices to use all of $G^*$.

## The quotient of the complex

Count in $s$ all exterior factors, including de Rham or resolution degree in addition to the retained vector ghosts. The fixed pair residues are excluded. Such an auxiliary degree has $c=h=0$. Use the same scalar $c,h$ as in the triangle table and include the base powers of $N,M$ with $c=0$, $h=1,2$. Let $C,K'$ be the sums of $c,h$. At ordinary degree $d$ the two weight equations are
$$
                    4C-5s=54-5d,\qquad 2K'=24-d+s .
 \tag{2}
$$
Indeed the paired $x$ translation gives two units of degree minus weight, and twelve remaining supports give twelve. The simple poles have $E=60,L=81$. Subtract these from $E=44-5(d-14)$ and $L=\tfrac32(20-d+14)$.

In degrees thirteen through sixteen the smallest possible $s$ is $d-10$. The next smaller count would have $C=-4$ with fewer than four translations. Project to $s=d-10$, so $C=1,K'=7$. This keeps precisely the differential increasing $s$ by one. Larger counts form a subcomplex since the reduced differential raises the count by at least one. More generally one can quotient by $s-d>-10$, giving the same terms here.

For the second filtration use signed scalar length outside the cubic base, excluding the twelve reference simple poles, plus the count of vectors other than the three shears. Auxiliary resolution degrees have length zero. Denote the sum by $\sigma$. The differential preserves or increases $\sigma$. Indeed the shears act on the base and linearly on all the deviations. The other vector variations at the base replace one deviation by a vector ghost, including the derivatives of the low inverse powers. The brackets with one shear act linearly on the other vectors. The shears commute. All other terms have positive increase, apart from the change of linear frames in a resolution. One can check these statements before solving the equations for the linear pairs by assigning the same length to the two mates. The paired blocks at positive or negative counts then have the same leading terms. Fixed paired residues have net length zero.

Keep $\sigma\le1$ by quotienting out larger length. This and the exterior projection define the low complex in (1). Both operations commute with restriction. The filtrations are finite here. As in the [affine finiteness argument](one-quartic.md#the-base-and-the-two-completions), $E$ bounds positive orders and Laurent excesses and $L$ bounds $N,M$ once these are fixed. Powers of $Q_3$ are retained in the coefficient sheaf.

On $S$ the shear and three $y$ translation pairs can instead be taken first on the preserving step. The shears pair with cubic directions of length zero. The three paired $y$ translations contribute three fixed units of exterior count. The four translations with scalar length $q$ in degree fourteen have full signed length $-12+4+q=-9+1+q$. Thus $\sigma=4+q$ and in the convention of the overlap calculation the cut is
$$
                             q\le-3 .
$$


On the smooth overlap the three lengths of the [overlap computation](one-overlap.md#the-three-lengths) all lift from the full group in degree fourteen, so their leading sections are present in the low projection too. The upper bounds by regular sections on the chart images use only the preserving equations in these lengths. They apply equally to the low complex. There is no earlier incoming higher map to a one-vector component since the scalar translation is injective. Applying the same filtered Čech bound to the low complexes proves the first inequality of (1), by naturality of the connecting map in (2) of the overlap calculation.

## The four translation equations

We now bound $H^{15}_{\rm low}(X)$. On the length-preserving step filter by the number of positive-cost vector ghosts, with their introduction increasing the filtration. The part with no increase consists of the translation equations, the shears and the coefficient bundle differentials. The translation equations can be taken first by the filtration by shear and resolution degree. At this step the translations act on the inverse first-potential powers only. Translation of a deviation outside the base would increase $\sigma$. The action on positive vector ghosts by a translation, or a bracket between two positive vectors, would also increase $\sigma$.

Use the four-variable cubic $Q$ above and let $R_2$ denote the quadratic dual of the low first potentials, with no $z^2$ component. The equations are the four pairings
$$
                       \langle \partial_i Q,R_2\rangle ,
                \qquad i\text{ running over }y_1,y_2,y_3,z .
 \tag{3}
$$
Equivalently they are contraction of the cubic with the quadratic dual. Denote the quotient algebra by $A$. The three low constant duals are separate. Write $r,t$ here for the full quadratic and $zy$ parts of $R_2$.

These four equations form a regular sequence even on every fibre of fixed $Q_3$. For $t\ne0$ the first three equations are independent in $N$ since a symmetric matrix can send a fixed nonzero vector to any vector. The fourth is independent in $M$. At $t=0$ three conditions are already imposed. If $r\ne0$ the fourth equation is nontrivial in $N$, and $r=t=0$ has codimension nine. This proves the height and hence regularity in the polynomial ring. The translation cohomology has the full four translation ghosts and the quotient by (3).

At fixed scalar budgets these quotient spaces are vector bundles over the affine space of $Q_3$. Indeed the finite homogeneous strands of the Koszul resolution are exact off the last place on every fibre. Their ranks and the quotient ranks are constant by induction on that resolution. One can use the quadratic dual degree and $h$ for the strands, keeping $Q_3$ as coefficients. The complement of $X$ has codimension four in the ten cubic variables. Cubics depending on at most two variables use at most two parameters for a two-plane and four for its cubic. Thus global sections of these bundles on $X$ extend to the entire affine space, and their first cohomology vanishes by depth. The same holds after tensoring by fixed test spaces. For the dual quotient of $G$ only global sections will be needed, and they embed in the sections with $G^*$.

In degree fifteen one exterior degree is left after the four translations. The possibilities on the next steps are as follows.

* With no positive vector there is one shear or resolution degree. The first sheaf cohomology just shown to vanish leaves only the first cohomology of the three shears on global sections. The effective scalar budgets after translations are $5,8$, including the $h=1$ of the shear. The length cut leaves precisely (4) of the [overlap calculation](one-overlap.md#the-three-lengths), now with the full low quadratic dual and all fourth-degree tests.
* With one positive vector, the length bound requires cost one. Indeed $\sigma\le1$ requires at least four extra Laurent powers since there are five counted ghosts. This leaves exactly four first-potential excesses, no linear excess and no higher test. Only shear-invariant sections with the dual of the quadratic vector quotient can contribute. We use the larger space $G^*$.

These are upper bounds before taking the positive-vector differential or any higher length increase. In particular there is no commutation assumption between the higher differential and multiplication by base functions.

## A four-dimensional character calculation

Put $Y=P^*$ for the three ordinary linear coefficient tests and $W=Y\oplus\langle z^*\rangle$ for all four. Write $[k]$ for a shift of $z$ weight by $k$, giving $z^*$ weight one. The shears act on $W$ by sending $z^*$ to $Y$ and killing $Y$, with an immaterial common sign. Their Lie algebra is the upper-right nilradical $\mathfrak n$ for the $3+1$ parabolic. The remaining frame conditions are $SL(Y)$ invariance and the central homogeneity.

Restore both the pure $z^3$ coefficient and the missing quadratic dual component $\rho$ of $z$ weight $-2$. Let $B_{a,b}$ be the quotient by the four full contractions at degree $a$ in the cubic and $b$ in the quadratic dual. Before quotienting these are symmetric powers of $\operatorname{Sym}^3 W$ and $\operatorname{Sym}^2W^*$, respectively. The contractions span $W$. They and then $\rho$ form a regular sequence, by (3) on $\rho=0$ and the extra free cubic coefficient there. Let $B'$ denote the quotient by $\rho$. There are exact sequences of shear modules
$$
 \begin{aligned}
    0&\longrightarrow B_{a,b-1}[-2]
       \xrightarrow{\rho} B_{a,b}\longrightarrow B'_{a,b}\longrightarrow0,\\
    0&\longrightarrow A_{a,b}\longrightarrow B'_{a,b}
       \xrightarrow{\partial_{Q_0}} B'_{a-1,b}[3]\longrightarrow0 .
 \end{aligned}                                                   \tag{4}
$$
Here $Q_0$ is the $z^3$ coefficient. The derivative commutes with shears, and is onto since this variable is free after setting $\rho=0$.

For reference, in the shear cohomology of a $GL(W)$ representation of highest weight $\lambda=(\lambda_1,\lambda_2,\lambda_3,\lambda_4)$ the $GL(Y)$ highest weights and $z$ weights are
$$
 \begin{array}{c|c|c}
 i& GL(Y)&z\\\hline
 0&(\lambda_1,\lambda_2,\lambda_3)&\lambda_4\\
 1&(\lambda_1,\lambda_2,\lambda_4-1)&\lambda_3+1\\
 2&(\lambda_1,\lambda_3-1,\lambda_4-1)&\lambda_2+2 .
 \end{array}                                                     \tag{5}
$$
This is Kostant's nilradical cohomology formula, moving one entry of $\lambda+(3,2,1,0)$ to the end and subtracting the shift. The sum of the four entries in $B_{a,b}$ is $3a-2b$.

### No fourth-degree test

Let $f$ count the constant Laurent excesses. The extra tensor is $\operatorname{Sym}^f Y^*$. The budgets and central weights give
$$
                   f=0,1,2,\qquad a=13-f,\qquad b=5-2f .
$$
For example the reference poles and four translations have central weight $72+6-3=75$. Each quadratic low excess contributes $4$ or $11$, each linear excess contributes $5$, and the cubic coefficients contribute $-3,-10,-17$ in order. The shear ghost contributes $-7$. Using total $z$ weight eight after translation gives the displayed $a$.

We need $H^1(\mathfrak n,A_{a,b})$ at $z$ weight eight, paired with the extra tensor. By (5) the first cohomology of any full $GL(W)$ representation cannot pair this way, since its last two $GL(Y)$ entries differ strictly. Thus by (4) the bound is the sum of the following two terms.

* The zeroth cohomology of $B'_{a-1,b}$ at weight five gives the multiplicity of $(7+f,7,7,5)$ in $B_{a-1,b}$ minus that of $(7+f,7,7,7)$ in $B_{a-1,b-1}$.
* The second cohomology of $B_{a,b-1}$ at weight ten gives the multiplicity of $(7+f,8,8,8)$, taken as zero if not dominant.

The [integer characters](one-image.log) give $22-1+0=21$, $18-0+3=21$ and $3-0+1=4$.

For these three terms the numbers are exact at this step. In fact the omitted neighbours in the two long exact sequences vanish. At weight eight the putative invariant in zeroth cohomology of $B_{a,b}$ would have weight $(7+f,7,7,8)$. The second cohomology in the same module would require $(7+f,6,8,8)$. At weight five the first cohomology of $B'_{a-1,b}$ could only come from $(7+f,5,8,8)$ in the shifted source. None is dominant. No positive vector can act on these terms at fixed length since there are no fourth-degree tests and the linear excess is unchanged.

Moreover these individual graded classes restrict injectively from $X$ to $S$. On the no-test summand the translation quotient leaves the shear complex starting in degree zero before the one shear or resolution degree. Its terms are vector bundles over the full ternary coefficient space as above. Sections on $S$ extend to $X$ since the omitted locus has codimension at least two. Indeed the singular-cubic hypersurface is irreducible by the incidence of a marked singular point, and its triangle has nonzero quartic. A degree-one cocycle of global sections becoming exact in hypercohomology must already have a global degree-zero primitive. This follows from the first two columns of the Čech complex since there is no term in negative degree. That primitive extends, proving the injection. This concerns the length-preserving equations only. The first row alone already has $21$ independent directions at this step, so one cannot exclude this restriction by a weight mismatch.

### One fourth-degree test

Here $(a,b)=(11,4)$ and the extra test module $L$ is the kernel of $\operatorname{Sym}^4 W\to[4]$ dropping the pure $z^4$ potential. In the invariant summand, the first and second cohomologies of full $GL(W)$ representations vanish by (5). Apply the second sequence of (4) tensor $L$. An upper bound for the required first cohomology is the sum of
$$
        \dim H^0(\mathfrak n,B'_{10,4}\otimes L)_{5},
        \qquad
        \dim H^1(\mathfrak n,B'_{11,4}\otimes L)_{8}.
$$
The second number is at most $13$ by the pure $z^4$ sequence. Indeed the full fourth power in place of $L$ has zero first cohomology by the first sequence in (4), and $H^0(\mathfrak n,B'_{11,4})_4$ gives $13$.

For the first number, the full fourth power gives $194-9=185$ by the multiplicities of $(7,7,7,5)$ and $(7,7,7,7)$ after tensoring the two full modules with $\operatorname{Sym}^4 W$. The projection to $H^0(\mathfrak n,B'_{10,4})_1$ is onto. First lift the desired coefficient through $B_{10,4}$ by (4). Each contributing representation of weight $(7,7,7,1)$ is
$$
                    (\det W)^7\otimes\operatorname{Sym}^6 W^* .
$$
Write $z$ for the covector dual to $z^*$ in $W$ and suppress the determinant factor. The desired highest coefficient $z^6$ lifts to $z^2\operatorname{id}_W^4$ in the tensor with $\operatorname{Sym}^4W$, using the identity in $W^*\otimes W$ and symmetrizing on both sides. It is shear invariant and has the required pure projection. This subtracts $18$ by the multiplicities of $(7,7,7,1)$ and $(7,7,7,3)$ in the first sequence of (4). Thus the total bound is $185-18+13=180$.

### One quadratic vector

Here $(a,b)=(12,4)$. In fact the candidate invariant sections with $G^*$ vanish. There is a shear-equivariant exact sequence
$$
         0\longrightarrow Y\longrightarrow
           \operatorname{Sym}^2 W\otimes Y^*
           \longrightarrow G^*\longrightarrow0 .
 \tag{6}
$$
To see it on vectors, write the $y$ component as $V(y,z)$ with $\operatorname{div}_y V=-u z$. Replace it by $V-u z y$, whose divergence is $-4u z$. This identifies $G$ with the quadratic $y$ fields whose divergence has zero component linear in $y$. In fact the bracket with $z\partial_a$ has $y$ component $z\partial_a V-u z^2 a$ and zero $z$ component, so the new variable has the ordinary shear action. Dualizing gives (6).

First tensor (6) with $B'_{12,4}$ and take weight eight. The middle term has no shear-invariant $SL(Y)$ scalars. For the full module the required highest weight would be $(8,7,7,8)$, and the possible first-cohomology correction from the shifted source in (4) cannot pair with $Y^*$ by (5). Consequently the desired zeroth cohomology injects into the first cohomology with the extra tensor $Y$. In the full $B_{12,4}$ the latter requires $(7,7,7,7)$, of multiplicity one. The second-cohomology correction from $B_{12,3}$ would require $(7,8,8,7)$, which is not dominant.

This one-dimensional upper bound is realized before dropping $Q_0$. Let $p$ span that copy of $(\det W)^7$. It survives modulo $\rho$, since its being a $\rho$ multiple would give a shear-invariant scalar in $B_{12,3}$ of weight nine, requiring $(7,7,7,9)$. Multiply the resulting section by the functional on $G$ extracting $u$. This functional is shear invariant of weight one, giving the claimed line.

For it to belong to $A_{12,4}\otimes G^*$ one would need $\partial_{Q_0}p=0$ modulo $\rho$. Now fix a nondegenerate quadratic dual $R_2$ in the full four-variable problem. Since $p$ is a relative invariant for $GL(W)$, the derivative in the cubic direction $l^3$ would vanish for every linear polynomial $l$ with $R_2(l,l)=0$. The condition for the distinguished polynomial $z$ is exactly $\rho=0$, and changes of basis give every $l$. Such cubes span the entire kernel of the contraction with $R_2$. Indeed a functional annihilating them is a cubic polynomial in $l$ vanishing on the irreducible quadric, hence a multiple of its equation by a linear polynomial. These multiples are the dual image of the contraction. Thus $p$ would be constant on the cubic kernel and vanish by its positive cubic degree.

That contradicts $p\ne0$. For every $R_2\ne0$ contraction is onto by injectivity of multiplication by a nonzero quadratic polynomial on the dual side. The full incidence there is a vector bundle. Its complement $R_2=0$ has dimension twenty, smaller than the complete-intersection dimension twenty-six. The complete intersection is therefore irreducible and generically smooth with no embedded primes, so a function vanishing on that dense open vanishes identically. This proves the claimed exclusion.

The resulting bounds are
$$
                    21+21+4+180=226,\qquad
                    1516-226=1290 .
$$

The [replay](one-image.py) expands the symmetric-power characters, alternates the Koszul resolution of the four contractions with exterior powers of $W$, and extracts dominant multiplicities by the Weyl denominator. The extra symmetric fourth power uses the horizontal-strip rule. Run `python3 -IB one-image.py | cmp - one-image.log` in this directory.
