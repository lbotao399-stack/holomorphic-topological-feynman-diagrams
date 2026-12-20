# Third-order differences at principal weight fifteen

For the unit-coupling strict field-strength algebra $E=E(5|10)$ and its subalgebra $\mathfrak h=\mathfrak{sl}_5$ of linear fields, the principal weight fifteen groups satisfy
$$
 H^{14}(E,\mathfrak h)_{15}=H^{14}(E)_{15}=0.
$$
This removes the freedom to add a nontrivial closed nine-input term to the [calibrated primitive](../comparison.md) in the strict translation-relative Ward complex.

The [Laurent filtration](positive.md) and [decomposable-orbit calculation](orbit.md) use $m$ positive jet slots and Laurent index $b$. At relative degree fourteen the surviving possibilities are
$$
 m+5-b=14,\qquad m+b\le15,\qquad
 (m,b)=(9,0),(10,1),(11,2),(12,3).
$$
Their first-page dimensions are $431,1,0,0$. The [degree twelve result](relative12/) eliminates the lower relative degrees through twelve. Consequently the relative and absolute groups in degree fourteen agree. Indeed every positive scalar $\mathfrak{sl}_5$ degree is at least three. In total degrees thirteen and fourteen the linear-fields spectral sequence has no possible entry with positive scalar degree, so no higher incoming or outgoing differential at degree fourteen.

## The exceptional positive Laurent term

We show that the map from $(9,1)$ to $(10,1)$ is onto. This step uses the bracket on the **relative** complex. On the orbit the naive positive bracket does not commute with the constant-form differential. Its missing linear terms determine the map.

### Evaluation on chains

Dualize as in [the fixed-length construction](orbit.md#dual-complex-at-fixed-length). Let $x$ be its constant two-form variable. The positive test jets consist of odd divergence-free vectors $X_j$ of order $j\ge2$ and even closed forms $F_j$ of order $j\ge1$. At length $m$ take the graded symmetric power of these jets. After restoring the exterior translation variables $\tau^i$, the differential preserving length is
$$
 L_x+\tau^i L_{t_i}+v^i\partial_{\tau^i},\qquad v=*(x\wedge x)/2.
$$
Here $t_i$ are the ordered coordinate translations and $*$ is the source inverse volume. The remaining part of the full chain differential lowers length by one. In exterior degree zero, after discarding its terms of positive exterior degree, it is exactly the positive bracket boundary $\partial$. Indeed the only other term is dual to translation transport differentiating a Laurent coefficient and inserting an $F_1$ slot. Its transpose multiplies by a $\tau$.

At a nonzero decomposable $x=dp\wedge dq$ we may set $\tau=0$ and evaluate. This is a chain map for the length-preserving differential, since $v=0$. Write $\delta$ for $L_x$ on positive tests, discarding the linear fields, and $\rho$ for the infinitesimal action of a linear field on tests by the negative Lie derivative. On invariant polynomial chains the induced length drop after evaluation is therefore $\partial$. We now keep the derived invariants at $x$.

Use the splitting of the covector space into the plane $P$ of $x$ and a complement $N$. The stabilizer has Levi group $SL(P)\times SL(N)$ and abelian radical $U=\operatorname{Hom}(N,P)$. As in [the stabilizer comparison](../constant-forms/tate.md#3-weight-and-depth-tools), restriction to this orbit followed by derived invariants is modeled by the Levi invariants on
$$
 \Lambda^\bullet U^*\otimes\{\text{graded symmetric positive test jets}\},
 \qquad \delta+d_U,\qquad d_U=\theta^i\rho_{u_i}.
$$
Here $u_i$ are the six shear basis elements, $\theta^i$ their dual exterior generators, with the exterior factors written first and the tensor differential sign on $\delta$. Restriction to the closed orbit in the puncture followed by $\tau=0$ defines a morphism of equivariant sheaf complexes into the pushforward of this homogeneous bundle complex. The target can be computed by the polynomial de Rham resolution of the additive radical. In particular the natural comparison on affine invariant chains is evaluation in shear degree zero. The resolution includes ordinary invariant sections as these degree-zero cochains. Taking the resolution degree as filtration gives the sheaf-cohomology spectral sequence from its second page, naturally for this morphism. Indeed in each term the sheaf resolution is acyclic for invariant sections and applying the resolution is exact in the fibre. The exterior degrees are bounded, with the jet order bounded in each auxiliary degree.

### A correction to the bracket boundary

Let $A$ record the discarded linear term. On $F_1$ it takes value $*(x\wedge F_1)$, viewed as a linear field, and is zero on other positive single jets. Its image is the normal linear algebra $\mathfrak{sl}(N)\oplus U$ in the stabilizer. We identify a linear field with its negative Lie action on constant covectors, as required by $\rho$. The map is equivariant under that stabilizer. In a normal linear basis let $A^\alpha$ act on products by removing one $F_1$ and extracting this component, with ordinary multiplicity. Indices $i,j$ below refer to the shear basis, $\ell$ to the $\mathfrak{sl}(N)$ basis.

On chains including linear fields the Jacobi identity says that the full $L_x$ anticommutes with the full bracket boundary. Projecting to positive letters yields
$$
 \delta\partial+\partial\delta
 =-\rho_{u_i} A^i-\rho_\ell A^\ell .
$$
Indeed an omitted $F_1$ output can contribute only by bracketing its linear field with another positive letter. The positive letters already form a subalgebra. The signs are those of the odd bracket boundary with the linear field placed first. Equivalently extend the constant-form action as a derivation on the symmetric product. Its omitted part is multiplication by a linear field times the corresponding even $A^\alpha$. Commuting the boundary through that multiplication gives the displayed action.

Write $\iota_{u_i}$ for contraction on $\Lambda^\bullet U^*$. On the Levi invariants the corrected map
$$
 \partial+\iota_{u_i} A^i
$$
anticommutes with $\delta+d_U$. Both the bracket and the correction act with their graded tensor signs. To verify this, $\partial$ commutes in the graded sense with $d_U$ by equivariance. Each $A^\alpha$ commutes with $\delta$ because $A\delta=0$ on single jets, by $x\wedge\mathcal L_{X_2} x=\mathcal L_{X_2}(x\wedge x)/2=0$. If $[\ell,u_i]^j$ denotes the component of the infinitesimal Levi action on the radical, equivariance gives
$$
 [\rho_{u_i},A^j]=[\ell,u_i]^j A^\ell.
$$
Thus
$$
 \{d_U,\iota_{u_j} A^j\}
 =\rho_{u_i} A^i+
    \theta^i\iota_{u_j}[\ell,u_i]^j A^\ell
 =\rho_{u_i} A^i+\rho_\ell A^\ell
$$
on Levi invariants. Here the braces mean operator anticommutator. In the middle term the operator on the exterior variables is minus their Levi action. On invariants this becomes the positive test action, with the $A^\ell$ moved through it after contraction because the adjoint trace is zero. The two commutators cancel. In degree zero of the shear complex the correction vanishes. Consequently the corrected map agrees on affine invariant representatives with the evaluation of the actual length drop. No localization of the relative bracket alone is assumed.

### The component lowering shear degree

Filter the stabilizer model by shear degree. First take $\delta$ homology. On positive slots this leaves the planar Hamiltonians and the normal linear fields represented by $F_1$. The latter identify with $\mathfrak{sl}(N)\oplus U$ by exactly the map $A$. The term lowering the filtration degree by one is consequently the contraction of a symmetric $U$ factor against one exterior $U^*$ factor. Removing the $F_1$ and the exterior generator together lowers the total homological degree $m+w-a$ by one, where $w$ is the jet weight and $a$ the shear degree. Each removed shear has compensated weight $5/6$ and its exterior dual has weight $-5/6$. On $\delta$ homology the contraction is a map of shear complexes with the odd sign by the anticommutator identity.

At $(m,b)=(10,1)$ the unique surviving entry of [the orbit table](orbit.md#counting-the-orbit-terms) has planar length $n=4$, planar weight $r=5$, and
$$
 (u,c,a)=(5,1,2)
$$
for the numbers of symmetric shear letters, symmetric traceless normal letters and exterior shear cochains. Its planar $SL(P)$ highest weight is three. The map of sheaf homology into the evaluated model on this component is the inclusion of the joint planar translation kernel into unrestricted planar chains. Indeed the local comparison is restriction to the orbit and reading exterior translation degree zero, exactly as in the fixed-length construction. The higher exterior kernel terms there have no contributing invariant cohomology in the stated range. The planar inclusion splits as a stabilizer map since the radical acts trivially on these planar homology classes and the Levi group is reductive. Explicitly the multiplicity of highest weight three in both planar factors is one. Thus the normal factor can be tested in the evaluated model without reimposing the planar translations.

There is an explicit witness. Use the two commuting rows $u_1,u_2$ of the shear generators and the dual odd rows $\theta^1,\theta^2$. In a basis of the normal three-space let $M^i{}_j$ denote the traceless matrix generators. For example $(u_1 M)_j=u_{1i}M^i{}_j$ and $\theta^1 u_1=\theta^{1i}u_{1i}$, with normal component indices from one to three. Write $\det$ for the alternating normal volume pairing on three rows. The source contains
$$
 \det(u_1,u_2,u_1 M)\,(\theta^1 u_1)(\theta^2 u_1).
$$
It is invariant for the normal special-linear group. The planar raising operator replaces $u_2$ by $u_1$ and $\theta^1$ by $-\theta^2$, giving zero by alternation and the repeated odd factor. Its planar highest weight is three. The shear differential sends $M^i{}_j$ to the traceless part of $\theta^{1i}u_{1j}+\theta^{2i}u_{2j}$. Therefore it sends $u_1 M$ to a combination of the first two rows and the determinant is closed. Contraction on the first exterior label gives
$$
 (3+2+1)\det(u_1,u_2,u_1 M)\,(\theta^2 u_1)
$$
by the divergence in the three variables of $u_1$ and Euler degrees two and one. Contraction on the second exterior label gives zero, since the directional derivative of the determinant in its second row along $u_1$ vanishes. The result is nonzero, for instance when the two rows and $u_1M$ are the three ordered coordinate covectors. No incoming highest vector at $(u,c,a)=(3,2,0)$ is possible. Its three row generators must all be $u_1$. Contracting normal indices gives traces and a determinant of three rows $u_1 M^j$ by the special-linear invariant tensor theorem, cancelling opposite volume factors first. Distinct exponents need total matrix degree at least $0+1+2=3$, exceeding the two available matrix letters.

The relevant finite calculations are
$$
\begin{array}{c|r|r|r|r}
 (u,c,a)&\text{weight-space size}&\text{highest multiplicity}
 &\text{shear rank}&\text{extra contraction rank}\\\hline
 (4,2,1)&303&2&1&0\\
 (5,1,2)&318&2&0&1\\
 (3,2,0)&27&0&0&0\\
 (4,1,1)&84&1&0&0
\end{array}
$$
All use planar highest weight three and trivial normal special-linear type. The [integer check](ambiguity.py) uses the three raising maps and the shear differential of the orbit calculation. The extra block removes one shear letter with its multiplicity and deletes its dual exterior label with the exterior position sign. Stacking this block after the first four maps measures the additional rank on their joint kernel. The [output](ambiguity.log) also checks vanishing of the anticommutator on the surviving normal highest vectors.

Hence the map from the one-dimensional shear cohomology at $(5,1,2)$ to that at $(4,1,1)$ is nonzero. To see why this detects the original map, the fixed-length source restricts isomorphically to the puncture in $b>0$. Its degree-two sheaf-cohomology entry is a permanent cycle by the orbit computation. Restrict to the evaluated stabilizer model and apply the corrected map, filtered with shift minus one. On the second page this gives the nonzero contraction just computed. Its target is in shear degree one. No higher incoming differential can reach it, and the source is a permanent cycle, so naturality rules out every outgoing differential on its image. Equivalently any representative starting in filtration two maps to a total cycle whose first shear coefficient already represents a nonzero degree-one class. It cannot be a total boundary because the filtration starts in degree zero.

On affine invariant representatives the corrected map equals the evaluation of the positive bracket term. Consequently the dual length drop $(10,1)\to(9,1)$ is nonzero. The primal map onto $(10,1)$ is surjective. This removes the exceptional term in relative degree fourteen.

## The unmarked term

The [bracket certificate](brackets/) gives outgoing rank $355$ at $(9,0)$. The raw dimension of the nine-slot space before total momentum is $16\,718$ from the [character table](bounds.json). The constant-form image contains the total derivatives and has rank $16\,718-431=16\,287$. The [length-nine minor](brackets/minor9.txt) has $16\,363$ pivots with determinant $6$ modulo $251$. Hence
$$
 0\le\dim H^{14}(E,\mathfrak h)_{15}
 \le431-(16\,363-16\,287)-355=0.
$$

## The other relative degrees

At each length take the [combined marked and bracket test](brackets/README.md#computing-before-conservation). The new [twelve-slot](brackets/minor12.txt) and [thirteen-slot](brackets/minor13.txt) minors use the same contractions and test convention. The last column gives the incoming bracket rank after quotienting by the constant-form image.

| $m$ | Raw | Quotient | Discarded | Combined lower bound | Incoming |
|---:|---:|---:|---:|---:|---:|
| 9 | 16,718 | 431 | 16,287 | 16,363 | 76 |
| 10 | 17,131 | 1,055 | 16,076 | 16,431 | 355 |
| 11 | 11,634 | 1,442 | 10,192 | 10,891 | 699 |
| 12 | 5,198 | 1,185 | 4,013 | 4,756 | 743 |
| 13 | 1,467 | 579 | 888 | 1,330 | 442 |
| 14 | 240 | 157 | 83 | 220 | 137 |
| 15 | 20 | 20 | 0 | 20 | 20 |

At length fourteen the [penultimate test](penultimate.md) gives $220$ for the bracket alone before quotienting. Its combined rank is at least that large. At length fifteen the [top test](top.md) is onto. Successive bracket maps on the quotient compose to zero. For lengths nine through fifteen the upper bounds after these maps are therefore
$$
\begin{aligned}
 &431-76-355=0,\qquad 1055-355-699=1,\\
 &1442-699-743=0,\qquad1185-743-442=0,\\
 &579-442-137=0,\qquad157-137-20=0,\qquad20-20=0.
\end{aligned}
$$
The [nonzero degree-fifteen pairing](brackets/) proves equality in the second bound. Hence all the rank bounds are sharp. The orbit calculation has no positive $b$ at $m\ge11$. Together with the exceptional map proved above, this settles all degrees from fourteen upwards. The [relative Euler characteristic](README.md) is $-1$ and degrees through twelve vanish. Thus relative degree thirteen has dimension zero as well.

For $t$ recording ordinary cochain degree this gives
$$
\begin{aligned}
 \sum_{\substack{d\ge0\\\mathrm{relative\ degrees}}}
 t^d\dim H^d(E,\mathfrak h)_{15}&=t^{15},\\
 \sum_{\substack{d\ge0\\\mathrm{absolute\ degrees}}}
 t^d\dim H^d(E)_{15}&=t^{15}(1+t^3)(1+t^5)(1+t^7)(1+t^9).
\end{aligned}
$$
Indeed the linear-fields spectral sequence has a single relative degree left, tensored with scalar $\mathfrak{sl}_5$ cohomology. All later differentials vanish. These identities concern graded dimensions.

## Consequence for the next obstruction

Let $B'$ be the strict integrated complex imposing zero insertion of constant vectors and all ten $D_f$ equations. By the [translation comparison](../constant-forms/tower/translation.md) at $n=9,D=5$,
$$
 H^9(B')_{25}\cong H^{14}(E)_{15}=0.
$$
Fix the curvature vertex $J$, the seven-input $K$ and the calibrated branch of [the two-loop comparison](../comparison.md). Two choices $B,\widetilde B$ of its nine-input primitive differ by $Q_g H$ with an eight-input $H$ in the same strict Ward complex at nonzero cubic coupling $g$. For the stated polynomial grading, choose $H$ at $g=1$ and multiply each component with $1+2s$ forms by $g^{s+1}$. The parts of $Q_g$ preserving and raising the form count by two agree with that grading, as do the two adjacent form counts in $D_f$. This gives a polynomial identity including specialization at $g=0$. It does not compute a separate cohomology group at zero coupling.

In the fourth-order residual the only dependence on $B$ is the term $-\{J,B\}$, with braces the local BV bracket. Thus
$$
 -\{J,\widetilde B-B\}=-\{J,Q_gH\}=Q_g\{J,H\}
$$
by $Q_gJ=0$ and the odd Jacobi identity. The bracket preserves differentiated vectors and the ten constant-form symmetries. The residual class is therefore independent of this choice. The [fourth-order equation](../../fourth-order/) still requires a test at [principal weight twenty-five](weight25/).

## Checking the new minors

Use the [original word and jet format](brackets/README.md#the-two-minors). For the new length-nine test the allowed closed form jets include exterior derivatives with mixed Taylor directions. If the derivative list is $R$ and the skew pair $p,q$, take the exterior derivative of the one-form in direction $q$ with unit Taylor derivative indexed by the multiset $R$ augmented by $p$. Each distinct direction $i$ of the augmented list other than $q$ contributes once, with that $i$ deleted and skew pair $i,q$. This formula is the product rule with Taylor factorials removed. When all derivative directions lie in the skew pair it gives the earlier test exactly. The integer component check uses ordinary monomials and expands the additional mixed terms independently. The last [arithmetic check](brackets/adjacent.py) combines the old and new certificates and the Euler sum.

```sh
python3 -B ambiguity.py | cmp - ambiguity.log
cd brackets
c++ -O3 -std=c++17 -pthread replay.cpp -o /tmp/jet-brackets
(
  for m in 9 12 13
  do
    /tmp/jet-brackets 3 < "minor$m.txt"
    python3 -B audit.py /tmp/jet-brackets "minor$m.txt"
  done
  python3 -B adjacent.py
) | cmp - adjacent.log
```
