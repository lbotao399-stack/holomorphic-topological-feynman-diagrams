# Descent over the affine nonzero-quartic chart

Use the [rank-one support and frame](one-cubic.md) and let $I_4$ be the [quartic contraction](one-points.md#affine-parameters) of the transverse ternary cubic $Q_3$. On the affine cubic chart $I_4(Q_3)\ne0$,
$$
             H^{15}_{f=0,\,{\rm rank}(A)=1}
             \big(I_4\ne0,\mathfrak{sl}_5\big)_{20}=0 .
 \tag{1}
$$
There is no reduced-intersection hypothesis on the three gradient quadrics. We use the [smooth-cubic calculation](one-cubic.md) over the complement of the discriminant and the [formal triangle calculation](triangle-nonlinear.md) at the discriminant. The degree-fourteen gluing argument below accounts for differentiation in the cubic moduli.

## The base and the two completions

Write $\Delta$ for the ternary cubic discriminant and put
$$
      R=\mathbb C[Q_3,I_4^{-1}],\qquad
      K=GL_3,\qquad S=R^K,\qquad t=\Delta/I_4^3 .
$$
Here the variables in $R$ are the ten cubic coefficients. The action is $Q_3(y)\mapsto(\det B)^{-2}Q_3(By)$ for $B\in K$. The discriminant is the resultant of the three first partials up to a nonzero scalar. Its degree is twelve since each of the three quadrics has resultant degree four. It and $I_4$ are $SL_3$ invariants, so their degrees give $t\in S$ by central scaling.

Every singular cubic in this chart degenerates to the triangle $y_1y_2y_3$. Put a singular point at $[0:0:1]$ and write the form as $w q(u,v)+g(u,v)$. In the quartic contraction exactly four $w$ slots are required. Thus every copy supplies its quadratic $q$. A repeated factor in $q$ would make the contraction zero, by using $q=u^2$ after a change of coordinates. Normalize the rank-two case to $uvw+g(u,v)$, using the central scaling for the overall coefficient. The determinant-one substitution $(u,v,w)\mapsto(su,sv,s^{-2}w)$ gives the claim. The triangle orbit is closed in this chart. Products of three lines give a projectively closed locus, and dependent lines have zero quartic.

Let $J\subset R$ be the ideal of that orbit. Then
$$
                            J\cap S=\sqrt{tS}.
 \tag{2}
$$
Indeed an invariant vanishing on the triangle vanishes on every cubic in $t=0$. Some power is divisible by $t$ in $R$ by the Nullstellensatz, and its quotient is invariant since $R$ is a domain. The reverse inclusion follows by restriction to the orbit.

Use the complex $C^\bullet$ obtained by the [frame, support and shear reductions](one-cubic.md#coordinates-and-the-weighted-filtration) before taking the linear cohomology. The three shifts of $Q_2$ have independent columns throughout this chart since a cubic with a missing variable has zero quartic. Their image splits equivariantly over the affine base. At each of the required degrees the resulting terms are invariants $M^K$ of finite equivariant $R$-modules $M$. Here are the finiteness details.

* Fix the two weights $E,L$ there, with the support shifts. On invariants these determine ordinary degree and principal weight. Both give zero on $Q_3$ and its localized coefficient ring. The use of $L$ before invariants is valid because the frame scaling used in its definition is central in $K$.
* The remaining supported even coordinates have negative $E$ before inversion. The higher ordinary forms have positive $E$ increasing with order. Only finitely many exterior letters have nonpositive $E$, and their use is bounded by exterior degree. Thus the Laurent excesses, positive-cost ordinary powers and possible exterior letters are bounded.
* Of the remaining zero-cost parameters, $Q_2,Q_1$ have $L=-7,-14$. Hence their total powers are bounded too. Their coefficient spaces are finite vector bundles after the affine splitting. All the terms just described, including the simple residue characters, are finite over $R$. They may be taken torsion-free, by using the split spaces of coefficients at this stage. The finite signed-length filtration **outside** the cubic base has the same properties on its graded terms.
* Arbitrary powers of $I_4^{-1}$ occur in $R$ itself. One does not bound their exponents or assume that fixed weights give a finite-dimensional vector space. Hilbert finite generation for reductive invariants gives a noetherian $S$ and finite $S$-modules $M^K$, including all determinant characters. For the module assertion apply finite generation to the square-zero extension $R\oplus M$.

The $t$-adic topology on $M^K$ agrees with the one induced by $J^nM$. For one inclusion use $t^n M^K\subset (J^nM)^K$. For the other take the Rees algebra $\bigoplus_{n\ge0}J^n u^n$ and the finite module $\bigoplus_{n\ge0}J^n M u^n$ over it. Their invariants are again a finitely generated algebra and a finite module. Choose homogeneous generators. Each positive-degree algebra generator has coefficient in $J\cap S$. If their degrees are at most $d>0$ and the module generator degrees at most $e$, then for $n>e$,
$$
       (J^nM)^K\ \subset\
          (J\cap S)^{\lceil(n-e)/d\rceil}M^K .
$$
With no positive-degree generator the left side vanishes for $n>e$. By (2) a fixed power of $J\cap S$ lies in $tS$. This proves cofinality.

It follows that the $t$-completion $\widehat C$ computes precisely the invariant formal calculation at the triangle. Indeed exactness of invariants identifies $M^K/(J^n M)^K$ with $(M/J^nM)^K$ at every order. Formal restriction to the [transverse slice](triangle.md#slice-and-linear-homology) identifies these invariant jets with stabilizer-invariant jets. The orbit directions are accounted for by the invertible transverse derivative there. The other cubic parameters $Q_2,Q_1$ have bounded powers by $L$, so completing them as well makes no difference. Finally the differential is continuous. On a term $a$ and any integer $n$ in the localization,
$$
                 d(t^n a)=t^n da+n t^{n-1}(dt)a .
 \tag{3}
$$
This follows from the cochain derivation before the reductions, or by applying the product rule to the base coefficient in the reduced complex. It lowers the $t$ order by at most one. The orbit-coordinate changes are formal changes of the same differential, including the compensating frame action. Consequently $H^{15}(\widehat C)=0$ by the [nonlinear calculation](triangle-nonlinear.md).

## Degree-fourteen primitives with bounded loss

Let $C_t=C[1/t]$ with differential (3). It is the smooth-cubic calculation restricted further by $I_4\ne0$. We prove that there is a fixed integer $b\ge0$ such that
$$
 \left.
 \begin{array}{l}
    x\in t^n C^{15},\\
    dx=0
 \end{array}\right\}
 \quad\Longrightarrow\quad
      x=dy,\qquad y\in t^{n-b} C^{14}\ \text{inside } C_t^{14}.
 \tag{4}
$$
In particular this gives exactness in degree fifteen over $C_t$ by allowing negative $n$. Multiplication by $t$ need not preserve cycles.

Use the finite decreasing filtration by signed length outside the cubic base. Write $G^i_j$ for its graded pieces in degree $i$ at length $j$, and $d_0$ for the preserving adjoint differential. This differential is $S$-linear since the base is fixed at this step. Multiplication by $t$ is injective on all the graded terms. Consequently an element in filtration $j$ divisible in the whole term by $t^n$ is divisible there within the filtration too, by successive projection to the lower lengths.

Two facts from the smooth calculation are needed over $S[1/t]$.

1. The only degree-fifteen adjoint profile is the [simple-pole profile (5)](one-cubic.md#degrees-of-the-exceptional-complex). Its next incoming map is onto from adjoint cycles of degree fourteen with one marked degree-six test and two degree-four tests.
2. On these preimages the incoming map commutes with multiplication by any localized base scalar. In the [marked-slot computation](one-cubic.md#removing-the-last-profile) the coefficient is $15/11$ on the replacement. Differentiating the scalar retains the degree-six test, hence projects to zero. The target has no kernel under the projection to this profile. The preimages can be used over this open since the calculation gives a surjection of the indicated sections on the affine base followed by exact frame invariants.

Here is the length induction proving (4). Suppose the current remainder belongs to filtration $j$ and to $t^m C^{15}$. Its leading coefficient belongs to
$$
                         t^m Z_j,\qquad
             Z_j=\ker(d_0:G^{15}_j\to G^{16}_j).
$$
Choose finitely many $S$-generators of $Z_j$. For each, over $C_t$ choose a degree-fourteen lift in filtration $j-1$ of a marked adjoint cycle as in the two facts above, whose differential represents its leading cohomology class. Use zero if the class is already an adjoint boundary. The finitely many lifts have bounded denominators. Write the given leading coefficient as $t^m$ times an $S$-linear combination of the generators and take the same combination of the lifts. Its differential lies in filtration $j$. By the second fact it gives the required adjoint class there, and by (3) the loss in $t$ order is bounded independently of $m$ and the coefficients.

After subtraction the remaining leading term is a $d_0$-boundary over the localization. The module
$$
            G^{15}_j\ \cap\ d_0(G^{14}_j[1/t])
               \quad\text{in }G^{15}_j[1/t]
$$
is finite over $S$. Lift a finite set of its generators through $d_0$ over the localization. This gives a uniform bound on the loss in solving for any such boundary, by factoring out the current $t$ power and using $S$-linearity. Lift these primitives to filtration $j$ and subtract their full differentials. The remaining cycle now lies in filtration $j+1$ with a bounded further loss by (3). There are finitely many lengths, so adding the bounds proves (4). This construction uses linearity only on the adjoint equation and on the specified incoming profile.

## Gluing

There is a termwise exact sequence of complexes
$$
       0\longrightarrow C\longrightarrow C_t\oplus\widehat C
       \xrightarrow{\ \text{difference}\ }\widehat C[1/t]
       \longrightarrow0 .
 \tag{5}
$$
For a finite term $M^K$ its completion has the same quotient modulo every $t^r$, by noetherian completion. Thus every finite principal part lifts to the localization, and the inverse image of $t^r\widehat C$ in $C_t$ is $t^rC$ for any integer $r$. This proves the required assertions termwise. Equation (3) makes the maps chain maps.

Take a degree-fourteen cocycle $v$ in the last complex. Choose $u\in C_t^{14}$ agreeing with $v$ modulo $t^N\widehat C^{14}$, where $N>b+1$. Then $du\in t^{N-1}C^{15}$ by (3) and (5). By (4), $du=dy$ for $y\in t^{N-1-b}C^{14}$. Thus $u-y$ is a localized algebraic cocycle, and $v-(u-y)$ is a regular formal cocycle. This proves surjectivity in degree fourteen in (5). The vanishing in degree fifteen on both middle complexes now implies (1).

This argument concerns the affine nonzero-quartic chart. Extending across $I_4=0$ requires a separate support or overlap calculation.
