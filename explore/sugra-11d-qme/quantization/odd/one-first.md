# The equation on the first linear excess

The [three-length projection](one-image.md) has upper bound
$$
                     21+0+4=25
$$
on the image from $X$. Here we exclude leading terms at length $\sigma=0$ after the length $-1$ term has been removed. This changes the [previous bound](one-penta.md) by the full dimension of the middle no-test row. It makes no assertion that either remaining row lifts.

## Coupling to the last length

Use the [fourth-degree equation](one-traces.md#the-fourth-degree-equation). In addition to the fourth-degree coefficient $c$ let $c_f$ be a shear one-cocycle in $A_{12,3}\otimes Y^*$ for one constant Laurent excess. Here $Y^*$ is the space of linear polynomials in $y$. View its elements as four-variable linear polynomials modulo $z$. For the quadratic vector $g$ with four-variable part $Z$ and $Zz=u z^2$, set
$$
                   \Psi_R(l)(g)=R(Zl+2u z l).
 \tag{1}
$$
The contraction evaluates the quadratic dual $R$ on the indicated quadratic polynomial. Formula (1) is defined modulo $z$ since $R(z,z)=0$ in $B'$. It is shear-equivariant.

For the length-zero term to lift through length one it is necessary that
$$
             \Phi_Q(c)-\Psi_R(c_f)=d_{\mathfrak n}v
               \qquad\text{with coefficients in } A_{12,4}\otimes G^* .
 \tag{2}
$$
The sign uses the low multiplication rule. We give the projection details since this equation joins two lengths.

Evaluate one exterior degree above the candidate on all four translations, one shear and one quadratic vector, with four first-potential excesses and no other scalar slot outside the cubic base. For any pure potential $V$ the actual lift of $g$ acts by $ZV+2u z V$ after cancellation of the $x^2$ part. A linear potential therefore varies the quadratic slot by this expression. Differentiation in that slot gives its Laurent dual, and multiplication by a linear coefficient is negative differentiation in the constant excess. This is exactly $-\Psi_R$ on the one-excess input. The cubic acting into the fourth-degree slot gives $\Phi_Q$ as before. A variation of the cubic by a first potential would retain the constant excess.

These evaluations may be made on the raw vector lifts. The action on the pure form is tangent for all potentials, and addition of a wedge vector does not change it. A cochain on the quotient evaluates on the raw vectors by the same quotient projection. Thus the bracket of a shear and a quadratic field contributes the ordinary bracket to $d_{\mathfrak n}v$, including any variation of the representatives. A translation and a quadratic field bracket to a linear field, either omitted in the frame or a shear. The latter insertion would require a component with three translations and two shears at length $-1$, excluded by the hypothesis on the leading term. Bracketing a shear with a translation acts on the full translation determinant with trace zero. Translation of a deficient-translation component contributes its multiplication equation, zero in $A$, or creates a constant excess or a higher slot. There is no trace of a linear-to-quadratic substitution on a simple pole.

In the scalar projection with four translations and two shears at length one, the fourth-degree part of $c$ is a shear cycle modulo the translation ideal. Indeed translating the one-excess input cannot create a fourth-degree slot at this increase. One can take its leading representative with the full translation determinant. For the two types of shear classes below there are polynomial representatives closed already before quotient by the four translations. For the derivative type lift the shear-invariant coefficient to its full highest-weight copy before the apolarity quotient, using reductivity, and integrate in $Q_0$ before taking the shear differential. For the other type use the polynomial correction to (3) below. Consequently a missing-translation correction is unnecessary at that first length. As in the preceding calculation, inclusion in the full $G^*$ and extension of sections give the polynomial equation (2). Auxiliary resolution degrees give the same necessary equation since a global one-cocycle in the coefficient complex must have a global degree-zero primitive if it is exact.

## The three classes from the missing quadratic component

In the [two sequences (4)](one-image.md#a-four-dimensional-character-calculation) the middle no-test row has dimension $18+3$. Its image in the first shear cohomology with $B'_{12,3}\otimes Y^*$ is the three-dimensional summand from the second cohomology with $B_{12,2}\otimes Y^*$. We work throughout in the invariant weights there.

Write $t=R(z,\cdot)$ on the $y$ variables and let $\rho=R(z,z)$. With shear parameter $a\in Y$ choose the common action sign so that $\delta_a t=\rho a$. For a generator $p_8$ of any of the three copies of $(\det W)^8$ in $B_{12,2}$, a representative modulo $\rho$ is
$$
                c_f(a)=p_8\,\operatorname{vol}_Y(t,a,\cdot).
 \tag{3}
$$
Its lifted differential on $a,b$ in the full module is $2\rho p_8\,\operatorname{vol}_Y(a,b,\cdot)$. These are precisely the three connecting classes. Indeed on each determinant summand the shear differential is zero and the alternating pairing is nonzero. The expression is closed modulo $\rho$ even before the apolarity quotient by using equivariant polynomial lifts of the $p_8$.

Formula (3) is a representative after restoring $Q_0$. To obtain a representative before restoring it, differentiate the polynomial expression in $Q_0$, still working modulo $\rho$ but before imposing apolarity. This gives a cycle at weight five in cubic and quadratic degrees $(11,3)$ with the same $Y^*$ factor. Its first cohomology is zero. Indeed applying the first sequence of (4) of the [character calculation](one-image.md#a-four-dimensional-character-calculation) to the ambient polynomial rings, the full first cohomology cannot pair with $Y^*$ and the shifted second would require the nondominant $(8,5,8,8)$. Thus $\partial_{Q_0}c_f=d_{\mathfrak n}b$ there. Integrate $b$ in $Q_0$ and subtract the shear differential of the integral from (3). The result is independent of $Q_0$, remains closed before apolarity, and has the same image in the restored cohomology.

The map (1) on these classes is injective in first shear cohomology with $B'_{12,4}\otimes G^*$. To see this use [sequence (6)](one-image.md#one-quadratic-vector). The image of the universal quadratic dual tensor $R\otimes l$ from its middle term evaluates on $g$ by $R(Zl-u z l)$. For (3) this is (1), since $t$ annihilates the alternating functional. Before passing to $G^*$, multiplication by the universal dual tensor sends the three connecting images to the same three determinants tensored with $R$. It is an injective $GL(W)$ map on these copies since the full incidence is integral. In the full module the copies split, so their nonzero second cohomology classes stay independent. The connecting map thus detects three independent classes with the middle term of (6). Passing to $G^*$ remains injective on first cohomology. Indeed in (6) tensor $B'_{12,4}$ the connecting map from the invariant line in $G^*$ already exhausts the first cohomology with $Y$, as proved there.

But in $B'$ the other expression $\Phi_Q(c)$ in (2) is exact. The fourth-degree scalar cycle has a primitive in the full fourth power by the [trace calculation](one-traces.md#the-fourth-degree-equation). Thus none of the three classes can enter (2).

## The eighteen derivative classes

We can now write
$$
                 c_f=d_{\mathfrak n}F_f,\qquad
                 c=d_{\mathfrak n}F
$$
with coefficients in $B'_{12,3}\otimes Y^*$ and $B'_{11,4}\otimes\operatorname{Sym}^4W$, respectively. The shear-invariant derivative $w=\partial_{Q_0}F_f$ belongs to $B'_{11,3}\otimes Y^*$ of weight five. Its dimension is $18$ by the [first row calculation](one-image.md#no-fourth-degree-test) at one linear excess. If $w=0$, then $F_f$ is already a primitive in $A$.

As in [equation (4) of the trace calculation](one-traces.md#the-fourth-degree-equation), (2) implies that $\Phi_Q(F)-\Psi_R(F_f)-v$ belongs to the radial line. Differentiate in $Q_0$ and impose $Zz=\operatorname{div}Z=0$. For $h=\partial_{Q_0}F$ this gives
$$
                          h(ZQ)-R(Zw)=0 .
 \tag{4}
$$
The pair of spaces has dimension $185+18=203$. The [joint evaluation](one-first.cpp) gives exactly that rank modulo the same fourteen trace columns at each point. It follows that $w=0$ and the length-zero term is exact. After its removal the [uncoupled fourth-degree test](one-penta.md) applies to the last length.

For the new columns use eleven cubic copies. Of the thirty-three slots put the first twenty into five determinants. Complete each of the next two triples with the marked $z$. Contract the next six slots with three quadratic duals. The final slot gives a linear polynomial modulo $z$. The seven determinants with the two marked slots ensure the required shear invariance and weight five. For $Z=l_i l_j\partial_k$ the evaluation is $R_{ij}$ times the $k$th linear coefficient. A different lift modulo $z$ changes the evaluation by a trace column only. The [replay](one-first.log) uses the preceding twelve points and adds $120$ assignments. For the first four determinant colours fixed there are $5^7$ assignments of the remaining colours before discarding repetitions. The signed sum and final multiplication are bounded by $2\cdot5^7\,5!\cdot1013^2$.

```sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for p in 1009 1013; do
    c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-first.cpp -o "$out/first"
    "$out/first"
done | cmp - one-first.log
```
