# The cubic derivative on the earliest length

Use the [rank-one image test](one-image.md) at principal weight twenty and ordinary degree fifteen. The image satisfies
$$
          \dim\operatorname{im}\big(H^{15}(X)\to H_{\rm low}^{15}(S)\big)
                         \le4 .
$$
Thus at least $1516-4=1512$ of the [overlap directions](one-overlap.md) are inaccessible by restriction from $X$. The remaining bound concerns just the two-linear-excess row. It does not give the cohomology in the other lengths.

## Polynomial representatives

At length $\sigma=-1$ the [shear calculation](one-image.md#no-fourth-degree-test) gives $21$ classes. Their coefficient space is $A_{13,5}$, with no linear excess. Each is given by the connecting map applied to a weight-five shear invariant in $B'_{12,5}$, in the $SL(Y)$ scalars. Use the [full cubic and quadratic dual](one-image.md#a-four-dimensional-character-calculation) $Q,R$ with $Q_0$ the coefficient of $z^3$ and $\rho=R(z,z)$. We choose explicit polynomial lifts $h_0$ of a basis of those invariants, shear invariant **before** passing to any incidence equation. The independent value check below verifies the choice.

Integrate such a lift in $Q_0$, writing $\partial_{Q_0}F_0=h_0$. Then
$$
                      c_0=d_{\mathfrak n}F_0
$$
is independent of $Q_0$ and is a shear cocycle already in polynomial coefficients. Indeed the shear action commutes with $\partial_{Q_0}$ and kills $h_0$. Use $c_0$ at $\rho=0$ with all four translation ghosts, representing its connecting image. One may choose this representative at the first length by subtracting a boundary, since the [four translation equations](one-image.md#the-four-translation-equations) have cohomology only at the full determinant.

## The coupled equation

For a monomial basis $P_i$ of all ten quadratic polynomials put $R_i=R(P_i)$ and write $D_Q^U$ for directional differentiation of the cubic in direction $U$. For $g$ with quadratic part $Z$ and $Zz=u z^2$ define on ambient polynomials
$$
             \Omega(F)(g)=
                  \sum_{i\ {\rm quadratic\ monomials}}
                      D_Q^{ZP_i+2u zP_i}\partial_{R_i}F .
 \tag{1}
$$
This is independent of the basis, by contraction between a basis of quadratics and its dual. It is shear-equivariant and commutes with $\partial_{Q_0}$. At $P_i=z^2$ the direction is $4u z^3$. Thus this term is zero on $c_0$, and (1) there agrees at $\rho=0$ with using only the nine quadratic slots of the original complex. We always take the derivatives on the chosen polynomial lifts and **then** impose apolarity. No descent of (1) as an operator on the apolarity quotient is required.

With $c_f$ the linear-excess coefficient and $c$ the fourth-degree coefficient of the [preceding test](one-first.md#coupling-to-the-last-length), a necessary equation is
$$
         \Phi_Q(c)-\Psi_R(c_f)-\Omega(c_0)=d_{\mathfrak n}v
                          \quad\text{in } A_{12,4}\otimes G^* .
 \tag{2}
$$
To check it, use the same four translations, one shear and one raw quadratic lift as there, with four first-potential excesses. The variation of the cubic by a quadratic potential $P_i$ is $ZP_i+2u zP_i$, modulo $z^3$. The low quadratic coefficient acts by $-\partial_{R_i}$ on its Laurent dual polynomial, giving precisely the last term. The variation of the quadratic slot by a linear potential gives $-\Psi_R$, and that of the fourth-degree slot by the cubic gives $\Phi_Q$.

Here are the other terms relevant to the projection.

* On the all-translation representative $c_0$ a further translation gives zero. Shear closure holds before taking translation cohomology. There is no contribution at length zero from this representative. A quadratic vector on its cubic coefficient must remove a quadratic excess, which together with the new vector increases length by two. The substitution on the low quadratic excess involving a linear coefficient is zero since there is no linear excess. A bracket of a translation and a quadratic vector inserting a shear would require five translation arguments to use this representative. A bracket inserting the omitted linear frame gives zero in relative cochains.
* Consequently the length-zero coefficient can be chosen as in the preceding test, shear closed with the full translation determinant. The missing-translation term with two shears at length $-1$ is absent. The term with a fourth-degree slot at length one is a shear cycle modulo the translation equations, since the lower representatives give no contribution to the component with four translations and two shears and this slot.
* In (2) the shear bracket with $g$ is included in the right side. Translation of a remaining deficient-translation coefficient gives the translation ideal in the indicated projection. The raw lifts are tangent for all pure potentials, so their evaluation and bracket use the same quotient by wedge directions as in the [preceding test](one-first.md#coupling-to-the-last-length). Extension of the primitive in the full $G^*$ uses the same translation quotient bundles over $X$.

After restoring $Q_0$, the new term in (2) is exact, since it is $d_{\mathfrak n}\Omega(F_0)$ restricted to $B'$. Thus the [three missing-component classes](one-first.md#the-three-classes-from-the-missing-quadratic-component) are excluded as before. We have $c_f=d_{\mathfrak n}F_f$ and $c=d_{\mathfrak n}F$ in the restored modules. The difference
$$
           \Phi_Q(F)-\Psi_R(F_f)-\Omega(F_0)-v
$$
belongs to the [radial line](one-image.md#one-quadratic-vector) in $B'_{12,4}\otimes G^*$. Differentiate in $Q_0$ and impose $Zz=\operatorname{div}Z=0$. With $h=\partial_{Q_0}F$ and $w=\partial_{Q_0}F_f$ this gives
$$
                         h(ZQ)-R(Zw)-\Omega(h_0)(Z)=0 .
 \tag{3}
$$
All derivatives in (1) still use the original lifts. The three spaces have dimensions $185,18,21$. The [joint rank](one-leading.log) is $224$, forcing $h_0=0$. Thus the earliest length is exact. After removing it one applies the [linear-excess test](one-first.md) and the [fourth-degree test](one-penta.md) to obtain the bound.

## Value and mixed derivative checks

The [replay](one-leading.cpp) uses twelve copies of $Q$ for $h_0$. Of the thirty-six slots place twenty in five determinants and six in two triples, each completed to a determinant by $z$. Place the last ten slots in five $R$ pairs. These are shear-invariant polynomial contractions of determinant weight seven with two marked forms, giving $z$ weight five. Evaluate $45$ such contractions at forty extra [apolar points](one-penta.md#pentahedral-evaluation). The scalar values have rank $21$, so the retained contractions form a basis in the quotient by the dimension $22-1$ above. Only these independent columns enter the mixed derivative test.

At the original twelve points differentiate the colour expansion in the fifteen entries $R(l_i,l_j)$ for $0\le i\le j\le4$, the four independent $z$ coefficients and the first four cubic amplitudes $q_i$. The fifteen pairings are linear functions of the ten independent ones since $l_4=-l_0-l_1-l_2-l_3$. To obtain the remaining cubic derivatives use the determinant character. For coordinate labels $0\le r,s<4$,
$$
 \begin{aligned}
  D_Q^{l_r\partial_s Q}h_0
      &= 7(\partial_s l_r)h_0-z_s\partial_{z_r}h_0\\
      &\quad+\sum_{\substack{0\le i\le j<4\\{\rm independent\ pairings}}}
        ((\partial_s l_i)R_{rj}+(\partial_s l_j)R_{ir})\partial_{R_{ij}}h_0 .
 \end{aligned}
$$
Indeed the linear transformation sends $l_s$ infinitesimally to $l_r$ and acts contragrediently on $R$. Differentiate this equality once more in $R$, including differentiation of the coefficients of the vector field. The four $l_i^3$ and sixteen $l_r\partial_s Q$ form a basis at each of the twelve points by the inversion in the replay. This obtains all twenty by ten mixed derivatives. The replay checks the Euler identities of degrees $5$ in $R$, $2$ in $z$, and $12$ in $Q$, including the differentiated identities.

For $Z=l_i l_j\partial_s$ evaluate (1) at $u=0$ with
$$
               Z(l_k l_m)=l_i l_j((\partial_s l_k)l_m+(\partial_s l_m)l_k).
$$
As in the previous two tests, quotient by the fourteen trace columns at each point. The joint gain rises from $203$ to $224$ for both primes. These modular minors lift to characteristic zero since the apolar points lift and the inverted matrices have unit determinant at their respective primes. The integer replay uses signed overflow traps.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for p in 1009 1013; do
    c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-leading.cpp -o "$out/leading"
    "$out/leading"
done | cmp - one-leading.log
~~~
