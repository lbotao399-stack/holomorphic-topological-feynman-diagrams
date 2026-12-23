# Vanishing of the low restriction in rank one

Let $X$ denote the essential ternary cubics and $S$ the union of the smooth and nonzero-quartic opens in the [rank-one test](one-image.md). Use the same support, ordinary degree fifteen and principal weight twenty. Then
$$
       \operatorname{im}\big(H^{15}(X)\longrightarrow H^{15}_{\rm low}(X)\big)=0,
       \qquad
       \operatorname{im}\big(H^{15}(X)\longrightarrow H^{15}_{\rm low}(S)\big)=0.
 \tag{1}
$$
Thus **all** the [at least 1516 directions](one-overlap.md) detected in this quotient are inaccessible by restriction from the full rank-one locus. This is a restriction result. Other lengths, other supports and the ordinary physical class still require separate analysis.

## One more necessary equation

By the [earliest-length test](one-leading.md) the only possible remaining leading coefficient in this projection is a shear one-cocycle $c_2$ in $A_{11,1}\otimes\operatorname{Sym}^2Y^*$, of length $\sigma=1$. The [no-test calculation](one-image.md#no-fourth-degree-test) gives three derivative classes and one class from the missing quadratic component. For a lift through length two we use only the homogeneous quadratic vectors
$$
                       G_0=\{Z:Zz=0,\ \operatorname{div}Z=0\}.
$$
Let $c_4$ denote the coefficient with one fourth-degree test and one linear excess at that next length. Its module is $A_{10,2}\otimes L\otimes Y^*$, where $L$ annihilates $z^4$. Define
$$
 \begin{aligned}
     \Phi_Q(F)(Z)&=F(ZQ),\\
     \Psi_R(lm)(Z)&=R(Zl)m+R(Zm)l .
 \end{aligned}
 \tag{2}
$$
The linear polynomials $l,m$ are understood modulo $z$. In particular (2) is well defined even with $R(z,z)$ restored. The action uses the $Y^*$ components of the output. The necessary equation is
$$
          \Phi_Q(c_4)-\Psi_R(c_2)
                      =d_{\mathfrak n}v
             \quad\text{in } A_{11,2}\otimes G_0^*\otimes Y^* .
 \tag{3}
$$

Indeed project as in the [linear-excess equation](one-first.md#coupling-to-the-last-length) onto four translations, one shear and one quadratic field, now with one linear and two quadratic excesses. At length two the only scalar slots with a fourth-degree test have precisely this profile. A fifth-degree test would require another potential outside the base for $Z$ to produce it. On $c_2$ the substitution of a linear potential into the quadratic slot gives the two terms of $\Psi_R$ with the negative Laurent sign. A cubic variation by a quadratic potential cannot contribute, since it keeps both linear excesses. As before $c_4$ is a shear cycle modulo the translation ideal. Bracketing a translation with $Z$ into a shear would need a coefficient of length zero with deficient translations, absent here. The other translation, shear and moving-lift terms reduce as in the cited calculation.

For this argument choose $c_2$ with the full translation determinant and shear closed before imposing apolarity. For the three derivative classes use polynomial highest-weight lifts integrated in $Q_0$ and then differentiated by the shears. For the remaining class use the [polynomial correction](one-first.md#the-three-classes-from-the-missing-quadratic-component) with the following weights. Its representative in the restored ring is described below. Before apolarity its $Q_0$ derivative is exact modulo $\rho$, since in bidegree $(10,1)$ and weight five the full first cohomology cannot pair with $\operatorname{Sym}^2Y^*$ and the shifted second would require $(9,5,8,8)$. Subtract the shear differential of an integrated primitive to make the representative independent of $Q_0$.

## Detecting the missing-component classes

Restore $Q_0$ and enlarge $L$ to $\operatorname{Sym}^4 W$. Let
$$
  \begin{aligned}
    E_4 &= B'_{10,2}\otimes\operatorname{Sym}^4W\otimes Y^*,\\
    E_2 &= B'_{11,1}\otimes\operatorname{Sym}^2Y^*,\\
    D   &= B'_{11,2}\otimes W\otimes Y^*,\\
    M   &= B'_{11,2}\otimes\operatorname{Sym}^2W\otimes Y^*\otimes Y^*,\\
    C   &= B'_{11,2}\otimes G_0^*\otimes Y^* .
  \end{aligned}
$$
The dual of divergence on the quadratic fields with $Zz=0$ gives an exact sequence
$$
                   0\longrightarrow D\longrightarrow M
                          \longrightarrow C\longrightarrow0 .
 \tag{4}
$$
Indeed any linear polynomial can be integrated in a $y$ variable. Both maps in (2) lift to $M$ since no divergence condition enters either formula.

Take $SL(Y)$ scalars at weight eight in shear cohomology. By the [two sequences and Kostant formula](one-image.md#a-four-dimensional-character-calculation), the first cohomologies of $E_4,E_2,D,M$ identify via the $\rho$ connecting map with second cohomologies at weight ten of the full modules one quadratic degree below. The relevant full parts are as follows.

| module | full part before the external $Y$ tensors | highest weight | multiplicity |
|---|---|---|---:|
| $E_4$ | $B_{10,1}\otimes\operatorname{Sym}^4W$ | $(8,8,8,8)$ | 5 |
| $E_2$ | $B_{11,0}$ | $(9,8,8,8)$ | 1 |
| $D$ | $B_{11,1}\otimes W$ | $(8,8,8,8)$ | 1 |
| $M$ | $B_{11,1}\otimes\operatorname{Sym}^2W$ | $(9,8,8,8)$ | 7 |

For the external $Y^*$ or $\operatorname{Sym}^2Y^*$ the unshifted full first cohomology is impossible, and the full second at weight eight would have second entry six and third eight. For $\bigwedge^2Y^*$ in $M$ the corresponding first and shifted second would need $(8,8,7,8)$ and $(8,8,9,8)$, respectively, both nondominant. Also $H^0(M)=0$ since neither $(9,7,7,8)$ nor $(8,8,7,8)$ is dominant and the shifted first cohomology vanishes.

Here is an explicit identification of the maps on this table. Let $F$ be one of the five determinant-eight quartic functionals in the first row and $p$ the determinant-eight polynomial with one free linear output in $B_{11,0}\otimes W^*$ from the second row. Let $\lambda$ denote a determinant-eight functional on linear polynomials in $B_{11,1}\otimes W$. In the third row we will use $\lambda=R(p,\cdot)$. On all forty four-variable quadratic vectors, without imposing $Zz=0$ or divergence zero, consider the tensors
$$
                    F(ZQ),\qquad R(Zp),\qquad
                    \lambda(\operatorname{div}Z) .
 \tag{5}
$$
Each lies on a determinant-eight line in
$B_{11,1}\otimes\operatorname{Sym}^2 W\otimes W^*$.
Equivalently these lines label the copies of $(\det W)^8\otimes W$ counted in the last row.

For shear arguments $a,b\in Y$ write $\epsilon(a,b,\cdot)$ for contraction with a fixed volume form of $Y$. The second cohomology for a determinant summand paired with $Y^*$ is represented by multiplication by $\epsilon(a,b,\cdot)$. For a summand $(\det W)^8\otimes W$ paired with $\operatorname{Sym}^2Y^*$ it is represented by projecting the free linear output modulo $z$ and multiplying by the same alternating form. In detail, contract the identity in $W\otimes W^*$ with the latter projection, then symmetrize the two $Y^*$ factors. The resulting invariant two-cochain is nonzero and closed, as its $W$ component is in $Y$, killed by the shears. It has no invariant primitive. At weight ten a one-cochain in that copy would use the $z^*$ component of $W$ and an invariant in $Y^*\otimes\operatorname{Sym}^2Y^*$, which is zero. This verifies the identification on each copy. For $E_2$ a polynomial representative of the first cohomology modulo $\rho$ is $p\bmod z$ times $\epsilon(R(z,\cdot),a,\cdot)$, by the [connecting calculation](one-first.md#the-three-classes-from-the-missing-quadratic-component).

Consequently, on taking the symmetric $Y^*$ output in $M$, the maps from $E_4,E_2,D$ are precisely (5), up to nonzero scalar factors. The second map gives twice the symmetrization by the two terms of (2). The third is dual divergence. This uses naturality of the $\rho$ connecting map, since the multiplications and substitutions all lift before removing $\rho$.

The [first evaluation](one-last.log) gives rank seven in (5), including the divergence column. Hence $H^1(D)\to H^1(M)$ is injective and the six classes from $E_4,E_2$ remain independent modulo its image. From (4) it follows that
$$
           H^0(C)=0,\qquad
           H^1(E_4)\oplus H^1(E_2)\longrightarrow H^1(C)
                    \quad\text{is injective}.
$$
Equation (3) therefore forces both restored classes to vanish.

## The two derivatives

Choose $c_4=d_{\mathfrak n}F_4$ and $c_2=d_{\mathfrak n}F_2$ in $E_4,E_2$. The difference $\Phi_Q(F_4)-\Psi_R(F_2)-v$ lies in $H^0(C)$, hence is zero. Differentiate in $Q_0$. As $Zz=0$, the derivatives $h_4,h_2$ of the two primitives satisfy
$$
                        h_4(ZQ)-\Psi_R(h_2)(Z)=0 .
 \tag{6}
$$
The weight-five shear-invariant spaces are
$$
 \begin{array}{c|c|c}
  &\text{module}&\text{dimension}\\\hline
  h_4 & B'_{9,2}\otimes\operatorname{Sym}^4W\otimes Y^*
                                        &100-2=98\\
  h_2 & B'_{10,1}\otimes\operatorname{Sym}^2Y^*
                                        &3-0=3 .
 \end{array}
$$
The [character replay](one-last.py) uses $(8,7,7,5)$ and $(9,7,7,5)$ and their shifts of the last entry by two. The shifted first cohomology vanishes as above. The [joint evaluation](one-last.log) has rank $101$, so both derivatives vanish. In particular $F_2$ is already a primitive in $A_{11,1}\otimes\operatorname{Sym}^2Y^*$. This removes the last possible leading class in the low projection, proving (1). The fourth-degree primitive need not annihilate $z^4$ for this conclusion.

## Integer replay

Use the [pentahedral expansion and polarization](one-penta.md#pentahedral-evaluation). The [code](one-last.cpp) groups the cubic slots as follows. Each marked triple is completed to a determinant by a quartic input leg or by $z$, in that order. Free legs give linear outputs, multiplied symmetrically when there are two.

| test | cubic copies | full determinants | quartic marks | $z$ marks | $R$ pairs | free legs |
|---|---:|---:|---:|---:|---:|---:|
| $F$ | 10 | 4 | 4 | 0 | 1 | 0 |
| $p$ | 11 | 8 | 0 | 0 | 0 | 1 |
| $h_4$ | 9 | 1 | 4 | 2 | 2 | 1 |
| $h_2$ | 10 | 5 | 0 | 2 | 1 | 2 |

For (5) use the full forty vector values at twelve points. The $120$ quartic assignments have rank five. The linear and divergence columns raise this to seven. In (6) use the first four points and three coordinates of each linear output $m$ modulo $z$, namely $z_3m_i-z_i m_3$ for $0\le i<3$. These coordinates are independent since $z_3\ne0$. For each of the twelve resulting point and output pairs insert the fourteen trace columns for $Zz$ and $\operatorname{div}Z$ as in the previous tests. After this initial rank $168$, the $180$ quartic assignments gain $98$, and the $30$ quadratic assignments add three. These are lower bounds in characteristic zero by the same rational point lifts. All runs use signed overflow trapping.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-last.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-last.cpp -o "$out/last"
        "$out/last"
    done
} | cmp - one-last.log
~~~
