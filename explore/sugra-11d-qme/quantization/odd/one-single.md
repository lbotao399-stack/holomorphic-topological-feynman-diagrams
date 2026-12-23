# All single ordinary slots and the fifth length

Use the [minimal exterior projection](one-image.md#the-quotient-of-the-complex) with the same rank-one support, weight twenty and ordinary degree fifteen. Increase the cut to $\sigma\le3$. Then
$$
                         H^{15}(X)\longrightarrow H^{15}_{\le3}(X)
                                  \quad\text{is zero}.
 \tag{1}
$$
Thus the corresponding projection on $S$ also receives zero. At any later leading length, a single ordinary potential and its corresponding positive-vector coefficient are excluded as well. The other multi-input profiles require their own tests.

In fact the [fourth length](one-fifth.md) already removes all lengths below three. At length three a pair of ordinary slots necessarily consists of [two quartics](one-double.md), already excluded. The following table treats every single slot of degree $n$ at leading length $\sigma\ge3$. Let $f,b$ count the linear and quadratic excesses and $a$ the degree in the cubic. After the four translation equations,
$$
      b=8-n-2f,\qquad a=15-n-f,\qquad \sigma=5-f-b.
$$
These follow from cost five and $3a+n-2b-f=29$. For a single positive vector with no ordinary slot, let $n-3$ be its cost. The same $f,b,\sigma$ apply. The preserving substitution replaces one ordinary input by one positive vector. Thus these two types form a separate test on the preserving step.

## All relevant tangent vector fields

Write $\mathcal R=x^2/2+Q$ for the potential, to distinguish it from the quadratic dual $R$. At cost $n-3$ the [horizontal condition](one-image.md#keeping-the-translations-and-the-shears) requires the $z$ component of a tangent field to be a linear combination of
$$
               Z_r z=z^k\mathcal R^r,\qquad
               k=n-2-3r,\qquad 0\le r\le\lfloor(n-2)/3\rfloor .
$$
For such a component the degree-$n$ variation of the potential is
$$
                  U(Z_r)=Z_r\mathcal R+
                           \frac{k}{r+1}z^{k-1}\mathcal R^{r+1}.
 \tag{2}
$$
The second term is zero for $k=0$. Indeed the differential of $Z_r z$ wedged with $d\mathcal R$ contributes $k z^{k-1}\mathcal R^r dz\wedge d\mathcal R$. We take divergence-free lifts making (2) independent of $x$.

Here are direct polynomial lifts. Write $Z_rx=x\sum_i x^{2i}A_i$ and $Z_ry=\sum_i x^{2i}Y_i$ with the sums over nonnegative $x$ powers of the required weight. Let $W_i$ be the $x^{2i}$ coefficient of
$$
            (Z_r z)\partial_zQ + \frac{k}{r+1}z^{k-1}\mathcal R^{r+1}.
$$
From highest $i$ down, solve
$$
 \begin{aligned}
             A_i &=-W_{i+1}-Y_{i+1}Q,\\
             \operatorname{div}_yY_i&=-[x^{2i}]\partial_z(Z_r z)-(2i+1)A_i .
 \end{aligned}
$$
The last equation is solved by integrating in one $y$ variable. Terms of negative required degree are zero. This produces the desired fields at every cubic. In the kernel of the $z$ component the top $Y_i$ has zero divergence. If $i>0$, remove it by the wedge with horizontal contraction $d_h\mathcal R\wedge d_h(x^{2i-1}\alpha)$ where $d_y\alpha=\iota_{Y_i}\nu$ for the three-volume $\nu$. Induction leaves just the homogeneous degree-$(n-2)$ fields on $y,z$ satisfying
$$
                        Zz=0,\qquad \operatorname{div}Z=0 .
$$
Denote this raw space by $G_0$ before dividing by any further wedges. Its variation is $ZQ$. Wedge vectors kill both $z$ and $\mathcal R$. The span of the $z$ components above is a trivial shear module in the moving family: acting on $\mathcal R$ in the coefficients accounts for the derivative of $Q$ in the moving field. Equivalently, the component is written in the two functions $z,\mathcal R$ transported together, before removing the pure cubic coefficient.

## The traceless equations

For brevity in this calculation put $T=\operatorname{Sym}^fY^*$. Use the [translation and shear equations](one-image.md#the-four-translation-equations). A scalar candidate $c$ is a shear one-cocycle in $A_{a,b}\otimes L_n\otimes T$ with $L_n$ the subspace of $\operatorname{Sym}^nW$ annihilating $z^n$. Its vector equation requires
$$
                   c(U(Z))=d_{\mathfrak n}v(Z).
 \tag{3}
$$
The positive-vector coefficient $v$ is evaluated on the actual tangent fields modulo wedges. The same relation includes a candidate with $c=0$. At fixed leading length all other substitutions with a positive vector would require another ordinary slot. The shear action on a moving vector is included in $d_{\mathfrak n}$. As in [the two-quartic calculation](one-double.md), one may pass to the top translation quotient, choose polynomial $c$, and evaluate $v$ on the raw fields using extension of sections over the full cubic space.

Restore $Q_0$ and enlarge $L_n$ to the full symmetric power. Denote the new scalar coefficient module by $E=B'_{a,b}\otimes\operatorname{Sym}^n W\otimes T$. Restrict (3) first to $G_0$. As in the [two-excess test](one-last.md#detecting-the-missing-component-classes), use the dual of divergence
$$
 0\longrightarrow D\longrightarrow M
       \longrightarrow B'_{a+1,b}\otimes G_0^*\otimes T\longrightarrow0 ,
$$
where $D$ and $M$ have the common factor $B'_{a+1,b}\otimes T$ tensored with $\operatorname{Sym}^{n-3}W$ and $\operatorname{Sym}^{n-2}W\otimes Y^*$ respectively. All shear cohomologies here are the $SL(Y)$ invariants of weight eight.

The [character calculation](one-single.py) gives the following. The column $h$ counts weight-five shear invariants in $B'_{a-1,b}\otimes\operatorname{Sym}^n W\otimes T$. The last column counts the possible invariant coefficients for the fields $Z_r$ of (2) if the functional vanishes on $G_0$, in order of increasing $r$.

| $\sigma$ | $n$ | $f$ | $a$ | $b$ | $H^1(E)$ | $H^1(D)$ | $h$ | radial dimensions |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 4 | 2 | 9 | 0 | 0 | 0 | 6 | 0 |
| 3 | 5 | 1 | 9 | 1 | 1 | 1 | 22 | 0, 0 |
| 3 | 6 | 0 | 9 | 2 | 0 | 0 | 20 | 1, 0 |
| 4 | 6 | 1 | 8 | 0 | 0 | 0 | 1 | 0, 0 |
| 4 | 7 | 0 | 8 | 1 | 0 | 0 | 1 | 0, 0 |
| 5 | 8 | 0 | 7 | 0 | 0 | 0 | 0 | 0, 0, 0 |

For $E,D$ the possible first cohomology comes from the shifted second cohomology with highest weight $(7+f,8,8,8)$. The unshifted first and second vanish by [Kostant's formula](one-image.md#a-four-dimensional-character-calculation). Also $H^0(M)=0$. The free $Y$ factors in $M$ pair with the three-variable types $(7+f+1,7,7)$ and, for $f>0$, $(7+f,8,7)$. Appending eight is nondominant, and the shifted first cohomology cannot contribute since it would require third entry nine. The $h$ column uses $(7+f,7,7,5)$ minus the $\rho$ shift $(7+f,7,7,7)$.

In the single exceptional row $(n,f)=(5,1)$ the maps from $H^1(E)$ and $H^1(D)$ to $H^1(M)$ are independent. The same [determinant-eight argument](one-last.md#detecting-the-missing-component-classes) applies with the quartic functional replaced by a fifth-degree functional $F_5$ in $B_{9,0}\otimes\operatorname{Sym}^5 W$, and the divergence test by a quadratic functional $\lambda$ in $B_{10,0}\otimes\operatorname{Sym}^2 W$. The maps on the two determinant lines are
$$
                     F_5(ZQ),\qquad \lambda(\operatorname{div} Z)
$$
on all four-variable cubic fields. Indeed multiplication by the alternating three-volume on the two shear arguments and symmetrization in the two $Y^*$ outputs gives their shifted second cohomology images. The middle multiplicity of $(9,8,8,8)$ is three. The [replay](one-single.log) gives rank two for the displayed maps.

It follows in every row that (3) forces $c=d_{\mathfrak n}F$ in $E$, and that the weight-eight invariant space in the coefficient of $G_0^*$ vanishes. Hence
$$
                   F(ZQ)=v(Z),\qquad
                   (\partial_{Q_0}F)(ZQ)=0 \qquad(Z\in G_0).
$$
The second equation uses $Zz=0$ and the independence of $v$ from $Q_0$ on fixed raw fields. The [evaluations below](#replay) give ranks $6,22,20,1,1$ in the five nonempty $h$ spaces, so $F$ is independent of $Q_0$.

## Differentiating the radial fields

The remaining invariant functional $F(U(Z))-v(Z)$ factors through the $z$ component. On $Z_r$ denote its value by $p_r$. The $z$ weight of $Z_r$ is $k-1=n-3-3r$ and its $x^{2r} z^k\partial_z$ term has frame weight $6r-6(k-1)$. The coefficient therefore lies in
$$
                  B'_{a+1+r,b}\otimes T
                        \quad\text{at weight }11-n+3r .
$$
For instance the cubic degree follows from $75+4b+5f+6r-6(k-1)-7(9-k)=3(a+1+r)$. The invariant counts in the last column use $(7+f,7,7,11-n+3r)$ and the shift of its last entry by two. In particular the highest $r$ coefficient in every row is zero.

For $r\ge1$, differentiate (2) in $Q_0$. Although the physical field strength is independent of $Q_0$, the chosen lift $Z_r$ varies with it. Its derivative has
$$
           (\partial_{Q_0}Z_r)z=r z^{k+3}\mathcal R^{r-1}.
$$
The two additional terms in differentiating (2) are
$$
              Z_r(z^3)+kz^{k-1}\mathcal R^r z^3
                        =(k+3)z^{k+2}\mathcal R^r.
$$
These are exactly the second term of (2) for $\partial_{Q_0}Z_r$, including the factor $r$. Thus
$$
              \partial_{Q_0}U(Z_r)=U(\partial_{Q_0}Z_r),
                  \qquad \partial_{Q_0}p_r=r p_{r-1} .
$$
Here the underlying fields and their wedge quotient are defined by $dz\wedge d\mathcal R$, unchanged on varying $Q_0$. Therefore $v$ differentiates solely by varying its argument. The derivative of a tangent lift is still tangent and its difference from $r Z_{r-1}$ has zero $z$ component. This proves the recurrence without choosing compatible splittings. The vanishing of the top term removes every $p_r$, including the potential one-dimensional term at $n=6,f=0$.

At $r=0$ the two additional terms instead give $(n+1)z^n$, while the differentiated field has zero $z$ component. Consequently
$$
                    0=\partial_{Q_0}p_0=(n+1)F(z^n).
$$
The primitive belongs to the original module and removes $v$ together with $c$. This also excludes a separate vector class and proves (1).

## Replay

Use the [pentahedral points and determinant conventions](one-penta.md#pentahedral-evaluation). For the derivative columns there are $a-1$ cubic copies, $n$ potential legs, two $z$ legs, $b$ quadratic pairs and $f$ free linear legs. Use seven determinants, each containing at most one potential leg and at most one $z$. If $s$ determinants contain both, then $5-n+s$ contain neither, $n-s$ contain only a potential leg and $2-s$ contain only $z$. The [code](one-single.cpp) takes the free outputs modulo $z$ by evaluating a linear polynomial $l$ on $z_3\partial_0-z_0\partial_3$. For $n=4$ use $s=0$ and the previous trace projection. Otherwise use every admissible $s$ and test on
$$
                     l_i^{n-2}(z_j\partial_k-z_k\partial_j),
                \qquad i,j,k\ \text{distinct coordinate labels}.
$$
These kill $z$ and have zero divergence. To evaluate on $l_i^{n-2}l_m^2$, insert $l_i+t l_m$ in all potential legs and take the coefficient of $t^2$, which supplies a common factor $\binom n2$. The common derivative factor three is omitted.

For the two determinant-eight columns take nine cubics with three full determinants and five marked triples, or ten cubics with six full determinants and two marked triples, respectively. Evaluate on $l_i^3\partial_j$ with no trace projection. The rational lifts of the points and signed overflow checks are as in the preceding tests.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-single.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-single.cpp -o "$out/single"
        "$out/single"
    done
} | cmp - one-single.log
~~~
