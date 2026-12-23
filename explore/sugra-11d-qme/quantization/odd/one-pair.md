# All pairs of ordinary potentials

In the [minimal exterior projection](one-image.md#the-quotient-of-the-complex) on the rank-one support,
$$
              H^{15}(X)\longrightarrow H^{15}_{\le4}(X)
                               \quad\text{is zero}.
 \tag{1}
$$
This is the same degree and principal weight as in the [single-slot calculation](one-single.md). At later leading lengths every profile with two ordinary potentials, or with one positive vector and one ordinary potential, is also excluded. In this projection the untested leading profiles now have at least three slots when positive vectors are counted together with ordinary potentials.

## One calculation for seven profiles

Let $n\le m$ be the degrees of the two slots, treating a positive vector of cost $n-3$ as replacing a degree-$n$ slot. Let $f$ be the number of linear excesses. Before making the vector substitution the cubic degree $a$, quadratic excess count $b$ and length are
$$
              a=17-n-m-f,\qquad b=11-n-m-2f,\qquad
              \sigma=6-f-b.
$$
These follow from the same two weights $3a+n+m-2b-f=29$ and $n+m-6+b+2f=5$. The [earlier pair of quartics](one-double.md) treats $\sigma=3$. At $\sigma\ge4$ there are seven profiles. No three-slot term occurs at $\sigma=4$, since three ordinary slots leave cost at most two for excesses. Thus (1) follows once we exclude these pairs on the preserving step, together with the [single-slot results](one-single.md).

Use $T=\operatorname{Sym}^fY^*$. Write $L_i$ for the degree-$i$ test space annihilating $z^i$. Treat the two slots of equal degree symmetrically throughout. On the translation quotient a scalar term is a shear one-cocycle $c$ in $A_{a,b}\otimes L_n\otimes L_m\otimes T$. The [two preserving equations](one-double.md#two-quartic-inputs-in-rank-one) now read
$$
 \begin{aligned}
     c(U_n(Z),P_m)&=d_{\mathfrak n}v_n(Z,P_m),\\
     c(P_n,U_m(Z'))&=d_{\mathfrak n}v_m(P_n,Z'),\\
     v_n(Z,U_m(Z'))&=v_m(U_n(Z),Z') .
 \end{aligned}
 \tag{2}
$$
Here $P_i$ is a potential of degree $i$ and $U_i$ is its variation by a field of cost $i-3$. For equal degrees these are the two placements of the same vector coefficient. As before, at the preserving step only the substitutions of the cubic into those slots occur. Positive-vector brackets increase length. These equations include $c=0$, so they also test independent vector coefficients.

Restore $Q_0$ and include each $L_i$ in $\operatorname{Sym}^iW$. Let $E$ be the enlarged scalar module. In the first equation restrict initially to $Zz=\operatorname{div}Z=0$ and use the [dual of divergence](one-single.md#the-traceless-equations), with an additional $\operatorname{Sym}^mW$ on both sides. Thus its left and middle terms $D_n,M_n$ have common factor $B'_{a+1,b}\otimes\operatorname{Sym}^mW\otimes T$, tensored respectively with $\operatorname{Sym}^{n-3}W$ and $\operatorname{Sym}^{n-2}W\otimes Y^*$. Interchanging $n,m$ gives $D_m,M_m$.

The [integer characters](one-pair.py) are as follows. The column $h$ is the dimension of the invariant derivative space in $E$ after decreasing the cubic degree by one and changing the weight from eight to five. The last columns give the highest moving-field coefficient in each of the two slots, described below.

| $\sigma$ | $(n,m)$ | $f$ | $(a,b)$ | $H^1(E)$ | $H^1(D_n)$ | $H^1(D_m)$ | $h$ | radial $n,m$ |
|---:|---|---:|---|---:|---:|---:|---:|---|
| 4 | $(4,4)$ | 1 | $(8,1)$ | 5 | 2 | 2 | 127 | 2, 2 |
| 4 | $(4,5)$ | 0 | $(8,2)$ | 0 | 0 | 0 | 293 | 1, 0 |
| 5 | $(4,5)$ | 1 | $(7,0)$ | 0 | 0 | 0 | 26 | 0, 0 |
| 5 | $(4,6)$ | 0 | $(7,1)$ | 0 | 0 | 0 | 42 | 0, 0 |
| 6 | $(4,7)$ | 0 | $(6,0)$ | 0 | 0 | 0 | 1 | 0, 0 |
| 5 | $(5,5)$ | 0 | $(7,1)$ | 0 | 0 | 0 | 26 | 0, 0 |
| 6 | $(5,6)$ | 0 | $(6,0)$ | 0 | 0 | 0 | 3 | 0, 0 |

The [weights](one-image.md#a-four-dimensional-character-calculation) are unchanged from the single-slot argument, since the other full symmetric power is a $GL(W)$ factor. In particular each $M_i$ has zero invariant space at weight eight. The first cohomology columns use $(7+f,8,8,8)$ with one fewer quadratic dual. The derivative uses $(7+f,7,7,5)$ minus the shift to $(7+f,7,7,7)$. For equal slots the symmetric square of the $n$th power uses precisely the two-row partitions $(2n-j,j)$ for **even** $0\le j\le n$. The horizontal-strip calculation in the replay implements this by the alternating sum of products of symmetric powers of degrees $j,2n-j$ through the largest even $j$.

## The exceptional first cohomology

Only the quartic pair with a linear excess requires the [missing-component test](one-last.md#detecting-the-missing-component-classes). In the full modules at one lower quadratic degree take the five determinant-eight symmetric two-quartic functionals $F$ with eight cubic copies, and the two determinant-eight functionals $\lambda$ on a linear and a quartic slot with nine cubic copies. In the middle term the multiplicity of $(9,8,8,8)$ in
$B_{9,0}\otimes\operatorname{Sym}^2W\otimes\operatorname{Sym}^4W$ is twelve. As in the cited test, the maps into the symmetric $Y^*$ output of the middle term are detected on all forty quadratic vectors by
$$
                     F(ZQ,P_4),\qquad \lambda(\operatorname{div}Z,P_4).
$$
Indeed the extra full quartic slot does not affect the connecting map through $\rho$ or the symmetrized alternating-volume representatives. The [evaluations](one-pair.log) give rank $5+2=7$. The images of the two first cohomologies are independent and the map from $H^1(D_n)$ is injective.

Thus in every row of the table the equations force $c=d_{\mathfrak n}F$ in $E$. They also give zero invariant space on the fields $Zz=\operatorname{div}Z=0$ for each vector slot, by the long exact sequence for divergence. Consequently
$$
                    (\partial_{Q_0}F)(ZQ,P_m)=0 .
$$
It suffices to use the smaller-degree slot here. The [rank replay](one-pair.log) gives exactly $127,293,26,42,1,26,3$ in the order of the table. Hence $F$ is independent of $Q_0$.

## The two moving-field equations

The remaining invariant difference $F(U_n(Z),P_m)-v_n(Z,P_m)$ factors through $Zz$. On the fields $Z_r z=z^{n-2-3r}\mathcal R^r$ of the [single-slot recurrence](one-single.md#differentiating-the-radial-fields) write $p_{n,r}(P_m)$ for its value. Thus
$$
 \begin{aligned}
       p_{n,r}&\in B'_{a+1+r,b}\otimes\operatorname{Sym}^mW\otimes T,
                    \qquad\text{weight }11-n+3r,\\
       \partial_{Q_0}p_{n,r}&=r p_{n,r-1} \quad(r\ge1),\\
       \partial_{Q_0}p_{n,0}(P_m)&=(n+1)F(z^n,P_m).
 \end{aligned}
$$
The calculation applies with $P_m$ fixed and also with the two slots exchanged. The table counts the first line at $r=\lfloor(n-2)/3\rfloor$ and at its analogue for $m$. In particular every slot of degree at least five has zero highest coefficient here. Differentiating removes all its coefficients.

For a remaining quartic slot take $Zz=z^2$ and a field $Z'$ in the other slot with $Z'z=\operatorname{div}Z'=0$. The last equation of (2) gives
$$
                              p_{4,0}(Z'Q)=0 .
$$
The two residual dimensions in the first row are the same two-dimensional space, since the inputs are symmetric. The second row has one further dimension. The [radial tests](one-pair.log) give ranks two and one respectively. All invariant differences vanish. The last line of the recurrence therefore puts $F$ in the original test kernels in both slots. This gives the simultaneous primitive for (2).

## Replay

The [code](one-pair.cpp) uses the [pentahedral points](one-penta.md#pentahedral-evaluation). For the derivative tests use $a-1$ cubic copies, two ordinary inputs of degrees $n,m$ and two copies of $z$. Contract by seven determinants and $b$ quadratic pairs, leaving $f$ free linear legs tested on $z_3\partial_0-z_0\partial_3$. For the exceptional and radial tests use the degrees above and all eight or seven determinants respectively, with no marked $z$. Sum both orders for equal slots. Enumerate the five colours of each cubic, removing only repetitions in a determinant.

For the first slot of degree four the code evaluates on the fourth powers of 35 linear forms. Use the integer tuples of sum four in four nonnegative coordinates, replacing the four pure tuples by their unit vectors. Invert the fourth-power evaluation matrix with the multinomial coefficients included. This recovers the linear functional on quartics and thus its values on $ZQ$. For divergence one uses the first four unit vectors directly. Where the two traces must be removed, use the [26-dimensional projection](one-double.md#evaluation). The other slot is tested on a pure power of a varying linear form.

For a first slot of degree five test on $l_i^3(z_j\partial_k-z_k\partial_j)$ for distinct $i,j,k$. Recover evaluation on $l_i^3l_m^2$ from the second coefficient of the fifth-power test on $l_i+t l_m$. On $t=0,\ldots,5$ the integer weights $225,-770,1070,-780,305,-50$ give 120 times this coefficient, as checked on the six monomials. For the fifth-degree radial test multiply the five determinant differences directly and take the same coefficient. The common nonzero scales do not affect any rank. Each point lifts with unit denominators as before.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-pair.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-pair.cpp -o "$out/pair"
        "$out/pair"
    done
} | cmp - one-pair.log
~~~
