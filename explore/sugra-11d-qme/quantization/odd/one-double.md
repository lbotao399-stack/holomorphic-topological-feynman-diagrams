# Two quartic inputs in rank one

After the [fourth length](one-fifth.md) the first new scalar profile with two ordinary slots has $\sigma=3$ and consists of two fourth-degree potentials and three quadratic excesses. We exclude this profile and its associated quadratic-vector coefficient in the minimal exterior count on $X$. The two-vector equation is needed.

Use the [translation quotient and shear modules](one-image.md#a-four-dimensional-character-calculation) and let $L\subset\operatorname{Sym}^4 W$ annihilate $z^4$. Let $c$ be the scalar shear one-cocycle in $A_{9,3}\otimes\operatorname{Sym}^2 L$. Write
$$
                  U_Z=ZQ+2u zQ
$$
for the variation by the [quadratic vector](one-traces.md#the-fourth-degree-equation) with $Zz=u z^2$. After taking translation cohomology the preserving equations require a coefficient $v$ in $A_{10,3}\otimes G^*\otimes L$ with
$$
 \begin{aligned}
                c(U_Z,P)&=(d_{\mathfrak n}v)(Z,P),\\
                v(Z,U_{Z'})-v(Z',U_Z)&=0 ,
 \end{aligned}
 \tag{1}
$$
where $P$ is an arbitrary fourth-degree potential. Use the symmetric bilinear coefficient of the pair of slots, absorbing the common polarization factor into $v$.

In fact the two projections use four translations with either one shear and one quadratic vector or two quadratic vectors. At this step the only positive substitutions in these components evaluate a fourth-degree slot on $U_Z$. The bracket of two positive vectors increases length, as does a translation bracket with a quadratic vector. The shear bracket is included in $d_{\mathfrak n}$. Thus the preserving differential besides the translations is the shear differential and ordinary alternating insertion of $U_Z$, both preserving the number of translations. The projection to their top quotient is a chain map. One may work with the actual tangent fields and all of $G^*$ since the wedge directions act trivially in $U_Z$. The projection of a global cocycle can be written with $c$ polynomial, as its first sheaf cohomology vanishes by the [four translation calculation](one-image.md#the-four-translation-equations). Then the local $v$ glue in the coefficient complex, since the component of the cocycle condition with one Čech degree and one vector says precisely that their differences are zero. The same statements hold in an affine de Rham resolution by taking the degree-zero flat sections. Inclusion in the fixed test spaces gives polynomial sections by extension across the complement of $X$.

## Two independent rank tests

Restore $Q_0$ and use the full symmetric square of $\operatorname{Sym}^4 W$. First shear cohomology in the scalar invariant weights vanishes by the [Kostant calculation](one-image.md#a-four-dimensional-character-calculation), since neither full first cohomology nor shifted second cohomology can give scalar $SL(Y)$ weights. Write $c=d_{\mathfrak n}F$ in the enlarged module. Thus
$$
                   F(U_Z,P)-v(Z,P)
$$
is shear invariant at weight eight in $B'_{10,3}\otimes G^*\otimes\operatorname{Sym}^4 W$.

On the traceless subspace $G_0$ with $Zz=\operatorname{div} Z=0$ there is no such invariant. Use the dual of divergence
$$
                 0\longrightarrow W\longrightarrow
                 \operatorname{Sym}^2W\otimes Y^*
                    \longrightarrow G_0^*\longrightarrow0 .
$$
After tensoring with $B'_{10,3}\otimes\operatorname{Sym}^4 W$, the middle term has no invariant since $(8,7,7,8)$ is nondominant and the shifted first cohomology cannot pair with $Y^*$. The left term has no first cohomology by the scalar weights just used. Hence for some shear invariant $p$ of weight seven,
$$
                 F(U_Z,P)-v(Z,P)=u\,p(P),
                   \qquad p\in B'_{10,3}\otimes\operatorname{Sym}^4 W .
 \tag{2}
$$

Put $h=\partial_{Q_0}F$. Differentiate (2) at $Z\in G_0$ to get
$$
                  h(ZQ,P)=0,\qquad
                  h\in B'_{8,3}\otimes\operatorname{Sym}^2
                                    (\operatorname{Sym}^4 W).
 \tag{3}
$$
The shear-invariant weight-five space in (3) has dimension $508-22=486$. The two numbers are the multiplicities for $(7,7,7,5)$ and $(7,7,7,7)$ in the corresponding full modules. The [character calculation](one-double.py) uses the horizontal-strip rule twice and the decomposition of $\operatorname{Sym}^2(\operatorname{Sym}^4 W)$ into the three partitions $(8),(6,2),(4,4)$. Equivalently take the alternating sum of the products $\operatorname{Sym}^{8-j} W\otimes\operatorname{Sym}^j W$ for $0\le j\le4$. The [evaluation](one-double.log) gives rank $486$, so $h=0$.

Substitute $P=U_{Z'}$ in (2) and alternate in $Z,Z'$. Symmetry of $F$ and the second equation in (1) imply
$$
                         u\,p(U_{Z'})-u'\,p(U_Z)=0 .
$$
Taking $u'=1$ and $Z\in G_0$ gives $p(ZQ)=0$. The dimension of the invariant space for $p$ is the multiplicity of $(7,7,7,7)$, equal to nine. The radial test gives rank nine and hence $p=0$. Finally differentiating (2) with $u=1$ gives $5F(z^4,P)=0$. Thus $F$ is independent of $Q_0$ and belongs to $\operatorname{Sym}^2 L$ in its ordinary slots. Both components in (1) are removed by the same primitive, including the case $c=0$.

## Evaluation

The [replay](one-double.cpp) uses the [pentahedral points](one-penta.md#pentahedral-evaluation). For (3) contract eight cubic copies, the two quartic inputs and two marked copies of $z$ by seven determinants and three $R$ pairs. The 34 labels contain three occurrences of each of $0,\ldots,7$ for cubic copies, four each of $8,9$ for quartic slots and one each of $10,11$ for $z$. The first 28 places are the determinants. Symmetrize the two input assignments. The initial determinant uses either four cubic legs or three with a marked leg. In the latter case order the two unused colours before summing over permutations.

At the first 21 points put $P=l_2^4$. At the last three use $P=(l_0+c l_2)^4$ with the recorded integer generator for $c$. For legs of the other quartic occurring in determinants move the leg to the last place, keeping the sign, and use the complementary difference as before. For legs in $R$ pairs, expand in the four coordinate functionals. The $i$th functional is the difference of coordinates $i$ and $4$ since the representative has coordinate $4$ zero. This reduces to the same 715 products of four differences.

The projected vector basis uses the three derivatives $\partial_j-(z_j/z_0)\partial_0$ for $1\le j\le3$ times the ten quadratic monomials. The four vectors with $j=1$ and monomial $l_1l_i$ split the divergence. Indeed their divergences are $l_i+\delta_{i1}l_1-\delta_{i0}(z_1/z_0)l_1$. The code subtracts this splitting from the other 26 vectors. Thus there are $24\cdot26=624$ scalar evaluations in (3). For the radial rank use the first twelve points and ten cubic copies. Put twelve legs in three determinants, twelve more in four triples completed by the quartic legs, and the last six into three $R$ pairs. Both ranks hold at both primes, hence as lower bounds over the rationals. Each point lifts with unit denominators and all signed operations are overflow checked.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-double.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-double.cpp -o "$out/double"
        "$out/double"
    done
} | cmp - one-double.log
~~~
