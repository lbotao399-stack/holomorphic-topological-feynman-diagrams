# A fourth length of the rank-one restriction

In the [projection](one-image.md#the-quotient-of-the-complex) keep the same minimal exterior count and now retain $\sigma\le2$. Write $H^{15}_{\le2}$ for the cohomology of this quotient. Then
$$
             H^{15}(X)\longrightarrow H^{15}_{\le2}(X)
                             \longrightarrow H^{15}_{\le2}(S)
$$
has zero first arrow. Here $X$ is the essential-cubic open and $S$ the union of smooth and nonzero-quartic opens, with the same support and principal weight twenty throughout.

The [two-excess equation](one-last.md) already removes all lengths through one. Thus at length two we need the preserving equations only. After the four translations there is one remaining exterior degree. Let $f$ count linear excesses, $a$ the cubic coefficient degree, and $b$ the quadratic excesses. The scalar possibilities with a shear are
$$
 \begin{array}{c|ccc}
      \text{potential degree}& f&a&b\\\hline
      4&1&10&2\\
      5&0&10&3
 \end{array}
$$
Indeed for $k$ positive slots of degrees $n_i$ one needs $k-f-b=-2$ and $2f+b+\sum_{i\ {\rm slots}}(n_i-3)=5$. The invariant condition gives $3a+\sum_{i\ {\rm slots}} n_i-2b-f=29$. The other possibility is one positive vector replacing the shear. The same cost calculation now requires either a quadratic vector with $(f,b)=(1,2)$ or a vector of cost two with $(f,b)=(0,3)$. There are no ordinary potential slots in these vector coefficients.

## The quartic and quadratic vectors

Use the [last derivative equation](one-last.md#the-two-derivatives) with $c_2=0$. The fourth-degree shear cycle has a primitive $F_4$ in $B'_{10,2}\otimes\operatorname{Sym}^4 W\otimes Y^*$ with $\partial_{Q_0}F_4=0$. To see that this primitive vanishes on $z^4$, restore the radial component $Zz=u z^2$ of the quadratic vector. The shear-invariant, $SL(Y)$-invariant summand at weight eight of
$$
                  B'_{11,2}\otimes G^*\otimes Y^*
$$
is zero. In fact its restriction to $G_0$ vanishes by $H^0(C)=0$ in the [preceding calculation](one-last.md#detecting-the-missing-component-classes). A remaining multiple of $u$ would require an invariant of weight seven in $B'_{11,2}\otimes Y^*$. This is zero by multiplicity zero of $(8,7,7,7)$ in $B_{11,2}$ and the vanishing of the shifted first cohomology.

This already removes the possible independent quadratic-vector coefficient. Also the difference between $F_4(ZQ+2u zQ)$ and the vector primitive of the [fourth-degree equation](one-traces.md#the-fourth-degree-equation) is such an invariant. Differentiating in $Q_0$ gives $5u F_4(z^4)=0$. Thus $F_4$ belongs to the original module with the pure test omitted and the quartic row is exact.

## Vectors of cost two

Return to the weighted frame with $x,y,z$ of weights $3,2,2$ and write $R_{\mathrm{pot}}=x^2/2+Q$ to distinguish the potential from the quadratic dual $R$. A tangent vector of cost two has
$$
         Zz=u z^3+vR_{\mathrm{pot}},\qquad
         Zx=xA_2,\qquad Zy=Y_3+x^2 k ,
$$
where the subscripts on $A_2,Y_3$ are degrees in $y,z$ and $k$ is a constant triple. This uses the [horizontal condition on $Zz$](one-image.md#keeping-the-translations-and-the-shears). Wedge vectors remove $k$. Indeed with $\nu$ the horizontal three-volume in $y$ choose a linear one-form $\alpha$ in $y$ satisfying $d_y\alpha=\iota_k\nu$. The wedge with horizontal contraction $d_h R_{\mathrm{pot}}\wedge d_h(x\alpha)$ has the required $x^2 k$ term up to sign. Here $d_h$ differentiates in $x,y$.

First set $v=0$. With $k$ removed, cancellation of the $x^2$ term in the potential variation and the divergence equation give
$$
    A_2=-\tfrac32 u z^2,\qquad \operatorname{div}_yY_3=-\tfrac32 u z^2,\qquad
    \delta Q=ZQ+3u z^2 Q .
 \tag{1}
$$
In the last expression use the four-variable part of $Z$. The notation $\delta Q$ here means the fifth-degree variation produced by the cubic. All these raw fields act tangentially on the pure potentials, so one can test the equation before taking their quotient by wedges. They form a shear module. On its subspace $u=0$ the dual of divergence gives
$$
       0\longrightarrow\operatorname{Sym}^2 W
          \longrightarrow\operatorname{Sym}^3 W\otimes Y^*
          \longrightarrow\{Z: Zz=\operatorname{div}Z=0\}^*
          \longrightarrow0 ,
 \tag{2}
$$
using homogeneous cubic vectors.

Tensor (2) with $B'_{11,3}$ and take weight eight. The middle term has no invariant, as its full highest weight would have to be $(8,7,7,8)$ and the shifted first cohomology cannot pair with $Y^*$. The left term has zero first cohomology. Indeed the full first and the shifted second cannot give scalar $SL(Y)$ weights by [Kostant's formula](one-image.md#a-four-dimensional-character-calculation). Hence every invariant on (1) is a multiple of $u$. Its coefficient is a scalar of weight six in $B'_{11,3}$, with [multiplicity one](one-fifth.log) of $(7,7,7,6)$ in the full module and no shifted correction. Denote a generator by $p_{\rm rad}$.

## The fifth-degree scalar

Enlarge the tests to $\operatorname{Sym}^5 W$ and restore $Q_0$. The first shear cohomology in $B'_{10,3}\otimes\operatorname{Sym}^5 W$ at weight eight vanishes, again by the scalar weights. Thus the fifth-degree cycle has a primitive $F$ there. Put $h=\partial_{Q_0}F$, $p=F(z^5)$. The positive vector equation gives
$$
                 F(ZQ+3u z^2 Q)-w(Z)=b_0 u p_{\rm rad},
$$
for a scalar $b_0$, with $w$ independent of $Q_0$. Indeed after taking translation cohomology the only preserving scalar substitution into a fifth-degree slot with no other ordinary input is (1). The primitive $w$ extends to the fixed raw vector module as in the [four translation argument](one-image.md#the-four-translation-equations). Differentiating in $Q_0$ gives
$$
                 h(ZQ+3u z^2 Q)+6u p=b_0 u\partial_{Q_0}p_{\rm rad},
                 \qquad \partial_{Q_0}p=h(z^5).
 \tag{3}
$$
At $u=0$ this imposes $h(ZQ)=0$ on every divergence-free cubic $y$ vector. The weight-five invariant space in $B'_{9,3}\otimes\operatorname{Sym}^5 W$ has dimension $79-1=78$ by the multiplicities of $(7,7,7,5)$ and $(7,7,7,7)$. The [evaluation below](#replay) has rank $78$, so $h=0$. It also gives $\partial_{Q_0}^2p_{\rm rad}\ne0$. Hence (3) forces $b_0=p=0$, and the primitive is in the original coefficient module.

The same second derivative excludes an independent positive-vector coefficient on the fields (1), since that coefficient would already be independent of $Q_0$. A remaining functional must factor through $v$. This scalar is the coefficient of $x^2/2$ in $Zz$ and is shear invariant. It is available for every $Q$. In fact for $v=1,u=k=0$ take $A_2=-\partial_zQ/2$ and choose $Y_3$ with divergence $-\partial_zQ/2$. The weights of this vector are $c=2,h=-1$, as for $Y_1$ in the [weight table](triangle.md#the-weights). Its $x^2\partial_z$ component has frame weight twelve. With the three quadratic excesses the cubic degree is $(75+12+12-7\cdot9)/3=12$ and the coefficient needs weight nine. But the required $(7,7,7,9)$ in $B_{12,3}$ is nondominant, with no shifted first cohomology. This exhausts the length-two vector possibilities.

## Replay

Use the [same points and determinant conventions](one-penta.md#pentahedral-evaluation). For $h$ take nine cubics. Complete seven triples of their slots to determinants, five using the input legs of the fifth-degree potential and two using $z$. Contract the last six slots with three $R$ pairs. Fix the first three colours to $0,1,2$ and sum over permutations with the two unused colours in increasing order. This counts each assignment once. Polarizing the five linear differences on $l_i l_j l_k l_m^2$ gives sixty ordered placements of $i,j,k$ with the two $m$ entries left unordered. The sum without division, combined with the omitted factor three in differentiating $Q$, evaluates twenty times the desired map. On the first four points quotient the eighty cubic vector values by the thirty trace columns at each point. These are the twenty coefficients of $Zz$ and ten of $\operatorname{div}Z$. The [replay](one-fifth.cpp) gives the rank gain $78$ from $150$ assignments.

For $p_{\rm rad}$ take eleven cubics with determinant groups
$$
 \begin{aligned}
 &(0,1,2,3),\ (4,5,3,6),\ (7,8,9,3),\ (5,0,2,1),\\
 &(9,7,5,6),\ (8,6,10,4),\ (2,10,9,z)
 \end{aligned}
$$
and quadratic pairs $(8,7),(10,1),(0,4)$. This is a determinant-weight-seven scalar with one marked form. Replacing two cubic copies by $z^3$ and doubling the sum gives $496$ modulo $1009$ and $1006$ modulo $1013$, verifying the second derivative in (3). The points lift to characteristic zero as before.

~~~sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
{
    python3 -IB one-fifth.py
    for p in 1009 1013; do
        c++ -std=c++20 -O3 -ftrapv -DPENTA_PRIME=$p one-fifth.cpp -o "$out/fifth"
        "$out/fifth"
    done
} | cmp - one-fifth.log
~~~
