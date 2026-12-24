# Family C at determinant ten

At effective gauge degree $q=20-h$ for $h$ positive vector arguments, the [two-tail family](double.md) contributes no passive vector-cohomology type. This includes closed-current jets and ordered spinors. The calculation is on the joining and singleton page. In particular no transport equation on a current enters the proof.

## Resolving both radical labels

Keep two even heads $U$, two odd tails $W$ and two even radical labels spanning $R$. On the path tensor take the cochains of the abelian replacements into $R$ from the superspace $U\oplus W$, with even part $K=\operatorname{Hom}(U,R)$ and odd part $P=\operatorname{Hom}(W,R)$. Apply the [simultaneous cochain calculation](../spin-eleven/second.md#simultaneous-resolution-of-the-last-label) with the character
$$
          \det K\otimes\det P^*=(\det U)^{-2}(\det W)^2
$$
and subtract four from the cochain degree. This gives factors $\Lambda^k K$, $\operatorname{Sym}^j P^*$ and $\det P^*$ in degree $j-k$. Select total radical degree $2p$ and **polynomial** radical representations. Multiplication by a radical pair preserves this condition.

For a transposed endpoint diagram $\lambda$ and radical type $(u,v)$ with $u\ge v\ge0$, $u+v=2p\le16$, the parabolic formula moves positions $i+1,d+2$ to the front with $0\le i\le d$. Thus
$$
 \lambda_{i+1}=u+i,\qquad \lambda_{d+2}=v+d,\qquad
 \nu=(\lambda_1+2,\ldots,\lambda_i+2,
      \lambda_{i+2}+1,\ldots,\lambda_{d+1}+1,\lambda_{d+3},\ldots)
$$
is the remaining type before the twist, and the cochain degree before the shift is $i+d$. Empty intervals are omitted. Indeed this is the ordinary two-row shifted permutation formula. Taking the multilinear part in the other labels and then the signed tensor powers gives the same formula on $U\oplus W$ by semisimplicity.

Identify $W=U^*$ and resolve the three symmetric lowerings by chains of degree $r$. In diagonal character $(\det U)^\ell$, $\ell\ge17$, the twist and the hook bound require
$$
                      \nu_2\ge\ell+4,\qquad \nu_3\le2 .
$$
At $i<2$ the second row is at most $u+i+1\le18$. At $i>2$ the third is at least $u+i+2$, and at $i=2,d>2$ it is at least $v+d+1$. Hence $i=d=2$. Hook freeness over the odd lowerings gives zero positive symmetric-lowering homology. The [endpoint sequence](../endpoint.md#taking-a-quotient-before-the-joining-map) applies on the remaining representation with this twist. The central scalar of the twist is zero. At $\ell=17$ the mixed highest part is exactly
$$
       \lambda=(19+a,19+b,u+2,v+2,2^b,1^{a-b}),\qquad a\ge b\ge0.
$$
Indeed $\nu=(21+a,21+b,2^b,1^{a-b})$. As the last map of the endpoint sequence raises the effective degree by one, it suffices to test the symmetric-lowering quotient at the same $q$ for successive $\ell\ge17$.

Use the mixed cap on $U,W$ and the [three-axis insertion](tail.md#three-independent-momentum-directions) with exterior radical pairs and contracting spin $8-p$. They commute with the resolutions with the total signs. To see the inserted pair on the parabolic cohomology, first use an ordinary space in place of $U\oplus W$. Order its first two labels before $R$ and the remaining labels after $R$. In the extremal tensor wedge all four cochain labels for the first two directions and both dual directions of $R$. This is harmonic. Every replacement either duplicates a cochain label or kills the tensor, and the reverse replacements from $R$ raise into one of the first two rows. Appending radical labels on this component is the ordinary two-row Pieri multiplication. More explicitly the first two counts and then the total first four counts are maximal. The component of each two-box inclusion on these counts is nonzero by the highest source projection. The unchanged last-label column lengths pair with the same cochain wedge at the target. Projection onto these counts commutes with appending the radical pair. These coefficient maps on the ordinary multiplicity lines persist under signed specialization.

The [comparison of multiplication and the linear covers](double.md#the-fresh-labels) applies through $u+v=10$, including the outgoing targets. Indeed on the genuine family $q\ge16+p$, so only $p\le4$ is tested. The two saturated rows, unique filling and determinant-square multiplication in that comparison use only $u+v\le16$ and $u+2\le19$. The scalar-to-all-labels identification on both sides matches the pair maps simultaneously. The cap on the mixed quotient is the highest projection by the endpoint sequence. Taking its two old contracted positions gives the same cap comparison around each diamond. Thus the ranks of the combined tested maps suffice.

## The full radical calculation

Let $e$ be excess path length over one per path and $q_c$ the current degree. In the simultaneous resolution the physical counts and the degree are
$$
 \begin{aligned}
 \#U-\#W &= 2\ell+k+j+4+2r,\qquad \#R=2p+4+j-k,\\
 q&=\ell-1+p+e+q_c+j-k-r,\\
 \beta&=15+e-(\#U-\#W-\#R)/2
         =q-18-2(\ell-17)-q_c-j .
 \end{aligned}
$$
Here $\beta$ counts omissions $H$ among the fifteen $U,U$ singletons and costs $m-n_U$ on the other paths of length $m$ and head count $n_U$. Thus $h\le2$ and only at $h=0$ can there be a current, a single two-form.

Extend to all rational radical representations with integral $p\le8$. The polynomial ones form a subcomplex. It suffices to exclude the full complex at $q$ and its quotient by the polynomial part at $q-1$. All extensions are bounded at fixed spatial size by the counts above. Take first the filtration by $j$ in both calculations. The action of a symmetric lowering on the cochains raises $j$ and drops out. Then separate the number $n$ of radical-radical singletons by filtering by $n-p$. A lowering creating such a singleton disappears and the cap never uses one.

On the full complex the separated pure factor is the [binary Koszul calculation](quadratic.md#the-pure-singleton-calculation) with contracting spin $8-p$. At $p\le6$ allow one active momentum axis and $n$ singleton boxes. At seven allow two axes with $n$ boxes, or three with $n-1$ by the three-axis detector. At eight allow three axes and $n$ boxes. The nonpure tensor has a separate polynomial radical action on its $2p+4+j-2n$ entries including the $K$ chains. The $P^*$ cochains are passive here. It suffices to take the balanced weight on these entries since every two-row representation contains it. The action used for this balance need not preserve the pure column variables.

Use the [eight-direction marked calculation](../spin-ten/second.md#the-marked-differential) with two radical labels. A chain $K$ is a length-zero mark with a tail and its indicated radical label. There are four exterior singleton columns with one head and one radical label. Keep one free horizontal strip for the scalar mixed column. Before the paired shuffle the ordinary doubleton degree minus $r$ is
$$
 D_0=q-\ell+1-j-p+k-q_c-
      \sum_{\text{other physical marks}}(m-1).
$$
The other marks here exclude the ordinary doubletons and all the cost-zero columns. The label of a radical end is unchanged in the one-box differential. The passive spatial types required at $h=0,1$ are $(10^5),(11,10,10,10,8)$. At $h=2$ allow the entire [exterior square of the quadratics](pairs.py), complemented at width twelve.

The [enumeration](ten-double.py) tests $\ell=18$, $j=2$, $q_c=2$ and $p=7,8$ by the spatial bounds alone. It keeps two terms, both at $h=0$:
$$
 (\ell,j,p)=(18,0,0),(17,2,-1),\qquad
 H=n=0,\quad k=4,\quad (z_1,z_2,z_3,z_4)=(7,7,7,7).
$$
Here $z_i$ are the four paired lengths. Only the four $K$ marks occur. On this determinant line the first marked map replaces one $K$ by its head-radical singleton and wedges the first direction. The three remaining chain labels detect the omitted one, as in the [zero-omission calculation](double.md#the-one-momentum-terms). This is injective with arbitrary passive cochain factors.

In all other rows use $-2\le p\le6$ from the nonpure count and $j\le1$. For each paired shape add the spectator from the vector weight, the scalar and momentum strips and the allowed pure boxes. Use the [ordinary marked ranks](../spin-ten/second.md#spatial-tests-and-ranks) on the remaining marks. The [record](ten-double.log) gives

| $h$ | Blocks | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 0 | 322 | 2 | 1074 | 1072 |
| 1 | 19 | 0 | 44 | 44 |
| 2 | 1 | 0 | 1 | 1 |

The spatial highest and diagonal invariant dimensions are checked by characteristic-zero weight alternation. Each incoming image is reconstructed before testing the one-box compositions. The rank sum on every block exhausts its dimension modulo $1009$ and $1013$, proving the same over the rationals.

## The quotient of negative second weight

At $q'=19-h$ the budget forces $\ell=17$, $q_c=0$, $h+j+n\le1$. Take the nonpure calculation first, as a representation of the radical plane. In the full radical weight $(f,v)$ with $f=2p-v$ keep $v<0$ and filter by $v$. Insertion can only increase $v$. Its preserving part takes $(f,v)$ to $(f+2,v)$. On the highest vectors it appends the pure singleton $X_{11}$ and on the representation line it multiplies by the corresponding quadratic $G_i(w)$ in a binary variable $w$ of degree $f-v$. This follows by taking the coefficient of the highest fresh pair in the Cartan product. The choice of these two labels $1,2$ is internal to $R$.

Resolve this highest kernel by the raising $2\to1$, with cochain degree $c=0,1$. It maps the weight $(f,v)$ onto $(f+1,v-1)$ by the two-label strings, and commutes with adjoining $X_{11}$. Using the full first and second weights $f+c,v-c$, the number of second radical labels in the physical words and $K$ chains is at most $v-c+2+j\le1+j-c$, including the determinant correction. In particular
$$
                              k\le3+j-c .
$$
The first weight in the physical words and chains is at least $2p+3$. At most ten head-radical singletons, two $K$ labels and at most two further first labels from cost one can contribute. Hence $p\le5$.

At fixed $c$ and fixed columns other than $X_{11}$ use the two lines
$$
                  \mathcal O(2p-2v,-2(8-p)-2)
$$
with multiplication by the axis products $G_i F_i$. Keep the sum of momentum and $X_{11}$ degrees fixed. The $H^1$ row in the required range realizes the insertion by Serre duality. There is no outgoing higher differential at $p\le5$. An incoming one from $H^2$ would start two pure singleton counts earlier, impossible at $n\le1$. Locally an invertible product removes $X_{11}$ with one momentum. Let $n'\le n$ count the unchanged pure columns. After allowing the other two momentum strips and the scalar strip the first two rows before them need $20-2h$ boxes.

Write $y$ for the number of head-radical singletons and $z$ for the number of radical labels of the other physical marks. Then
$$
 y=2p+4+j-2n-k-z .
$$
Since $H\le1$, the first paired length is at most $D_0=z_1+z_2-z_4$. The first two spatial rows consequently have at most
$$
 2(3+D_0)+y+n'+\sum_{\text{other physical marks}}\min(2,m)
             \le17-3h-2j+k-3n+n' .
$$
Indeed the gain $\min(2,m)-2(m-1)$ minus a mark's radical count is at most one per unit of marked cost, with equality at positive cost only for a tail-tail singleton. This bound uses the unchanged nonpure columns at the tested $n$ and holds after the local contraction.

The required count is possible only for $h=j=c=n=0$, $k=3$ with one tail-tail singleton and no omissions. Here $v=-1$ and the two first-label chains and one second-label chain exhaust the available second labels. All $y=2p+1$ head-radical singletons have first radical label. Equality forces $z_1=D_0$, $z_2=z_3=z_4$. Thus the remaining three spatial rows are equal and the colour type is a determinant. All marked spatial entries occupy the first two rows. In the complementary highest coefficient they use only the last two directions, since every other box of the first two required rows is already prescribed. In particular direction one is absent. On the first marked map project to removal of the unique second-label chain, keeping the tail-tail singleton. The exchange of the equal fifth and sixth paired rows wedges direction one and creates a head singleton with the second radical label. The symmetric two-by-two replacement matrices detect both chain components. No other mark can give this target and there are no incoming terms at zero omissions. This removes the equality case. The quotient therefore gives zero in the preceding degree, completing the polynomial comparison.

Run
~~~sh
python3 -IB ten-double.py | cmp - ten-double.log
python3 -IB ten-double.py 1013 | cmp - ten-double.log
~~~
