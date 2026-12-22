# Fourth order with an arbitrary product seed

Work at weights 25 and 35 and in the [relative conventions](horizontal.md). By the [endpoint calculation](../endpoint.md#the-induced-differential-on-the-quotient), subtracting the differential of an eleven-input lift of the planar restriction puts the fourth-order defect in the form
$$
 R'_4=D_1\cdots D_{10} C,\qquad C\in B^{12}_{25}.
$$
Here $B$ is the invariant positive tensor quotient by derivatives and the ten single-action images, with differential $q_+$. The preliminary bounds below apply even when the seed is obtained by inversion of the tenfold product alone. The [shear insertion](refinement.md) sharpens the bound for closed seeds to zero.

Let $K^m$ be the kernel of the tenfold product from $B^m_{25}$ to $S^m_{35}$. Then
$$
 \begin{aligned}
 [R_4]=0
 &\quad\Longleftrightarrow\quad
 C\in q_+ B^{11}_{25}+K^{12},\\
 \dim K^{12}&\le3,\\
 \dim\frac{K^{12}}{K^{12}\cap q_+ B^{11}_{25}}&\le2,\\
 \dim\frac{K^{12}\cap\ker q_+}{K^{12}\cap q_+ B^{11}_{25}}&\le1 .
 \end{aligned}                                                    \tag{1}
$$
Thus an arbitrary seed requires at most two additional independent columns beyond the three types in the [simple test](README.md). One can always choose a $q_+$-closed seed of $R'_4$ and then at most one additional column is needed. A closed supported lift, when known, requires none. These are bounds on the extra kernel directions. They leave the large incoming matrix of $q_+$ to be evaluated.

In cohomology this gives
$$
 \begin{aligned}
 H^{11}(B)_{25}&\cong H^{11}(S)_{35},\\
 0\ \le\ \dim H^{12}(B)_{25}-\dim H^{12}(S)_{35}&\ \le\ 1 .
 \end{aligned}
$$
The [next calculation](refinement.md) proves that this dimension difference is zero. The comparison does not identify the physical class inside either group.

## The image and the kernel

The [horizontal calculation](horizontal.md#computing-the-projection-and-its-differential) gives a chain map from $B$ to $S$ by the ordered product. By the endpoint calculation any primitive of a product at length twelve belongs to the product image at length eleven, since the induced differential on the quotient is injective there. Thus a primitive can be written $D_1\cdots D_{10}A$ and the equation is exactly $C-q_+ A\in K^{12}$. This proves the equivalence in (1). Also the relative supported lift gives a closed seed whose product is cohomologous to $R'_4$. Their difference is exact in the product image, so changing this closed seed by a $q_+$-boundary gives a closed seed with product **equal** to $R'_4$.

Use the [fixed positive length convention](../endpoint.md#fixed-positive-length), with ordinary degree shifted down by $m+5$. The fixed-length supported top cohomology $H^0(L_m)$ is $B^m_{25}$. In degree zero the support row has five translations and simple poles only. Its incoming differential at fixed positive length consists of the derivative and single-action columns. The regular fixed-length complex $P_m$ has no negative cohomology, and its degree-zero cohomology is $S^m_{35}$. Therefore for the fixed-length punctured complex $U_m$ the connecting map identifies
$$
 H^{-1}(U_m)\cong K^m .
$$

Here is the full comparison with the differential in this identification. Use the cone of the basic evaluation $e$ from [the horizontal construction](horizontal.md), with elements $(p,z)$ of degree $d$ in the polynomial term and degree $d+1$ in the auxiliary term, and differential $(Qp+e z,-L z)$. Filter by positive length. In the horizontal formulas the curvature term and the $Q f$ terms increase this length by one. At fixed length, $f$ is a spectator for differentiation and the auxiliary differential adds just $L_+$. Thus before taking invariants the cone there computes the ordinary coordinate puncture by the augmented Čech comparison. Equivalently this is the fixed-length support sequence of the endpoint argument. The identification is natural under linear changes on cohomology, by the equivariant residue map and the canonical restriction on the puncture. The basic cone at fixed length computes its invariant part by exactness for the rational coefficient spaces. The length-increasing differential on $H^{-1}(U_m)$ maps to $q_+$ on $K^m$ under the connecting map, up to the cone sign. Indeed in the auxiliary component it is $-L$, and the simple projection of $-L$ through $t$ is $q_+$ modulo the two fixed-length columns. Both the shift and the sign here use the cone convention above.

## The small sheaf calculation

Use the [orbit degrees](../endpoint.md#computing-the-missing-dimensions) at $b=0$. Write $n,r$ for the number and weight of positive planar slots, $u,c$ for the shear and traceless normal counts and $a'$ for sheaf degree. The only nonzero terms are as follows, **before** possible sheaf differentials.

| $m$ | $(n,r,u,c,a')$ | dimension |
|---:|---|---:|
| 10 | $(3,12,0,7,0)$ | 1 |
| 11 | $(4,12,0,7,0)$ | 2 |
| 12 | $(5,12,0,7,0)$ | 2 |
| 12 | $(3,9,5,4,4)$ | 1 |
| 13 | $(6,12,0,7,0)$ | 4 |
| 13 | $(3,9,6,4,3)$ | 1 |
| 13 | $(4,9,5,4,4)$ | 6 |

In particular $\dim K^{12}\le3$. The $a'=0$ entries survive. Incoming higher sheaf differentials would require negative sheaf degree and the outgoing ones require positive sheaf degree at shifted degree zero, which the endpoint calculation excludes. Evaluation on the normal traceless block and planar fields at $f=dp\wedge dq$ therefore maps **onto** the indicated degree-zero entries. This uses the edge map onto the surviving invariant sections. In these entries the sole degree-seven normal invariant is
$$
 (\operatorname{tr}M^2)^2\operatorname{tr}M^3
$$
for the traceless normal matrix $M$.

For completeness the section evaluation respects the length-increasing differential even on this negative shifted degree. Work in the first coordinate $f_1=f_{12}$ and restrict jets as in the [signed planar evaluation](../STRONG.md#signed-elimination-of-the-last-row). Set $f_1=1$, the other constant forms zero, allow only planar Hamiltonian vectors including planar translations, and keep a linear closed normal two-form with only normal indices. Use no higher form jets. In the horizontal auxiliary terms keep only $\xi_1,\eta_1$. This restriction preserves the differential. The surviving planar vectors preserve both forms. The mixed wedge of the two forms gives a discarded linear field and the normal self-wedge is zero. The curvature belongs to $\mathfrak{sl}_2\oplus\mathfrak{sl}_3$ for this splitting and kills the chosen dual coordinate direction. Thus the auxiliary differential on the restriction is just the planar differential plus $\eta_1(\partial_{\xi_1}+1)$.

After restriction define $I$ to kill terms with no $\eta_1$ and send $\eta_1\xi_1^l$ to $(-1)^l l!$, keeping the exterior factor first. Then
$$
 I L + Q_{\rm planar} I=e ,\qquad
 (p,z)\longmapsto p|+I(z|)
$$
gives a filtered chain map from the cone to the planar complex. Indeed $I$ applied to $\eta_1(\partial_{\xi_1}+1)\xi_1^l$ gives $1$ for $l=0$ and $l(-1)^{l-1}(l-1)!+(-1)^l l!=0$ for $l>0$. At fixed length this is the one-chart restriction in the augmented map and hence computes precisely the section evaluation. On the next differential the normal block is a spectator and the map sees the planar bracket.

The planar balanced complex at weight twelve has dimensions $(1,2,2,4,3)$ and outgoing ranks $(1,1,1,3,0)$ in lengths three through seven by [planar exactness](../endpoint.md#the-induced-differential-on-the-quotient). Consequently the three maps from $K^{10}$ through $K^{13}$ have rank at least one each. These bounds use surjectivity onto the degree-zero entries in the source and the filtered evaluation in the target. Thus at most $3-1=2$ kernel directions remain modulo incoming boundaries, and at most $3-1-1=1$ if the seed is closed. No survival or vanishing of the sheaf degree four entry at length twelve is needed.

## The possible overcount

The first two arrows through $K^{11}$ each have rank one, since their composition is zero and the middle space has dimension two. Hence $H^{11}(K)=0$. The tenfold map to $S$ has image the product subcomplex, whose inclusion induces an isomorphism in degrees eleven and twelve by the [endpoint quotient](../endpoint.md#the-induced-differential-on-the-quotient). Consequently $H^{11}(B)\to H^{11}(S)$ is injective and the kernel in degree twelve is the image of $H^{12}(K)$. By (1) this image has dimension at most one. Both maps are split surjections by the [horizontal calculation](horizontal.md), using the basic support isomorphism at weight twenty-five in ordinary degrees sixteen and seventeen and the relative translation comparison in these degrees.

At the cochain level $K^{11}$ has dimension two and $K^{12}$ has dimension two or three. In fact the degree-zero sheaf entries force both lower bounds. Hence
$$
 \dim B^{11}_{25}=1\,071\,421+2=1\,071\,423,\qquad
 4\,175\,048\le\dim B^{12}_{25}\le4\,175\,049 .
$$
The term $(3,9,5,4,4)$ is the only one that could increase the cochain dimension. Its possible cohomological contribution is [removed by the curvature insertion](refinement.md).

Run from this directory with the existing endpoint and stabilizer calculations.

```sh
python3 -IB kernel.py | cmp - kernel.log
```

[Branching replay](kernel.py) · [Output](kernel.log)
