# Seven inputs with both insertion conditions

The [translation-relative comparison](translation.md) holds also for $n=7$ and every integer $D\ge3$. In fact all three inclusions
$$
 B'\subset B,\qquad A'\subset A,\qquad B'\subset A'
$$
induce isomorphisms in degree seven and weight $5D$. Their common cohomology in this bidegree is $H^{12}(E)_{5D-10}$. For $D=3,4,5$ this is zero by the [absolute calculations](seven.md). In particular two solutions for the same second-order source of weight fifteen, both annihilated by the ten constant two-form actions and both vanishing upon insertion of constant vectors, differ by a boundary satisfying the same two conditions on its six-input primitive. The conclusion concerns integrated symbols, without requiring zero insertion on a linear vector field.

## Ordinary classes and the puncture

Use the conventions and proof of [the comparison](translation.md). For the moment take the smaller representative model with at least one derivative on every vector. Its balanced tensor injects into the ordinary one down to length six. Indeed the specialized slot resolution there has length at most $24<25$, so is exact off the origin in positive homological degree and hence exact there too by the [depth argument](../tate.md#3-weight-and-depth-tools). This gives positive depth of its quotient module at the origin and excludes a kernel supported there. The same resolution proves the translation Koszul assertion down to that length. This suffices for the inclusion of the joint translation kernel, multiplied by all five translations, to compute the full chain homology in degree seven in both calculations of [Section 1](translation.md#1-five-translations-on-chains).

In particular $H^7(A')_{5D}$ is the full ordinary length-twelve summand, and injects into $H^7(A)_{5D}$ as that summand. The [small absolute groups](seven.md#surjectivity-and-the-small-absolute-groups) show it is all of the latter. For the calculation with $x$, the [punctured-space bound](translation.md#3-the-punctured-auxiliary-space) applies also at $d=7$. Indeed
$$
 d\le 5+\frac32 k-\frac12 j,\qquad k+j\le2
$$
forces $k=2,\ j=0$, hence base degree $a=2$. Contraction of the two normal form slots with the radical cochains is unique, with trivial planar special-linear character. The remaining planar Hamiltonian length and weight are
$$
 l=D+5,\qquad r=2D-4 .
$$
The [degree-seven matrices](seven.md#puncture-in-degree-seven) prove zero planar homology here, including the length exclusion for $D\ge12$. Thus localization computes the auxiliary homology in degree seven by the ordinary length-twelve summand as well. The [finite transgression](translation.md#4-localization-and-the-inclusion) still identifies the composite from $H^7(A')^*$ through $H^7(B')^*$ to that auxiliary homology with the identity on this summand.

## What remains to check

As in [horizontal injection](translation.md#2-horizontal-injection), suppose the image of a Ward cycle bounds in the finite chain calculation. To remove the largest positive auxiliary power $s$ of its primitive we need horizontal exactness at **degree eight**, hence starting arity seven. At $s=0$ the product of all ten actions is onto the joint Ward kernel at arity seven by [uniform translation-relative lifting](../translation_uniform.md). Its transpose is therefore injective. At arity eight we also have the minus-one vanishing, so the full horizontal kernel at $s=0$ comes from dual Ward symbols there. These two assertions suffice once the positive powers have been removed.

The same uniform lifting leaves only two possible positive-power exceptions. Write $m$ for length after discarding all constant vector slots. The leading term $\lambda$ of the primitive satisfies
$$
 (D,s,m)=(3,1,9)\ \text{or}\ (8,6,14),\qquad
 L_x\lambda=0,\qquad \partial\lambda\ \text{is }L_x\text{-exact}.
 \tag{1}
$$
Here $m=8+s$ and both operators are taken on the joint translation kernel in the quotient by constant vectors. The last equation is the next-power equation, since the specified boundary is concentrated at zero. We show that such a $\lambda$ must be horizontally exact.

## Fixed nontranslation length

Before restoring translations, the horizontal complex is the polynomial module in $x$ tensored with a fixed translation kernel at length $m$. Its homology at $d=8$ injects on restriction to the puncture. Indeed origin support uses Čech degree ten with auxiliary exponent $-10-c$, hence total degree $m+c>8$. This step uses the kernel **before** adding the five translations.

On the puncture restore the translations as in [Section 1](translation.md#1-five-translations-on-chains). More precisely, in the full chain complex with differential $\partial+L_x+m_v$, filter by the number $m$ of nontranslation letters. Denote the fixed-$m$ complex by $C(m)$ and the part of the differential decreasing $m$ by $i$ by $\delta_i$, for $i=0,1,2$. At fixed $m$ the differential is
$$
 \delta_0=m_v+L_x^0+T .
$$
The middle operation omits outputs which are translations. The last brackets a translation with another letter and keeps only nontranslation outputs. This squares to zero by the filtration. Taking $T$ first, by filtering by total length minus polynomial degree minus translation count, is exactly the bounded exterior Koszul comparison. Thus the inclusion with five translations identifies horizontal homology with that of $C(m)$ and remains valid after localization. On its translation-saturated kernel representatives $\delta_1$ is the induced ordinary bracket up to the common degree sign, by the trace calculation of Section 1. It follows from (1) that the image class on the puncture is killed by the map to the homology of $C(m-1)$ induced by $\delta_1$.

### Local homology and the top translation coefficient

Use auxiliary homological degree $h=\ell+w$, where $\ell$ counts all letters and $w$ is their principal weight. At sheaf cohomology degree $a$ the selected total degree is
$$
 d=h-5D+15-a .
$$
Filter $C(m)$ by $\ell+h$, as in [the orbit calculation](translation.md#3-the-punctured-auxiliary-space). The three operators $m_v,L_x^0,T$ preserve, decrease by one, and decrease by two this filtration index respectively. At any $h$ there are only six choices for $\ell=m,\ldots,m+5$.

The first homology localizes to the orbit $Y$ of nonzero decomposable forms and saturates the three normal translations. Write $P$ for the covector plane and $M=W/P$. On taking $L_x^0$ homology the resulting bundles on $Y$ are
$$
 \det M^*\otimes\operatorname{Sym}^k(\Lambda^2 M)
 \otimes\Lambda^b P^*\otimes\Lambda^{m-k}\mathfrak h_+,
 \qquad 0\le b\le2 .                                        \tag{2}
$$
Here $\mathfrak h_+$ consists of planar Hamiltonian fields of order at least one. In the single-letter calculation all five translations have been removed from the nontranslation letters, so the planar translations now occur only in the separate factor $\Lambda^b P^*$. The three discarded normal translations contribute the extra transverse two-form classes, exactly as in the full calculation. The remaining differential on (2) brackets one planar translation with a planar field and keeps positive orders.

For detail, on a chart write $x=x_P+y$ with $y$ transverse, using the adapted frame of the orbit calculation. Lift the representatives in (2) by this frame independently of $y$, and retain the three normal translations. These representatives are killed by $m_v$ and $L_x^0$ even before specialization. Planar Hamiltonians preserve both forms $x_P,y$, the transverse constant forms bracket into translations, and translations have zero bracket with $x$. Their span is stable under $T$ with precisely the differential just described. Consequently it suffices locally to use these representatives after the first two steps. Indeed the inclusion from the corresponding complex over the chart of $Y$, extended independently of $y$, is already an isomorphism on the page (2) and the filtration is bounded in each degree. This is a local vector-space comparison on product coordinate charts. Intrinsically the associated pieces of the homology sheaves are equivariant subquotients of (2).

There is a canonical map $\psi_m$ from the local homology sheaf of $C(m)$ to the $b=2$ part of (2). Restrict a cycle to $Y$, keep only the coefficient of all five translations, and take $L_x^0$ homology there. This is well-defined because $m_v$ specializes to zero and $T$ lowers translation count. Its kernel is filtered by pieces with $b<2$. In fact the term with all translations is the highest filtration term at fixed $h$. The first two steps on it are precisely restriction and single-letter homology. Subsequent differentials lower the count, so none enter there.

In this top bundle the description is independent of any splitting. The full translation line is the volume line. A planar field is read by its action on plane coordinates, and a constant transverse form by its image modulo forms with a plane factor. Changing the splitting therefore acts trivially on these homology factors. In particular the stabilizer radical acts trivially there. Under $\psi$ the map from $\delta_1$ agrees with taking the bracket of the positive planar fields, up to the common sign. To check this, use the local representatives just constructed. The transverse forms bracket to zero with one another and commute with planar fields. They bracket with $x$ only into the already saturated normal translations. A bracket of a planar translation with a linear planar field returns a translation and, with all translations present, contributes only its trace, zero. With fewer translations no operation on these representatives increases their count. Thus the map intertwines on the entire homology sheaf, including representatives below the top term.

### Detection in sheaf degree two

Take special-linear invariants at the selected principal character. For (2) write $l=m-k+b$ and include the $b$ translations in the planar weight $r$. The bounds of the full orbit calculation hold unchanged for each graded piece, also for its equivariant subquotients. In detail radical cochains give $a=k+3j$, $k+j\le2$, and
$$
 r=2D-6+k+j,\qquad l=d+D-k+j,\qquad
 d\le5+\frac32 k-\frac12j\le8 .
$$
Thus for degrees seven and eight only $a=2,k=2,j=0$ can occur. In degree eight we require all planar translations, linear and quadratic fields. Hence the kernel of $\psi_m$ contributes nothing to sheaf cohomology in this degree. Neither can a cokernel contribute in sheaf degree one at the same $h$, which would have total degree nine. The two short exact sequences through the image now show that $\psi_m$ induces an injection in sheaf degree two on this source.

The spectral sequence from local homology sheaves to hyperhomology has only that one possible sheaf degree for a degree-eight class. No differential enters it from total degree nine. Its image under $\delta_1$ in degree seven likewise has no possible incoming differential, since this would require degree eight at a sheaf degree below two. Consequently a nonzero map on the surviving source in sheaf cohomology remains nonzero on hyperhomology. Indeed a representative surviving every page maps to cycles on every page by naturality, and there are no incoming boundaries at the target.

Finally $m=D+6$. The top bundle in (2), after the unique normal contraction in sheaf degree two, has a single candidate source. Its planar word fills through quadratic fields at $D=3$ and through cubic fields at $D=8$. The positive-field bracket takes $p^3,q^3$ to $9p^2q^2$ or $p^4,q^4$ to $16p^3q^3$ respectively, in Hamiltonian notation. Each term has unique omissions. The same calculation holds in sheaf degree two since the radical acts trivially on the top bundle and the normal contraction is unchanged. The image under $\psi_{m-1}\delta_1$ is therefore nonzero for any nonzero class detected by $\psi_m$. This contradicts (1).

Both exceptional leading terms can thus be eliminated. The injection into auxiliary homology and the isomorphism on the composite prove the comparison for the representative model. In lengths seven and eight this model is exactly the constant-vector insertion kernel by the [positive-depth identification](../translation.md#the-translation-condition-and-the-complexes). Even if one defines the six-input primitives by the insertion kernel directly, this can only enlarge the boundaries. The composite into the unrestricted cohomology is already injective for the smaller model, so the boundaries coincide. This proves all the stated inclusions.

## Both exceptional horizontal groups have dimension one

This argument also settles the two [candidates for the translation-relative two-sided complex](../translation_uniform.md). In its notation the starting arity is seven and the two negative positions correspond to $(D,s,m)$ in (1) with index $-1-s$. Precisely,
$$
 \dim H^{-2}(\mathcal T(A'_9))_{\Delta^{-3/2}}^{\mathfrak S_9}
 =\dim H^{-7}(\mathcal T(A'_{14}))_{\Delta^{-4}}^{\mathfrak S_{14}}
 =1,\qquad \Delta=\det W .
$$

To see existence in the fixed-length calculation, the proposed top planar word is killed by the translation part $T$. Differentiating a linear vector gives a discarded translation, and for every higher field the result lies in an already filled lower degree. Its whole product with the two extra normal forms and the top translation line is therefore present in the image bundle of $\psi_m$ by the local lifts above. This subbundle is a direct summand of that image as a stabilizer representation, since the radical acts trivially and the block diagonal group is reductive. The invariant base cohomology of this summand in degree two has dimension one. Indeed the [stabilizer resolution](../tate.md#3-weight-and-depth-tools) has zero radical differential for a trivial radical action, and the two normal form factors have the unique contraction in $\Lambda^2(P^*\otimes M)$ specified above. The kernel of $\psi_m$ contributes no sheaf degree three at the same $h$ since this would require $d=7$ at $a=3$. Thus the class lifts to sheaf cohomology of the source.

There are no incoming differentials from degree nine, and no outgoing ones to degree seven in sheaf degree above two. Finally the origin calculation at fixed $m>8$ rules out supports in degrees seven as well as eight, so restriction is an isomorphism. Dualizing gives the stated dimensions. The ordinary bracket is injective on these lines by the preceding proof. Their presence in the horizontal calculation is consistent with the vanishing result for the full differential.
