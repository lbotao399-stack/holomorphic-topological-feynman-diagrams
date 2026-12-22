# A closed four-form and a marked exterior power

Let $X$ be the odd divergence-free vector field with positive Taylor orders and let $D$ be one arbitrary closed two-form, counted with weight two before taking derivatives. Use [transport](../isotropy.md) and the fixed volume on five coordinates. In vector degree $h$ take $40+h$ covariant indices, counting Taylor derivatives and the lower form indices, and contracting the $h$ upper vector slots. Use a special-linear invariant projection. Work over characteristic zero.

The following two groups vanish.

* At a point with fields fixing the origin, take $s$ copies of $D$, $s\ge1$, and $p<8$ additional exterior tensors, each evaluated at the point, with no derivatives on these tensors. Each transforms by the ordinary Jacobian on its covariant slots. Then $H^h(d_X)=0$ for $0\le h\le2$.
* In the integrated complex take seven copies of $D$ and one closed four-form, with arbitrary derivatives on all of them. Then again $H^h(d_X)=0$ for $0\le h\le2$.

Exterior tensors can have different ranks and can be projected to any permutation summand, including exterior products of several factors. Scalar coefficients with no additional tensor are included. In particular the point assertion applies to the following coefficients, with $E$ the space of first-derivative symbols.
$$
 \begin{array}{c|c|c}
 s&\text{additional factors}&h\\ \hline
 7&\Lambda^3E&1\\
 3&\Lambda^5E\otimes\Lambda^2(\Lambda^3E)&2
 \end{array}
$$

## Point assertion

The complement of the rank-four locus of $D(0)$ has codimension three. The polynomial terms on jets are free over the constant skew coordinates before finite-dimensional invariant projection. Local cohomology with support on the complement vanishes below degree three. The vector degree is nonnegative, so restriction on cohomology through degree two is injective, using the total Čech complex on the open. Invariant projections can be taken on the resulting polynomial calculation by complete reducibility in fixed weights.

Use the [volume-preserving moving frame](../isotropy.md#the-stabilizer-of-a-constant-form) for fields fixing the point. The exterior tensor at the origin is transferred by the covector action of the inverse frame, with a copy for each covariant slot. The chain rule gives the Jacobian action on the stabilizer and the base differential on the frame. These terms increase the ghost count and leave unchanged the comparison by contracting the positive form jets against complementary vector jets. The two gradings used below bound the positive jet orders just as in that comparison.

Give a vector of Taylor order $j$ weight $2j-2$, a two-form of Taylor order $j$ weight $2j-1$, and every additional exterior index weight two. The total principal weight $P$ and two-form count $s$ satisfy
$$
                         P=80-5s,\qquad P+5s=80 .
$$
For the combined weight on the right the horizontal stabilizer ghosts have weight zero and the vertical ones have weight $-10$. In fact the frame changes on the right by $\operatorname{diag}(a^{-2}I_4,a^8)$ for a scaling parameter $a$, while the starting weight of a covariant index is two. Hence every horizontal exterior index in the new coordinates has weight zero and a vertical one has weight ten. Each exterior tensor contains at most one vertical index. For $v$ vertical ghosts and $b$ vertical exterior indices the base de Rham weight is
$$
                         80+10v-10b\ \ge\ 80-10p>0 .
$$
The stabilizer differential preserves $b-v$ by equivariance for this scaling. In particular an action of a vertical shear can change the two counts together. Contract the base de Rham factor by its scaling vector field and divide by this weight. This commutes with the other scaling and anticommutes with the stabilizer differential with the tensor product signs. It gives a contraction on every chart and intersection, descending from the square-root chart by averaging. The bounded Čech comparison proves vanishing on the open and hence the point assertion on polynomial jets.

## Integrated assertion

Let $S_j$ be the closed $j$-form module, and $P_{\rm mom}$ the one-slot momentum ring. Use successively the [exact sequences](../current.md#integration-and-gradient-shifts)
$$
   0\longrightarrow S_j\longrightarrow P_{\rm mom}\otimes\Lambda^{j-1}E
           \longrightarrow S_{j-1}\longrightarrow0,\qquad j=4,3,2 .
$$
These are transport maps, the spatial exterior derivative being natural. Tensor with the seven other closed two-forms and vector slots. Integration preserves exactness by the translation bound at weight $40+5h$, including positive vector jets.

For the middle term eliminate the potential momentum by parts. Its full undifferentiated polarization now remains as a single exterior factor at a point. The value of the vector transports the whole integrand and drops out by zero divergence. The Jacobian terms are exactly the action of the vector fields fixing the point on the remaining polarization. This gives the first calculation with $s=7,p=1$. The use of the free momentum here is essential. One cannot remove all derivatives from a constrained closed four-form and assume its values are independent of the integration by parts relations.

For $j=4$ the possible kernel on degree $h$ comes from degree $h-1$ for $S_3$, then degree $h-2$ for $S_2$. The same middle-term vanishing applies each time, and the next source has negative degree. This proves the integrated assertion with positive vectors and closed forms on all jets.
