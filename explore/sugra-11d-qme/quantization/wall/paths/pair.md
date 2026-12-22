# A common normalization for the cap and the insertion

Let $V$ be the ordinary label space for the [symmetric determinantal resolution](README.md#the-open-paths), of dimension greater than seventeen. In the first linear strand the [two-colour construction](determinant.md#the-two-colour-spaces) gives a single identification in all degrees. It carries both the projected mixed cap and insertion of the mixed identity to the two odd actions of [Sam, Theorem 3.4](https://arxiv.org/abs/1207.3309). The relative sign is specified below.

## The exterior algebra and its signs

Use the even colours $e_\alpha$ in $U$ and odd colours $f_\alpha$ in $\Pi U^*$, for $\alpha=1,2$. With ordinary basis vectors $v_i$ of $V$, take the super exterior algebra on $V\otimes(U\oplus\Pi U^*)$. In even total degrees use its polynomial realization on the odd variables $x_{i\alpha}$ and even variables $y_{i\alpha}$ for $v_i\otimes e_\alpha$ and $v_i\otimes f_\alpha$, respectively. Take $i,j$ to be basis labels on $V$. The sign taking an ordered exterior word of length $d$ and colour parities $p_j$ to the product of its variables is
$$
                   (-1)^{\sum_{\substack{1\le j\le d\\\text{word positions}}}(d-j)p_j}.
$$
Indeed the change in this exponent under an adjacent interchange adds the two parities, converting the supercommutative interchange into the super exterior sign. The two odd colour replacements each acquire a common minus sign in even degree. This follows by comparing their prefix signs at position $j$, which differ by $(-1)^{j-1}$, with the change $(-1)^{d-j}$ in the displayed sign. Their kernels and images are unchanged.

For a symmetric bilinear form $S$ on $V$ and skew tensor $A\in\Lambda^2V$, write $S_{ij}=S(v_i,v_j)$ and $A^{ij}=-A^{ji}$ for their matrix entries. Use left derivatives. The two operators are
$$
 \Delta_S=\sum_{\substack{\alpha=1,2\\\text{colour basis}}} S_{ij}\,
         \partial_{x_{i\alpha}}\partial_{y_{j\alpha}},\qquad
 h_A=\sum_{\substack{\alpha=1,2\\\text{colour basis}}} A^{ij}x_{i\alpha}y_{j\alpha},
                                                               \tag{1}
$$
where $h_A$ acts by multiplication and the derivatives in $x_{i\alpha},y_{j\alpha}$ have upper label indices. The repeated label indices contract with the skew tensor or the symmetric bilinear form. The two colour labels use the dual bases. For the cap, move a chosen pair to the front. The displayed word sign gives $+$ on $(e_\alpha,f_\alpha)$ and $-$ on $(f_\alpha,e_\alpha)$, exactly the two mixed entries of the odd pairing. All other colour pairs give zero. For $A=v_i\wedge v_j$ the insertion is multiplication by
$$
           \sum_{\substack{\alpha=1,2\\\text{colour basis}}}
              (x_{i\alpha}y_{j\alpha}-x_{j\alpha}y_{i\alpha}).
$$
In the exterior word these are the two terms with colours $(e_\alpha,f_\alpha)$ and $(f_\alpha,e_\alpha)$ and **plus** between them, with $i,j$ fixed in that order. Thus the colour pair is symmetric and the free label pair alternating. This fixes both normalizations without dividing the cap by an additional factor of two.

Both operators preserve the diagonal colour character. Each anticommutes with the symmetric lowerings and the skew raising $R$ of the [endpoint quotient](endpoint.md#taking-a-quotient-before-the-joining-map). Indeed for a symmetric matrix $Z$ the lowering replaces $x$ by $Zy$, and for a skew matrix $\Omega$ the raising replaces $y$ by $\Omega x$, up to the common sign above. On $h_A$ the resulting tensors are $A\otimes Z$ against two commuting variables and $A\otimes\Omega$ against two anticommuting variables. Both vanish. On $\Delta_S$ they are $S\otimes Z$ against two odd derivatives and $S\otimes\Omega$ against two even derivatives. These also vanish. Consequently both act on $C_{17}$ and on the kernel of the induced skew raising there. This kernel is precisely the copy of $H_{17}$ by the endpoint exact sequence. In the mixed-highest realization their actions are the corresponding operations followed by highest projection.

Let $\rho$ denote the ordinary action of $\mathfrak{gl}(V)$ on all the variables. The two families separately anticommute, and
$$
            \{\Delta_S,h_A\}=-\rho(AS).                          \tag{2}
$$
Indeed for a single pair of derivatives and a single multiplier the three surviving terms are the double contraction, minus the $x$ replacement, and plus the $y$ replacement. The double contraction is zero by symmetry of $S$ and skewness of $A$. The two replacement coefficients are $-A^{kj}S_{ij}$ for $x_{k\alpha}\partial_{x_{i\alpha}}$ and $A^{ik}S_{ij}$ for $y_{k\alpha}\partial_{y_{j\alpha}}$, giving (2).

In Sam's notation take $E=V^*$. The upper odd block is $S:V\to V^*$ and the lower odd block is $-A:V^*\to V$ in the matrix convention of (1). Their superbracket acts on $V$ by $-AS$, so $\Delta_S$ and $h_A$ have exactly the relations needed. Equivalently the lower block $A$ acts by $-h_A$. Here the bracket of two odd actions is the **sum** of their two products, as in §1.1 and the proof of Theorem 3.4 on pages 12–13 of the cited preprint.

## Lifting through the ideal resolution

Write $H_t$ in this section for the piece of $H_{17}$ of total degree $34+2t$. Its odd-colour count is $t$, hence its polynomial parity is $t$ modulo two. By exterior Cauchy, the label shape and colour shape are transposes of each other. The highest colour character calculation gives colour shape $(17+\alpha_1,17+\alpha_2,\alpha^\top)$ with $|\alpha|=t$ and at most two rows in $\alpha$. Thus as ordinary label representations,
$$
 H_t=\bigoplus_{\substack{|\alpha|=t\\ \ell(\alpha)\le2}}
 S_{(2+\alpha_1,2+\alpha_2,2^{15},\alpha^\top)}V
       \simeq \operatorname{JPW}^{15,2}_t .
$$
The equality of the shape after transposition follows by counting the first two columns and then the remaining columns. Diagrams too tall for $V$ are zero.

Put $B=\operatorname{Sym}(\operatorname{Sym}^2 V)$. Varying $S$ gives a polynomial linear differential $\Delta$ on $H_t\otimes B(-17-t)$ since the caps anticommute. Let $J_t$ be the free generators of the first strand in the actual minimal resolution of the ideal of seventeen-rowed minors, and write $\Phi$ for its differential there. The generator shifts at homological degree $t$ in the full resolution are
$$
                    t+8s+1,\qquad s=2,4,\ldots .
$$
This follows by subtracting $\binom s2-1+|\alpha|$ from $s(s+15)/2+|\alpha|$. In particular only $J_t$ has shift $17+t$, and its differential lands entirely in the preceding first strand.

Identify $H_0=J_0$ and lift this identity to a chain map $f_t:H_t\to J_t$. At $t=1$ the composed cap and ideal augmentation vanish. Indeed $H_1=S_{(3,2^{16},1)}V$ has odd rows while $B_{18}$ has only even rows by the symmetric-matrix decomposition. At each subsequent step $f_{t-1}\Delta$ is a cycle by the preceding chain identities. Exactness of the full resolution supplies a homogeneous lift. Its degree $17+t$ allows only constants on $J_t$. The lift is unique since the next free module has minimum degree at least $18+t$, so there are no nonzero constant-coefficient cycles on $J_t$ for $t>0$. In particular the lift is equivariant. This uses no exactness assumption on the source complex.

Let $\Phi'(-A)$ be Sam's increasing action on $J_t$ with the sign fixed in (2). Inductively form
$$
                    D_t=f_{t+1}h_A-\Phi'(-A)f_t .
$$
Using the chain identities, (2) on both sides and equivariance gives
$$
                    \Phi(S)D_t=-D_{t-1}\Delta_S,\qquad D_{-1}=0 .
$$
Thus $D_t$ takes values in constant-coefficient cycles of $J_{t+1}$ and is zero. The image of $f$ is a nonzero periplectic subrepresentation of the actual first strand. By Sam's irreducibility theorem it is the whole strand. Equality of the ordinary label representations in each degree makes $f$ an isomorphism.

Finally take the multilinear part and the required skew-pair projections. All comparisons are equivariant in the label space. In particular polynomial multiplication on the ring factor and relabelling of free positions use the same comparison in every degree. This gives one normalization for both directions of every edge. The assertion concerns the two actions in the first strand and by itself supplies no comparison for a nonlinear map between different strands.
