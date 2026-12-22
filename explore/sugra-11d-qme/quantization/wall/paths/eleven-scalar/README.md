# The no-cycle scalar at determinant order eleven

Let $G$ be the first complex in the [two-copy resolution](../higher/cycles.md). At effective gauge degree $Q=27$, modulo total translations, the multiplicity of $(\det E)^{11}$ in $H^Q(G)$ is zero. Here $E$ is the five-dimensional space of first jets. We use the [translation comparison](../higher/translation.md) and compute two differentials on the marked paths. At the first differential the dimension count is $295-15-279=1$. The second differential removes the remaining line. The [same calculation with a spectator](hooks.md) treats the current and vector arguments.

## The complex at fixed cost

Take the [endpoint sequences](../endpoint.md) in the translation comparison. The excess of even over odd ends divided by two is denoted by $\ell$ after accounting for the auxiliary variables $z$. The scalar mixed column has been set to zero. As in the [rectangular calculation](../higher/kostant.md), remove the determinant cube of the top product of the fifteen even-even singletons and write $\chi$ for the exterior omissions. The remaining unmarked paths are the traceless columns $U$ and the skew doubletons $D$. Write $H$ for the three-dimensional traceless colour representation with the trace pairing.

Give a marked path of length $k$ and endpoint charge $c=1,0,-1$ cost $k-1-c$, respectively for two even, mixed or two odd ends. This includes the odd-odd singleton $\Theta$, of cost one. For a list of marks of total cost $u$ let $T$ be their total length. If $m$ counts omissions and $d=\deg_D-\deg_z$, then the equations of the translation comparison give
$$
              m=Q+15-2\ell-u,\qquad
              d=Q-\ell-\sum_{\mathrm{marks}}(k-1).
$$
The second equation allows negative $d$. Every cost is positive, so the lists are finite. Keep the least cost first. The differential at fixed cost increases $m$ by one. The joining must therefore use one of the even-even singletons, and a lowering at this cost must replace an end on such a singleton.

For determinant power $N$ put $n=N-3$. Before the mark action the resulting complex is the cochain complex of the abelian rectangular algebra $\operatorname{Hom}(H,E)$ with coefficients in
$$
                 \operatorname{Sym}^{5n-T+m-d}\bigl(\Lambda^2(E\oplus H)\bigr).
                                                               \tag{1}
$$
Indeed the three blocks of the exterior square are $D,U,z$, with $z$ identified with $\Lambda^2H$ by the invariant bracket. Their differential replaces a colour basis vector by the corresponding spatial vector times an omission. This is the [skew block calculation](../higher/kostant.md#two-independent-copies-of-the-last-three-variables) at zero scalar column. The exponent follows by adding $\deg_D+\deg_U+\deg_z$, since $2\deg_D+\deg_U=5n-T+m$. There is no complementary resolution in (1).

Write $d_0$ for this differential. The other part at fixed cost is
$$
                  \partial=\chi^{ji}\wedge X_{ji},
                                                               \tag{2}
$$
where $j$ and $i$ contract the spatial and traceless basis labels against their duals. The operator $X_{ji}$ acts on the marks. It replaces one odd end by an even end and wedges the spatial basis vector $e_j$ to the left of that path's exterior word. A mark $(k,c)$ changes to $(k+1,c+1)$. Thus $k-c$ and the symmetric degree in (1) are preserved. Filter further by the number of odd ends on the marks, taking the greater numbers first. The first differential on $H(d_0)$ is induced by (2).

Here are explicit signs for (2). The symmetry of the pair of endpoints in length $k$ is the graded interchange sign times $(-1)^{k+1}$. For homogeneous endpoints $a,b$ and an odd replacement $R$ zero on even ends, apply
$$
          (a,b)\longmapsto (Ra,b)-(-1)^{|a|}(a,Rb).
$$
This is replacement on the first slot of the symmetrized input followed by the opposite symmetry projection. It follows also by moving the removed end to the front in the [mixed joining](../determinant.md#which-joining-map-is-tested). A common factor for a given pair of consecutive path types is absorbed by rescaling the types along each chain of fixed $k-c$. The two endpoint replacements anticommute, as do the two left exterior multiplications. Thus the $X_{ji}$ commute. Each acts by the even Leibniz rule on the marks ordered with parity $k$ plus the number of odd endpoints, taken modulo two.

Use the traceless basis $E_{12},\operatorname{diag}(1,-1),E_{21}$ of two-by-two matrices and the trace-dual basis for the replacements. Twice the corresponding symmetric maps from odd ends to even ends, in order, are
$$
 \begin{pmatrix}0&0\\0&-2\end{pmatrix},
 \qquad\begin{pmatrix}0&-1\\-1&0\end{pmatrix},
 \qquad\begin{pmatrix}2&0\\0&0\end{pmatrix}.
$$
They come from right multiplication by minus the alternating matrix with upper right entry one. This common doubling does not affect ranks.

## The rectangular cohomology

Use row labels starting at zero. A summand of (1) has eight rows $\lambda$ in equal consecutive pairs. The sum of the four paired lengths is the exponent in (1). Let $I=(i_0,\ldots,i_4)$ be the increasing list of positions of the spatial rows, and $J=(j_0,j_1,j_2)$ its ordered complement. By the [nilradical formula](../higher/kostant.md#the-finite-test), the cohomology in exterior degree $m$ is the sum of
$$
 \begin{gathered}
           S_\alpha E\otimes S_\gamma H,\qquad
           m=\sum_{\substack{r=0,\ldots,4\\\text{spatial rows}}}(i_r-r),\\
           \alpha_r=\lambda_{i_r}+r-i_r,\qquad
           \gamma_t=\lambda_{j_t}+5+t-j_t .
 \end{gathered}                                                   \tag{3}
$$
Only the mark type $\mu=(n-\alpha_4,\ldots,n-\alpha_0)$ couples to the determinant. For each $\mu$ obtained from the exterior words by Pieri, (3) fixes at least three of the paired lengths. The sum fixes the fourth. Impose the actual permutation symmetries on the marks and invariance under the diagonal $\mathrm{SL}_2$.

An explicit highest representative for (3) is $v_I\omega_I$. Here $v_I$ is the extremal vector in $S_\lambda(E\oplus H)$ obtained by placing spatial and colour basis vectors in the indicated order. Take the same extremal vector whenever permuting positions of equal $\lambda$ leaves its weight fixed. The exterior factor $\omega_I$ consists of the $\chi^{rt}$ with $0\le t<i_r-r$, ordered first by $r$ and then by $t$. Indeed a rectangular root acting on $v_I$ gives zero unless its colour position precedes the spatial one, in which case its exterior factor is already present. The adjoint differential also vanishes because on every occupied pair the reverse root kills $v_I$. Here take invariant unitary metrics on the finite representations. The two ordinary raising algebras kill the extremal vector and their actions on the wedge give repeated factors. This proves the representative assertion by (3).

## The first differential

A multiplication by a single omission can couple two terms of (3) only if one spatial row loses one box and one colour row gains one box. The shifted entries $\lambda_i-i$ strictly decrease. It follows that $i_r$ moves to $i_r+1$ across a colour position and that the two adjacent $\lambda$ entries agree. Put $t=i_r-r$. The added exterior factor is $\chi^{rt}$. The two extremal vectors agree, so on the highest component the coefficient is precisely the sign of sorting that wedge,
$$
                         (-1)^{\sum_{\substack{s=0,\ldots,r\\\text{spatial rows}}}(i_s-s)} .
$$
This determines the entire map by Pieri multiplicity one in each group, using maps normalized to coefficient one on those components.

**Spatial factor.** On the mark side a box is added in row $k=4-r$ of $\mu$. The highest component of the inclusion into $S_\mu E\otimes E$ has components $u_j$ for $j=0,\ldots,k$, with $u_k=u$ the given highest mark vector. This normalization is dual to the preceding one after reversing the spatial basis, which carries highest to lowest. If $E_{ij}$ replaces label $j$ by $i$, the other components are
$$
              u_j=-\frac{\sum_{\substack{i=j+1,\ldots,k\\\text{spatial rows}}} E_{ij}u_i}
                            {\mu_j-\mu_k+k-j-1},\qquad j<k .
$$
For example, use the cross term $\sum_{\substack{0\le i,j<5\\\text{matrix units}}}E_{ij}\otimes E_{ji}$ of the quadratic Casimir, of eigenvalue $\mu_k-k$ on this summand. In component $j$ the terms with $i<j$ contribute $-j u_j$ by the highest equations, and $E_{jj}u_j=(\mu_j-1)u_j$. This gives the formula and the denominator is positive for an addable box.

**Colour factor.** Put $A=\gamma_0-\gamma_1$ and $B=\gamma_1-\gamma_2$. Realize $S_\gamma H$ by polynomials in $x\in H,y\in H^\vee$ of bidegree $(A,B)$ modulo the canonical evaluation, with determinant twist $\gamma_1$. The variables here are basis generators. The highest monomial is $x_0^A y_2^B$. The projections adding one box in colour row $t$, evaluated at basis generator $x_i$, are
$$
 \begin{array}{c|l}
  t & \text{operator}\\\hline
 0 & x_i\\
 1 & A^{-1}\sum_{\substack{0\le j,l<3\\\text{colour labels}}}\epsilon_{jil} y_l\partial_{x_j}\\
 2 & B^{-1}\bigl(\partial_{y_i}
       -x_i\sum_{\substack{0\le j<3\\\text{colour labels}}}\partial_{x_j}\partial_{y_j}/(A+B+1)\bigr).
 \end{array}
$$
The alternating tensor has $\epsilon_{012}=1$ and the sums run over the three colour labels. These operators preserve the trace ideal, the last by commuting the mixed Laplacian past the evaluation polynomial in bidegree $(A-1,B-1)$. For $i=t$ each gives the target highest monomial with coefficient one. Applying this colour map and $X_{ji}$ to the components $u_j$, summing in the two basis labels and including the wedge sign gives the required differential.

## The remaining line

The [calculation](check.py) gives
$$
 \begin{array}{cc|rrr|r}
 Q&N&\text{incoming rank}&\text{dimension}&\text{outgoing rank}&
             \text{remaining}\\\hline
 25&10&0&15&15&0\\
 27&11&15&295&279&1
 \end{array}
$$
The line at $Q=27$ has $\ell=17$, two copies of $\Theta$ and one mixed doubleton. Its data are
$$
 \begin{aligned}
 \lambda&=(9,9,8,8,8,8,7,7),& I&=(1,2,3,4,5),\\
 \alpha&=(8,7,7,7,7),& \gamma&=(14,7,7),\qquad m=5 .
 \end{aligned}
$$
For this $\lambda$ and the three costs one there is no incoming term at $Q=26$ and this is the unique invariant at $Q=27$. There is no first differential from this shuffle, since the only adjacent move is across unequal rows. At $Q=28$ the two possible mark distributions have either three mixed doubletons or $\Theta$, a mixed doubleton and an even-even triple. Both require $I'=(1,2,3,4,6)$, with $\alpha'=(8,7,7,7,5)$ and $\gamma'=(14,9,7)$.

To compute the second differential first let the commuting mark actions in (2) be independent polynomial variables. Take harmonic projection for $d_0$ and lift a $d_0$ boundary by its primitive orthogonal to the kernel. These maps commute with the two ordinary groups by unitary equivariance. The first action on the source summand has zero harmonic projection, as just shown by the unequal rows. Lift it and apply (2) again. This is the quadratic map defining the second differential up to a common sign.

Its projection to $I'$ is nonzero already in the coefficient of the square of the variable at $(4,1)$. Indeed $\omega_I$ consists of all five $\chi^{r0}$. Up to nonzero scalars,
$$
 d_0(v_{I'}\omega_I)=v_I\chi^{41}\wedge\omega_I,\qquad
 d_0^\dagger(v_I\chi^{41}\wedge\omega_I)=v_{I'}\omega_I .
$$
The first equation has only one unoccupied inverted pair, and the second only one nonvanishing reverse action. Its root string has length one since the exchanged rows have lengths eight and seven. Thus this is the specified primitive. A second multiplication by $\chi^{41}$ gives the harmonic vector $v_{I'}\omega_{I'}$ up to sign.

Only the symmetric square in both sets of labels can couple these two representations, since two boxes change in the same row of each. Pieri gives multiplicity one. Hence up to a nonzero common scalar the desired map is precisely the consecutive one-box maps twice in spatial mark row zero and colour row one. The argument determines this quadratic operator before substituting the actual commuting mark actions, so no intermediate shuffle at the missing one-box weight is assumed. The [two-prime calculation](replay.log) gives 736 nonzero coefficients for the resulting image. It reconstructs that image in the two target spaces and checks that it is closed for the first differential. There is no incoming first differential to these spaces. The remaining line is therefore removed.

## Rank verification

The enumeration includes all 1,920 mark distributions at degree twenty-seven, including 125 with negative $d$. It gives 88 nonempty profiles, of total dimensions $280,13,2$ at $\ell=17,18,19$ respectively. A profile specifies the marks, the paired partition and the shuffle. The code computes multiplicities by Weyl alternation of the spatial weights of the graded mark monomials and differences of adjacent colour weights. It then constructs highest vectors by linear equations on the same monomials, imposing the four spatial raisings and the colour raising on weight zero.

At each prime the computed dimensions agree with the characteristic-zero counts. This ensures that the modular kernel bases used in the next operation lift over the local ring at the prime, by solving on the same invertible pivot minor. Each incoming image is reconstructed in the middle basis. Outgoing rows with the same shuffle are added in fixed groups to reduce storage, which only gives a lower bound on rank. The composition after this projection is checked to be zero. Since the first differential squares to zero before any row grouping, the bounds and the isolated line give equality. For the double move all coefficients are retained. All Pieri denominators are invertible at the two primes.

Run the [replay script](replay.sh) with Python 3.10 or later and compare its output with the [record](replay.log). The vanishing applies to every fixed cost, hence to the full finite filtration and the successive endpoint sequences in the no-cycle scalar test.
