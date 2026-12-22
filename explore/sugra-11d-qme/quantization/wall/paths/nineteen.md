# Lowest possible point gauge class in the trace kernel

Use the linear strand, transposed endpoint conventions and projective freeness of the [path calculation](README.md). Denote the five first-jet directions by $E$ and the algebra of total translations by $\operatorname{Sym} E$. For the orthogonal trace kernel in dimension sixteen, at a point on positive gauge jets,
$$
 H^q(K,d_g)=0\quad(q<19),\qquad
 H^{19}(K,d_g)\cong
 \operatorname{Sym} E\otimes(\det E)^3\otimes
             \operatorname{Sym}^2(\Lambda^2E).
$$
The generator is in derivative weight nineteen. In particular for determinant exponent nine the integrated degree-twenty-three problem has no four-vector piece on the gauge-first page, and all higher vector counts are absent too.

## The excess-two symbols

Take $t$ extra boxes in the two rows of the linear strand, so the transposed endpoint type is $(17+a,17+b,2^b,1^{a-b})$ with $a+b=t$. Use the two even head and two odd tail labels. Half the excess of head over tail endpoint count is seventeen. Each all-head path contributes one, each all-tail path contributes minus one. There are only fifteen odd all-head singleton variables. Every other all-head path costs at least one extra letter, so excess at least two is required. At excess two both extra letters must be on different all-head doubles. No closed trace, all-tail path or longer path can occur.

Write $X_{\alpha\beta,i}=X_{\beta\alpha,i}$ for the odd all-head singletons, $\alpha,\beta=1,2$ labelling the head and $i=1,\ldots,5$ a first-jet direction. Write $B_{\alpha r,i}$ for the commuting mixed singletons with tail label $r=1,2$. The even all-head double has coefficient $D_{ij}=-D_{ji}$ in the ordered pair of distinct head labels. In this calculation $D$ labels this path variable. Let $\Xi$ be the ordered exterior product of the fifteen $X$'s. Every source is represented by
$$
                  \Xi f(D,B)
$$
where $f$ has degree two in $D$ and degree $t$ in $B$. All mixed raising operators already kill this expression by saturation of the fifteen variables. Under the diagonal two-dimensional action the fifteen singleton product contributes determinant power fifteen and the two doubles contribute power two. Hence $f$ is invariant under simultaneous conjugation of the five matrices $B_i$.

## The projected cap

Project the outgoing differential to the sector with three all-head doubles or two all-head doubles and one mixed double, together with the singleton variables. We allow also a tail singleton from the highest-weight projection. Take just the merger of two singleton paths. At fixed $t$, the nonzero edge scalings of the true differential may be absorbed as in the [path calculation](README.md). Thus it suffices to bound the kernel of this particular projected test.

Let $g$ be the cap with the mixed removed pair contracted by the identity. For the projection to mixed-highest vectors use $R_{\alpha r}$ for replacement of tail $r$ by head $\alpha$ and $L_{r\alpha}$ for the reverse. The coefficients $R_{\alpha r}g$ arise from the cap removing two tails. Such a cap can only use two $B$'s and gives a third $D$. Consequently in the projection formula the correction coefficients have the form $\Xi W_{\alpha r}(D,B)$, symmetric in $\alpha,r$ under the identification of head and tail labels. Indeed the inverse used in the formula involves only linear tail operations. If the outgoing projection is zero then
$$
                     g=\sum_{\substack{\alpha,r\in\{1,2\}\\\mathrm{endpoint\ labels}}} L_{r\alpha}(\Xi W_{\alpha r}).
$$

Compare the coefficients of the left exterior derivatives of $\Xi$ with respect to $X_{\alpha\beta,i}$. On the right these are
$$
                  (W B_i^{\mathsf T}+B_i W)_{\alpha\beta}.
$$
On the left the two inputs must be $X_{\alpha\beta,i}$ and a mixed singleton. In the singleton merger of the [cap test](determinant.py), the removed pair contains one of the two head labels of $X$ and the tail of $B$. For the alternating two-dimensional tensor $\epsilon$ with $\epsilon_{12}=1$, the resulting coefficient is, up to the common nonzero scalar,
$$
 \sum_{\substack{u\in\{1,2\}\\\mathrm{head\ labels}}} D_{ij}
 \left(
   \epsilon_{\beta u}\frac{\partial f}{\partial B_{u\alpha,j}}
  +\epsilon_{\alpha u}\frac{\partial f}{\partial B_{u\beta,j}}
 \right).
$$
The spatial derivative label $j$ contracts with the second slot of $D$ over the five jet directions. The two terms include the multiplicity when $\alpha=\beta$.

Let $P^i$ denote the signed Pfaffian obtained by deleting row and column $i$ from the skew matrix of commuting variables $D$. Then $P^{\mathsf T}D=0$. Multiply the coefficient identity by $P^i$ and sum over directions. The left side vanishes. The right side becomes $W M^{\mathsf T}+M W$ for $M=P^i B_i$. This map on symmetric two-by-two matrices is invertible over the fraction field. Indeed at scalar $B_i=s_i I$ it multiplies by $2P^i s_i$, a nonzero polynomial. Thus $W=0$.

## Translation generators

The zero coefficient on the left implies that for each independent traceless coordinate $U^l_i$ of $B_i$, where $l,m$ run through a basis of the traceless algebra, the vector of derivatives $\partial f/\partial U^l_i$ lies in the kernel of $D$. Indeed the symmetric part of $\epsilon G$ vanishes precisely when the two-by-two matrix $G$ is scalar. Over the fraction field the kernel of the generic skew five-by-five matrix is the line spanned by $P$. Its five quadratic components have greatest common divisor one, since a common divisor must be independent of all variables in each deleted row, hence constant. Thus
$$
                 \frac{\partial f}{\partial U^l_i}=P^i c_l(B)
$$
with polynomial $c_l$, independent of $D$ by degree. Commuting derivatives at distinct directions $i,j$ gives
$$
 P^i\frac{\partial c_l}{\partial U^m_j}
 =P^j\frac{\partial c_m}{\partial U^l_i}.
$$
The two Pfaffians are linearly independent. Therefore every $c_l$ depends on the traces only. By conjugation invariance they would give an invariant linear functional on traceless two-by-two matrices, hence all vanish. Thus only the five traces $\operatorname{tr}B_i$ enter $f$.

This bounds the surviving module at derivative weight $19+t$ by $(\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E)\otimes\operatorname{Sym}^t E$. At $t=0$ the generator fills that bound. There is no outgoing resolution differential at its terminal column, and no incoming class in smaller effective gauge degree. The determinant power three is the top exterior product of three copies of $E$. Graded freeness over translations now fills the bound at every weight, proving the assertion.

After integration, eliminate the translations of this free gauge module in favor of the vector momenta. For four vector slots use their closed four-form presentation. Before adding the symmetric derivative blocks, the width is at most $5+4=9$. The determinant power is $9+4=13$, requiring thirteen columns of height five. The four horizontal strips can add height at most four to an initially empty column, so this is impossible. The same argument works at determinant exponent greater than five and vector degrees at most four.
