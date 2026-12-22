# The first Lie substitution on nine exceptional pairs

Use the actual invariant tensors on a single $E_8$ and the [virtual colour conventions](../README.md). There is a permutation-equivariant projection to $\operatorname{Sym}^9 C_2$ through **nineteen** gauge letters which is the identity on that summand and commutes with every single Lie substitution in this range. Here $C_2$ is the cyclic metric on two free Lie words. This is the first outgoing map for nine currents. The [failure for the full orthogonal module](../README.md#why-this-does-not-give-a-strict-nine-current-projection) therefore does not descend to the smaller exceptional problem.

## The coefficients to be extracted

At eighteen letters the target has one basis vector for each matching into pairs. At nineteen there is one oriented triple and eight pairs, using the triple $B([x,y],z)$ for the prescribed kinetic form $B$. Lower lengths are zero. Fix a reference matching. It suffices to give a functional on eighteen-letter invariants with the following properties.

1. It is invariant under permutations of the nine pairs and the two entries of each.
2. It kills every single bracket substitution and is nonzero on the product of nine metrics paired in the reference order.
3. Distinguish the first pair. The functional is a linear combination of tests putting both entries of this pair on the same root direction and the other sixteen entries in the centralizer of its root $\mathfrak{sl}_2$. Each test there kills every bracket between spectator entries.

In the third condition a test in a smaller commuting subalgebra suffices. Orthogonality kills any metric crossing the distinguished pair. Permutation symmetry then kills all matchings except the reference. Divide by its nonzero value.

To test a triple and eight pairs, use the same combination on the spectators. On the distinguished root algebra use an alternating triple instead of the two Cartan inputs. For fixed spectator entries an invariant two-tensor on that algebra is proportional to $B$, so take the three entries with $B([x,y],z)$ equal to $B(H,H)$ for the original repeated direction $H$, and average with the alternating sign. Substituting an internal bracket now gives exactly the pair test, with the sign of the displayed orientation. A spectator bracket or a mixed bracket gives zero. This constructs the map at nineteen. These substitutions span the target there, so it is the identity on the nine cyclic factors. Each calculation is on ordinary colours before imposing jet signs. Thus the maps commute also with translations and transport, which act only on the kinematic labels.

## The additional determinant test

Take the two commuting $\mathfrak{so}_8$ algebras on the first and last four standard Cartan axes inside $\mathfrak{so}_{16}\subset\mathfrak e_8$. On the first $\mathfrak{so}_8$ there exists a ten-slot invariant test of ordinary label type $(2^5)$ that kills all bracket substitutions and detects the determinant of five metric pairings. Indeed the [lost-shape bound](../README.md#virtual-tests) now has $2(q-9)$ on the right, equal to two, whereas $(2^5)$ has four boxes below row three. The formal commuting determinant is detected on five independent planes. Average the dual test over permutations of the five pairs, their internal swaps and automorphisms of the first $\mathfrak{so}_8$. It still detects the symmetrized determinant. In fact its symmetrization in the abstract matching module is nonzero since its coefficient at the reference matching is one. The invariant form is fixed by all automorphisms.

In the second $\mathfrak{so}_8$ use the four orthogonal root directions
$$
 e_5+e_6,\quad e_5-e_6,\quad e_7+e_8,\quad e_7-e_8 .
$$
Reserve the last for the distinguished pair. Put the others in three separate pairs, and use the ten-slot test for the other five pairs. Project the sixteen spectator slots to type $(2^8)$ and average within and among their eight pairs. Call the resulting functional $V$. It satisfies conditions 2 and 3 except that its normalization is still free. Indeed on
$$
          B(z,z')\det\big(B(x_i,y_j)\big)_{1\le i,j\le8}
$$
the spectator determinant has type $(2^8)$ and its restriction factors into the five-pair determinant and three nonzero diagonal entries. The average leaves this value unchanged by the symmetries just imposed. Among spectator matchings the functional is proportional to the unique pair-invariant vector in this type, with nonzero reference coefficient. The test also detects the full nine-pair determinant with $z,z'$ as the ninth row and column, since its mixed terms vanish. It kills all brackets because the two subalgebras commute, the four roots are strongly orthogonal and the spectator projection only permutes labels.

## Where the new test differs from a Cartan test

Write $\mathfrak h$ for the eight-dimensional Cartan, identified with its dual by the Euclidean metric. A tensor with one distinguished symmetric pair and eight symmetric pairs, invariant under permutations of the latter, is encoded by a polynomial $A(M;N)$, degree eight in a symmetric matrix $M$ and linear in another symmetric matrix $N$. Use the Euclidean pairing to evaluate against covariant colour tensors. Define the ordinary Cartan test
$$
                         A_*(M;N)=\operatorname{tr}(N)\det M.
$$
It has the same spectator type $(2^8)$ as $V$. Up to a nonzero scalar, $V$ and $A_*$ have the same effect **modulo functionals symmetric in all nine pairs** on actual $E_8$ invariants.

To prove this, the three possible combined types by the horizontal two-strip rule are
$$
                  (2^9),\qquad(3,2^7,1),\qquad(4,2^7).
$$
The first is already pair-symmetric. More explicitly, in the dual restricted to products of metrics it has just one line invariant under permutations and swaps of eight spectator pairs and swaps of the distinguished pair. This follows from the unique horizontal-strip predecessor $(2^8)$ with even rows. This line is the one invariant under the full nine-pair group.

For a general invariant first restrict to $\mathfrak{so}_{16}$ and average over reflection in the first four planes. The test $V$ is unchanged by the automorphism average in the first algebra. For $A_*$ it is enough that the test itself is orthogonally invariant. Lift to formal skew traces, taking the given ordinary label type. For both tests the entries of every trace may be symmetrized since all brackets vanish in the tests. Odd traces disappear. A type of height at least eight thus requires either nine metrics or one symmetric fourth trace and seven metrics. Only metrics can occur on $(2^9)$, so the preceding argument applies to all invariant tensors there. Neither family contains $(3,2^7,1)$. For $(4,2^7)$ there is one copy from metrics and one from the fourth trace. The latter follows by removing the horizontal four-strip, which leaves $(2^7)$. We show its coefficient is zero for exceptional invariants.

Take an auxiliary test on the first algebra with the same five-pair determinant and on the second algebra with arbitrary entries in its Cartan. It still kills all brackets and allows the same reflection average. It is invariant under the following simultaneous Weyl transformation, applied also to the three free Cartan directions in the second algebra:
$$
                 (I_4-\tfrac12{\bf 1}{\bf 1}^{\mathsf T})
                   \ \oplus\ (I_4-\tfrac12{\bf 1}{\bf 1}^{\mathsf T}),
                 \qquad {\bf 1}=(1,1,1,1)^{\mathsf T}.
$$
Indeed this is the product of reflections in the two orthogonal half roots with all signs positive, or with the last four negative. It normalizes both $D_4$ algebras. Its action on the first is absorbed by the automorphism average. In particular the test on the second Cartan must be unchanged by its indicated four-dimensional transformation.

For the fourth-trace copy take the highest polynomial
$$
 \sum_{\sigma,\tau\in S_8}
 \operatorname{sgn}(\sigma\tau)
 T_4(z_{\sigma(1)},z_{\tau(1)},z_1,z_1)
 \prod_{i=2}^8 B(z_{\sigma(i)},z_{\tau(i)}),
$$
where $T_4$ is the symmetric fourth vector trace. The two alternating columns of height eight and two additional first letters give the required type. Polarize the appearances in each column. On the five labels $4,\ldots,8$ use the first-algebra test, on the others take orthonormal Cartan vectors $z_1,z_2,z_3$ in the second algebra. Every nonzero term places the whole fourth trace in the second algebra. Up to a common nonzero factor the result is
$$
                    \sum_{i=1}^3 T_4(z_i,z_i,z_1,z_1).
$$
This follows by expanding the cofactors of the spectator Gram determinant, or directly using orthogonality. For the first three coordinate axes the value in units of the diagonal fourth trace is one. On their transformed images all relevant matrix entries have square $1/4$, giving $3/4$. The nine-metric copy is unchanged. Equivariance and multiplicity one therefore exclude the fourth-trace coefficient: if a nonzero copy occurred, projecting and varying the labelled invariant within its type would produce the displayed highest vector plus a metric vector. This proves the assertion.

The remaining $(4,2^7)$ test on metric products is a single line by the same two-strip rule. Both functionals are nonzero on it. The ordinary one detects the product of the distinguished metric and spectator determinant by its nonzero Euclidean norm. The virtual one detects this product, and its $(4,2^7)$ part cannot vanish since it kills crossings involving the distinguished pair while its reference value is nonzero. A pure $(2^9)$ pair-symmetric line has nonzero crossed coefficients: the sum of the three reconnections on any two pairs is zero by the two-column symmetry, and the two crossed coefficients are equal. Thus a suitable nonzero multiple of $V$ agrees with $A_*$ modulo the indicated symmetry.

## Restoring the pair symmetry

Use the reference root $\alpha_0=e_7+e_8$, with orthogonal projection $\Pi_0$ onto its perpendicular space. Choose one representative $\alpha$ per root line and a Weyl element $g_\alpha$ sending $\alpha_0$ to it. Set
$$
 H_\alpha=4\alpha,\qquad
 C_\alpha(M)=8\Pi_0 g_\alpha^{\mathsf T}M g_\alpha\Pi_0,
 \qquad a_\alpha(N)=H_\alpha^{\mathsf T}N H_\alpha .
$$
The fixed numerical factors here are integer test coordinates. For a homogeneous degree-eight polynomial $f$ in the restricted matrix, invariant under the stabilizer of the reference line, put
$$
             A_f(M;N)=\sum_{\text{root lines }\alpha}
                         a_\alpha(N)f(C_\alpha(M)).
$$
This ordinary Cartan functional satisfies condition 3. Its other directions all commute with the distinguished root algebra. We construct $f$ such that $A_f-A_*$ is symmetric in the nine pairs. Equivalently the following derivative vanishes, with $D_Y$ differentiation in $M$ along a symmetric matrix $Y$,
$$
 \mathcal D A(M;X,Y)=D_Y A(M;X)-D_X A(M;Y),
 \qquad \mathcal D(A_f-A_*)=0.
$$
Polarization of the derivative is precisely exchange of the distinguished pair with any spectator pair.

Replace $A_*$ by the multiple of $V$ just found. The difference is still symmetric as a functional on exceptional invariants, kills all brackets and has the required centralizer description. It is nonzero on the nine-pair determinant, which vanishes on all ordinary Cartan tests. By orthogonality and pair symmetry only its reference matching can be nonzero. This proves the three conditions.

## The finite polynomial identity

Take the two sets of lines in $\alpha_0^\perp$ with representatives
$$
 \mathcal R=\{2r:r\text{ a root},\ r\cdot\alpha_0=0\}/\{\pm1\},
 \qquad
 \mathcal U=\{2r-\alpha_0:r\text{ a root},\ r\cdot\alpha_0=1\}/\{\pm1\}.
$$
There are 63 and 28 lines. They are both preserved by the line stabilizer. The [list](moments.txt) specifies polynomials $f_i(C)$ in order starting at zero. For a decimal word $b$ let $P_b(r,s)$ be the product of $r^{\mathsf T} C^j s$ over its digits $j$, with $P_0=1$. The records have four entries.

| Record | Value |
|---|---|
| $(-1,j,0,0)$ | $\operatorname{tr}(C^j)$ |
| $(-2,b,0,0)$ or $(-3,b,0,0)$ | Sum $P_b(r,r)$ over $\mathcal R$ or $\mathcal U$ respectively |
| $(2,a,b,c)$ | Sum $P_a(r,r)P_b(r,u)P_c(u,u)$ over $\mathcal R\times\mathcal U$ with $|r\cdot u|=4$, orienting the two entries to have positive inner product |
| $(-4,i,j,0)$ | Product of previous entries $f_i f_j$ |

Take $f=\sum_i w_i f_i$ for the [rational coefficients](weights.txt), where omitted indices have weight zero. Only degree-eight entries are used.

Here is a certificate that a finite list of evaluations suffices. Let $W$ be the Weyl group and $S=\operatorname{Sym}^2\mathfrak h$. The dimension of the image of $\mathcal D$ on invariant covariants equals
$$
 \dim (S\otimes\operatorname{Sym}^8 S)^W
      -\dim(\operatorname{Sym}^9 S)^W=381-121=260.
$$
For the dimensions, average the characters using the [Weyl calculation](verify.py). The subgroup of even signed permutations has index $135$, from the order $696729600$ of $W$. It stabilizes the unoriented coordinate frame. Conversely a signed permutation in $W$ preserves the half roots and has even parity. There are three orbits of frames under this subgroup. Representatives are the original frame, the reflection in the all-positive half root, and the simultaneous four-dimensional transformation used above. For the second the frame consists of columns with one absolute entry $3/4$ and the others $1/4$, with $2^7/2=64$ sign choices up to overall sign. For the third choose the unordered split into two four-sets in 35 ways. In each block the columns comprise the four lines with all coordinates of absolute value $1/2$ and fixed sign parity. The two parities can be switched together by an even sign change, giving 70 choices. This accounts for all 135 frames.

Average over the signed permutations times each of the three representatives with multiplicities $1,64,70$. Conjugating the permutation part by the subgroup preserving the split into four-sets preserves this sum since it commutes with the representative and permutes the sign choices. For each matrix the first eight power traces determine all the others by the characteristic polynomial. If $t_j$ is the trace of the $j$th power, the trace on $S$ is $(t_j^2+t_{2j})/2$. Newton recursion gives the symmetric powers.

For the lower bound on evaluation rank let $d$ be the degree of an entry $f_i$ and $k=8-d$. Test $\mathcal D$ on the following invariant covariants summed over the root lines, taking the second only for $d\le6$:
$$
 \begin{aligned}
   &a_\alpha(X)a_\alpha(M)^k f_i(C_\alpha(M)),\\
   &(H_\alpha^{\mathsf T}X M H_\alpha)a_\alpha(M)^{k-1}f_i(C_\alpha(M)).
 \end{aligned}
$$
Also take both tests with the degree-six polynomial given by the sum of $(P_1(u,u)P_1(v,v)P_1(w,w))^2$ over unordered triples in $\mathcal U$ with $(u\cdot v)(v\cdot w)(w\cdot u)<0$. The [integer calculation](moments.cpp) evaluates a matrix of 275 rows and 387 columns, using the first-order variation at $M$ of each matrix power. The term from differentiating the explicit $M$ between $X$ and $H_\alpha$ in the second test cancels by transposition. The rank modulo $1009$ is 260. Hence the same 275 evaluations detect the entire image in characteristic zero. On those inputs the stated rational combination agrees **over the integers after clearing denominators** with
$$
      \operatorname{tr}(X)D_Y\det M-\operatorname{tr}(Y)D_X\det M.
$$
This proves the identity on arbitrary symmetric matrices.

The input matrices have entries of absolute value at most one. The operator norm of $C_\alpha$ is at most 64, and each line vector has squared norm at most eight. An elementary moment of degree $j$ is bounded by $8\cdot64^j$. The single-line sums use at most 63 terms starting at degree three, the double sums 756 starting at five and the extra triple at most $\binom{28}3$ at degree six. Thus the multiplicity bound $4^d$ persists under products, giving $2^{11d}$ for a degree-$d$ polynomial. The two distinguished coefficients are bounded respectively by $256$ and $2048$. Their derivative directions cost at most $4096$ times the original matrix bound and there are at most eight derivative positions and 120 lines. The resulting products and sums fit in signed 128-bit arithmetic. Intermediate matrix powers are divided by eight at each step, with divisibility checked. The last rational check uses unbounded integers.

Run `python3 -IB verify.py | cmp - verify.log` with Python 3.11 or later, NumPy and a C++17 compiler supporting signed 128-bit integers. This first bracket does not give the additional cochain maps at lengths twenty through twenty-three.
