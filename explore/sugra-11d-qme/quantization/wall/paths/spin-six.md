# Eleven vectors and six closed two-forms

Use the [two-spinor insertion](spin-contact.md), with $P$ a transport cocycle of total degree twenty on positive vector jets and the currents $D,C_4$. Each term in $P$ contains a four-form. Suppose $d_S Z+\beta P=0$ modulo $f=m-l\ge7$ through eleven vectors. Let $\pi_6$ project to six cyclic Lie-degree-two factors. At derivative weight $40+h$ on the input,
$$
                          [\pi_6 T(P,Z)]=0
$$
through eleven vector arguments. The new cases are the two different traces cut by the skew loop and the contraction of two exterior triples in the spinor equation.

## Two adjacent values of the trace count

Use $L=2a+m+l$ as in the [seven-current proof](spin-seven.md), with $a$ closed traces, $2m$ Clifford ends and spinor order $l$. Its extension of the evaluation-kernel test through nine vectors also works through eleven. The bounds used there test all higher vector counts. Make the same removals in $P$ and the same completion $Z_D$ of its metric currents. The remaining source for the spinor equation is $-\beta_4P$. As there, reduce the part $L\ge11$ to exterior triples and quintuples without spinor derivatives. Retain every term with a four-form at this stage, since its coefficient equation will enter the calculation of two different cuts.

The spinor projection can ignore $L<7$ by the cycle bound. In the symbol $L=7$ it uses only $l=0$, with all five gauge actions and every path paired with just one further skew matrix. We use a smaller quotient at this value of $L$.

In each open path take the Poincaré–Birkhoff–Witt decomposition of its associative word into symmetric products of Lie words. Use the graded permutation signs on the letters. The path with alternating ends has odd Lie degree, since transposition negates each skew Lie word. Discard in this symbol every coefficient having either

* a closed trace of cyclic Lie degree at least four, or
* an open path of Lie degree at least three.

This is a subcomplex in the symbol. Positive gauge splitting substitutes Lie words. Transport acts by linear substitution on the jets. The [two order-lowering operations](spin-seven.md#the-symbol-at-l9) insert a singleton or close one path with a single extra skew matrix. In the latter case a symmetric product of $j$ Lie words gives a cyclic product of degree $j+1$ by rotating the extra matrix to the front. This also proves that the discarded coefficients give zero projected contact. Throughout the proof the operations are on the formal paths, before evaluation at finite rank.

With $L=9$ we have to keep the two additional Clifford ends in a contraction between **different** paths. Such a contraction lowers $L$ to seven. We first identify the possible error of the spinor equation at $L=9$.

## The error in the two-spinor equation

After the preceding reductions the degree-twenty-one error is closed and has $f\ge7$. In the symbol $L=9$ filter it by $l$ and take positive gauge cohomology first. Use the [count on exterior words](spin-reduction.md#the-two-filtrations). Let $x,b,c$ be the numbers of singleton, triple and quintuple paths, and $s,r$ the numbers of two- and four-form currents. The [complete list](spin-six.log) on this page is
$$
\begin{array}{c|cc|ccc|cc}
 h&m&l&x&b&c&s&r\\ \hline
 4&7&0&4&3&0&1&0\\
 4&7&0&5&1&1&1&0\\
 4&7&0&5&2&0&0&1\\
 5&8&1&5&3&0&0&0\\
 6&7&0&5&2&0&1&0
\end{array}
$$

For four vectors filter the single current by Taylor order, as in the [preceding point calculation](spin-eight.md#keeping-one-fewer-trace). On the five first-jet directions $E$, the shapes before the current are
$$
 \begin{aligned}
 &\Lambda^4 E\otimes
       \big(S_{(3,2,2,2)}E\oplus S_{(3,3,1,1,1)}E\big),\\
 &S_{(3,3,3,2,2)} E,\qquad S_{(3,3,2,2,1)}E .
 \end{aligned}
$$
Here the two summands in parentheses are $\Lambda^3(\Lambda^3 E)$, obtained by exterior duality as in the [odd restriction](odd.md#fourteen-gauge-letters). Add the vertical strip of the current, followed by its horizontal Taylor strip of length $u$. Since the total vector weight is $25-u$, the relative four-vector calculation needs $u\le21$. For a resulting shape $\mu$ the first entry of the required vector weight $(8-\mu_5,\ldots,8-\mu_1)$ is at least four. Thus nonlinear degree one cannot contribute with linear-field degree three, by generation by quadratics. The [relative test](spin-six.py) on the remaining 174 weights has dimension and outgoing rank both $21492$, using the same independent-momentum option as the earlier test.

At five vectors add one box for the spinor momentum to $(4,3,3,3,1)$ or $(4,4,2,2,2)$. All five entries of the dual vector weight are positive, excluding fewer than five nonlinear fields. The [bracket calculation](spin-six-vector.cpp) gives

| Weight | Dimension | Test columns | Outgoing rank modulo 1009 |
|---|---:|---:|---:|
| $(6,5,5,5,4)$ | 227 | 312 | 227 |
| $(6,6,5,4,4)$ | 625 | 975 | 625 |
| $(6,6,6,4,3)$ | 1427 | 2275 | 1427 |
| $(7,5,5,4,4)$ | 1092 | 1638 | 1092 |
| $(7,5,5,5,3)$ | 1817 | 2600 | 1817 |

The test uses the [same thirteen contraction graphs](spin-kernel.md#five-arguments) and every semistandard tableau on five labels after removing the full determinant columns. Alternate the slots, insert the sixth momentum with parameter $t$ and extract $t^2$. The smallest determinant power here is three. In the bracket into slot $i$ the term without explicit $t$ supplies an extra original momentum $p_i$ and can lose at most two others. The term with explicit $t$ can lose at most one. Thus every original slot still has order at least two, as required in the relative complex. The dimensions are obtained separately by the [Weyl coefficient formula](../compatibility.md#dimension-independent-of-the-differential).

It follows that, after subtracting $d_S$ of terms of $f\ge7$ from the error, only the last row remains in the symbol. First remove the positive $l$ part, then apply the vector filtration at zero order. At six vectors a gauge cocycle representative is the actual product of exterior paths and one current. Its transport closure follows from the outgoing equation and the fact that the representatives intertwine transport. Thus this row can be kept as a closed coefficient without computing its vector cohomology. All the subtractions here correspond to changing $Z$ by high-$f$ terms. They have zero contact. Lower-order errors from high-$f$ subtractions still have $f\ge7$.

## Contracting five singleton paths

Write $A_i=\partial_i A$ for a first gauge jet, an odd skew matrix. Denote the exterior triple paths in the last row by $B,C$. Each is a completely symmetric colour product of three first jets, with alternating spatial slots. The coefficient of the five singleton directions is alternating, hence a volume tensor. The other coefficient, with the two triple labels retained, is a transport-closed tensor in the six vector arguments and the jets of one $D$.

Here is a way to remove one singleton from an error with $l=0$. Move its index to a derivative on the second spinor, keeping the remaining paths wedged in the Clifford exterior power. In the quadratic functional the new coefficient has even Clifford grade $m$ in the convention $2m$ for the number of ends. It gives a symmetric spin matrix. The spinor gauge variation therefore inserts the anticommutator of that matrix with the spin action of $A_i$, up to the common nonzero factor. Indeed skew-transposing the product with the skew spin action keeps half its anticommutator. The order-preserving gauge actions cancel by covariance. Transport also cancels, since the derivative of a transported scalar spinor is a covector and the operation moving the index intertwines the point action. This calculation uses the integrated first-order expression $\langle\Psi,M^i\partial_i\Psi\rangle$, so it includes its formal transpose.

By Clifford multiplication the anticommutator retains just the wedge and the double contraction. Scale the primitive by the inverse wedge coefficient. Its differential now gives the starting term together with the following operations.

1. Closing a remaining path adds a trace and preserves $L$. Closing a singleton gives $D$ in the two directions. Closing a triple gives a four-form.
2. Joining two different paths through $A_i$ lowers $L$ by two. The resulting path is their matrix product with $A_i$ between them, projected to skew matrices by the two exterior ends.

The operation uses only contractions by the existing tensors and preserves transport closure of each resulting coefficient. One can first label all singleton positions, keeping their alternating coefficient tensor. All these statements apply term by term before imposing permutation symmetries.

At $L=9$ apply the operation while a singleton remains, starting with five of them and two triples. After a four-form is produced, continue until there are no singletons, retaining any resulting exterior source with its four-form. Every primitive in that branch has zero contact and any lower symbol it produces still has a four-form. Before any join the other terms have five, three or one singleton and still have both triples. The primitives have $l=1$, $m=6,4,2$ respectively. Their $\pi_6$ contacts vanish. For $m=6$ there are too few gauge matrices. For $m=4,2$ six cycles would require pairs with at most one extra matrix among all the pairs. Two paths in one cycle need at least two additional matrices, since exterior ends cannot contract with one another. Thus at least one triple is paired with a single matrix, giving a fourth trace. The lower derivative terms in the formal transpose retain the same symmetric colour products.

At $L=7$ any further join drops out. A join at the previous level leaves the following possibilities.

* If neither joined path is a triple, both triples remain. If just one is a triple, the other remains. Both cases lie in the discarded subcomplex.
* If the two triples are joined, all remaining paths except the joined one are singletons. Continue removing singletons in the same way, now with primitives having zero contact by the $L=7$ bound. Closing the joined path leaves only an odd number of singletons. They can all be removed, since with one remaining its primitive has no path to contract. The other terms close the four singleton letters apart from the one used in the join, in two pairs. The same conclusion holds if one or both pairs had already closed before the join.

Consequently the only residue to test has one path, given up to a scalar by
$$
                            B a C-C a B,\qquad
           a=P^i_D A_i,\qquad \iota_{P_D}\Omega=D\wedge D .
$$
Here $P_D$ is the vector dual to the exterior square of the metric current for the given volume $\Omega$. The formula follows by contracting the alternating five singleton indices with the two closed pairs. The original spectator current, possibly differentiated, is still present. Because $B,C,a$ are odd skew matrices the displayed difference is the skew part up to scale. It remains to remove its Lie-degree-one part. No independent condition on the six-vector cochain is used.

## A primitive for the joined triples

Temporarily distinguish $a$ from all six other letters. Denote the linear Lie component of the last path by $Y(a)$. In a cyclic pairing with an extra odd skew letter $b$ one has
$$
                 \langle Y(a),b\rangle=-\langle Y(b),a\rangle .
$$
Indeed reverse the trace of $B a C b$. The four skew transposes and the reversal of four odd entries give a positive sign. Moving the final $B$ back to the front gives a minus sign. The same argument applies with the triples exchanged. Taking cyclic Lie degree two pairs exactly the linear Lie component of the path with the last letter.

Use $A_1,\ldots,A_6$ in this paragraph as six **labelled** first jets from the triples, with the spatial index of each understood. Write $B_i=\operatorname{ad}_{A_i}$ and $K=B_6\cdots B_1$ for one ordering. Put $K^{\mathrm{rev}}=B_1\cdots B_6$. The Lie words $Ka$ over the orderings are a basis by Jacobi and the coefficient of associative words ending in $a$. The pairing $Ka\mapsto\langle Ka,b\rangle$ remains injective: rotate the unique $b$ to the end and use the same coefficient test. Reversal is already respected by the Lie pairing. Graded invariance gives
$$
                 \langle Ka,b\rangle=\langle K^{\mathrm{rev}} b,a\rangle .
$$
It follows that $Y(a)$ is a linear combination of $(K-K^{\mathrm{rev}})a$. The [word check](spin-six.py) verifies the decomposition also by the first Eulerian idempotent. For seven odd letters the coefficient of a permutation of sign $s$ with $j$ descents is $s(-1)^j/(7\binom{6}{j})$, by expanding the logarithm under unshuffle convolution. The calculation reconstructs the entire Lie component from the 360 reversal pairs.

Now restore $a=P_D^i\partial_i A$. For each of the six jets put $r_i$ equal to the derivative of $a$ in the spatial direction of $A_i$, and put $b_i=B_i a$. These are covariant under transport because $a$ is a scalar. Use the [gauge convention](oriented.md#the-two-tangent-operators) $d_g A=A^2$. In the relative differential
$$
              d_g A_i=0,\qquad d_g a=0,\qquad d_g r_i=b_i .
$$
Indeed the undifferentiated gauge action on $a$ is the adjoint action, and differentiating it leaves precisely the displayed bracket after covariance. In particular $r_i$ includes the derivative of $P_D$.

Write $H=B_5\cdots B_2$ and $H^{\mathrm{rev}}=B_2\cdots B_5$. The even matrix
$$
                     G=-B_6 H r_1+B_1 H^{\mathrm{rev}}r_6
$$
obeys
$$
 \begin{aligned}
     d_g G &=(K-K^{\mathrm{rev}})a,\\
     \langle G,a\rangle
       &=\langle H b_1,r_6\rangle-\langle H r_1,b_6\rangle
         =d_g\langle H r_1,r_6\rangle .
 \end{aligned}
$$
The first sign uses the five odd adjoints before $r_1$. In the second line, moving $B_6$ past the pairing gives a positive sign on the odd argument $H r_1$. Reversing the four adjoints in $H$ gives a positive sign as well. Both identities hold with all suppressed spectator indices and coefficients. They intertwine transport, so after pairing with the closed coefficient the differential can be taken to be total.

Use $G$ as the spinor mark in the one-path primitive, with the same Clifford normalization as in the residue. Its differential removes that residue modulo the discarded terms at $L=7$. The projected contact uses five ordinary gauge actions, since it must saturate the trace bound. There are no symbol derivatives on the marked operator. By conservation the momentum determinant puts one derivative on each other entry. One of the five matrices pairs with $G$ and the remaining four pair to give $D\wedge D$. Thus every saturated term is the pairing $\langle G,a\rangle$ with the original spectators, times its scalar from the wheel. The second identity makes the complete projected change a boundary. Equivalently this argument can be applied separately to each pairing, retaining its original coefficient.

## Removing the remaining spinor orders

We have changed $Z$ by terms with zero or exact projected contact. At $L=9$ the equation now has no high-$f$ error except possibly exterior terms without singletons containing an intact four-form, which can be kept in the source. At $L=7$ the equation holds in the indicated quotient modulo $f\ge7$. In particular the join of different paths has been accounted for before using the associated symbol at seven.

At $L=9$ apply the [singleton comparison](spin-reduction.md#removing-the-spinor-derivatives) in that symbol, with no $f$ cutoff. It leaves only $l=x=0$ with point transport. As before the representatives have no lower-$L$ differential. The equation at $L=7$ now has zero source in the quotient, since $\beta_4P$ contains a completely symmetric triple or a whole four-form. At fixed $l$ its positive gauge page has one first jet on every open path and the closed two-form on every cycle. This follows by projecting the tensor cobar calculation to Lie degree one in open words and cyclic Lie degree two in closed words. The representatives by first jets and currents form a subcomplex under transport, singleton insertion and same-path closure. Thus the comparison still holds modulo $f\ge7$ by filtering first by $l$ and then by vector count. As in the [last symbol of the seven-current calculation](spin-seven.md#the-symbol-at-l9), only $l=0$ contributes. Here $2s+x=7$ and $h=11$, with $x=5,3,1$. The reverse singleton operation removes these in descending order. Its other contraction closes a pair, and transport leaves positive spinor order. This proves vanishing of the remaining contact at $L=7$.

## Spinor terms and cuts on different traces

At $L\ge9$ after singleton reduction discard intact four-forms in the **contact**, retaining their coefficient equations. The [earlier list](spin-seven.md#the-higher-symbols-and-the-two-cuts) for $L\ge11$ gains just three rows from $L=9$:
$$
      (h,b,c,s)=(3,3,0,3),\quad(5,0,1,4),\quad(7,1,0,4).
$$
The degree-one terms are removed by point scaling as before. For three triples at three vectors the scalar trace needs at least three new cycles. A cycle containing a single triple path and only one new matrix has cyclic Lie degree four. To avoid this, three separate triples need at least six new matrices. A cycle containing two paths needs at least two new matrices. With two paths together, one separate and one further cycle, the minimum is again six. Three paths in one cycle would need three matrices there and two more pairs. All exceed five. A free quintuple at any of the remaining vector degrees gives the [oriented primitive](spin-seven.md#the-higher-symbols-and-the-two-cuts) with zero source. Consequently only single triples and cuts of $P$ remain.

Trees retain a four-form. With $s$ metric currents and $r$ four-forms the pure degree gives $h+2s+4r=20$. Cutting the same trace twice gains at most one cycle, while cutting different traces loses at least one. All four-forms must be hit. After the earlier removals the complete list relevant to six cycles is
$$
\begin{array}{c|c|c|l}
 h&s&r&\text{possible cuts}\\ \hline
 2&5&2&\text{two different four-forms}\\
 4&6&1&\text{one four-form twice, or a four-form and a metric current}\\
 6&5&1&\text{one four-form twice}\\
 8&4&1&\text{one four-form twice}
\end{array}
$$

Apply the [oriented identity](oriented.md#the-primitive) using the coefficient $\alpha$ of the variation in **all** four-form factors, so $\delta_4 P=\int\alpha\wedge\delta C_4$. Spatial derivatives on the varied factor have been moved to $\alpha$. With $b=\partial\alpha$ the single-triple equation gives $\nabla\omega=b$. This includes the first row, in which the spinor mark itself has an intact four-form. That coefficient is available from $L=13$ and was kept before taking any further quotient. In the last row the coefficient is at $L=9$ without an intact four-form. The additional sources from the singleton removal have an intact four-form and do not enter it.

In the identity
$$
 \mathcal W'_R(M_b)+J_\omega\mathcal W(R_S)
   =d\mathcal W'_R(M_\omega)
        +J_\omega\big(\mathcal W(R)+\mathcal W(R_S)\big)
$$
one may let any of the currents inside $\alpha,\omega$ be the actual polynomials of $A$ before taking the derivatives $M_b,M_\omega$. In fact their substitution commutes with the starting differential. Thus $[d,J_\omega]A=F_b$ still holds. Differentiating this equation in the explicit gauge letters **and** in the substituted polynomials gives the very same tangent identity with the complete derivatives. The variation on the right still contains a symmetric fourth trace, so its projection vanishes. The marked spinor term is unchanged on evaluating the remaining independent currents.

For the first row make both four-form factors dynamical, keeping the metric currents independent. The resulting skew derivative is the full Hessian on those four-form slots, including both orders of the two different cuts. The same-factor terms retain the other four-form. This proves the required boundary for that row.

For a single four-form first keep every metric current independent. This treats both derivatives on the four-form together with the spinor mark. At four vectors repeat the calculation with the metric currents made dynamical. After specialization subtract the preceding identity. The spinor terms cancel and the difference of the skew derivatives is exactly the mixed block with the first variation on the four-form and the second on a metric current. Hence its projected wheel is a boundary. The opposite block contributes the same wheel. Indeed the Hessian of an even functional of odd fields is skew under formal transpose, so the two blocks are negative transposes. The oriented wheel obeys $\mathcal W(-R^\dagger)=\mathcal W(R)$ even on the extension to arbitrary odd operators. In the [simplex formula](oriented.md#the-simplex-identity) reverse the six entries and negate the incoming momentum. The formal transpose evaluates each symbol at minus its outgoing momentum. Reversing the five vertices before the final zero vertex is even. The five-dimensional measure changes sign, cancelling the sign $(-1)^{15}$ from reversing the six odd coefficients. Differentiate at the skew operator with an odd marking parameter to obtain the equality of the mixed wheels. This finishes the projected contact calculation.

## Bulk correction

Recompute the ninth wall identity after the [nine-vector correction](spin-seven.md#the-ninth-bulk-equation), now modulo at least twelve vectors. Its only remaining bulk input through this cutoff is $R_{9,11}$ on six metric currents. The [formal contact identity](spin-contact.md) and the [degree-twenty-three trace-kernel calculation](nine.md) lift the equation as in the previous step. The lift is made before projection and the changes above have been made only to compute the projected class. The six-factor comparison gives a primitive on free closed two-forms with ten vectors. Its differential at eleven vectors removes $R_{9,11}$ without changing the preceding bulk equations.

Run the replay with
~~~sh
python3 -IB spin-six.py | cmp - spin-six.log
~~~
