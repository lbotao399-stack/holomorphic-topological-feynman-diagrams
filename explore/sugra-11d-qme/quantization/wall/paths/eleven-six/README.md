# Six-vector transport with tensor coefficients

Let $E$ denote the five first-jet directions. At determinant power $N$, take the point transport complex of positive divergence-free vector fields with a coefficient tensor $S_w E$ on which only the linear fields act. Write $w=(w_1,\ldots,w_5)$ in decreasing order. The invariant cohomology in degree six is zero whenever
$$
                        4\le N-w_1\le N-w_5\le10.                 \tag{1}
$$
This includes the no-cycle position at determinant order eleven. The two arguments are a diagonal quadratic vector field acting invertibly at a momentum frame and restriction of the compatibility conditions to triples of coordinates.

## A quadratic with triangular action

By duality the tensor testing the coefficient against the target determinant has type
$$
   \lambda=(N-w_5,\ldots,N-w_1),\qquad
   S_\lambda=(\det)^{n}\otimes S_\tau,\qquad
   n=N-w_1,\qquad \tau=\lambda-(n^5).
$$
Thus besides the determinant power $n$ we can use ordinary auxiliary vector arguments with the Young symmetry $\tau$. Take vector fields $u_r(e^{p_r(z)}-1)$ with $p_r(u_r)=0$ as in the [five-momentum calculation](../vectors/#coordinates-on-five-momenta). For five independent momenta form the matrix $B$ of their rows. At the identity frame use the basis $(e_i)^a$ and dual $(e^i)_a$ with labels $1,\ldots,5$, and write $z^i=(e^i)_a z^a$. Each $u_r=e_{f_r}$ has $f_r\ne r$. Extend the array by zero on the forbidden components.

An ordered five-slot array $T$ gives a covariant polynomial symbol by multiplying by $(\det B)^n$ and applying $B$ to every vector argument, including the auxiliary ones. An additional fixed quadratic argument $Y$ transforms to $BY(B^{-1}z)$. The symbols are polynomial since the two inverse factors cost at most two determinants. With no quadratic inserted the momenta have total degree $5n+|\tau|+5=5N-|w|+5$ and every slot has Taylor order at least $n$. No permutation symmetry is needed until the end.

Write $R_{ij}$ for the infinitesimal frame matrix unit replacing vector label $j$ by $i$ and covector label $i$ by $j$ with minus sign, including the determinant contribution $n\delta^i{}_j$. In particular it acts on a fixed quadratic argument as well. For the field $z^j z^k e_i$ the [differentiation formula](../vectors/#differentiating-the-test) gives the following action up to a common sign,
$$
 \begin{split}
 D_{i;jk} T={}&(R_{ij}R_{ik}-\delta^j{}_i R_{ik})T\\
 &-\sum_{\substack{r:\ f_r=j\\\text{vector slots}}}
           R_{rk}T\big|_{f_r=i}
  -\sum_{\substack{r:\ f_r=k\\\text{vector slots}}}
           R_{rj}T\big|_{f_r=i}.
 \end{split}                                                       \tag{2}
$$
The operators act on the input tensors in this formula. Substitute the new polarization before differentiating. Keep the forbidden components until the final evaluation. There are no correction sums on the auxiliary vectors.

For distinct $i,l$ use the divergence-free field
$$
                   X=z^i z^l e_l-\tfrac12(z^i)^2 e_i .
$$
On arrays with no quadratic argument let $\mu_i$ be $n$ plus the number of vector labels $i$, including the auxiliary arguments. In (2) every nondiagonal term for $X$ reduces this number. Indeed $R_{li}$ changes $i$ to $l$. The correction for $f_r=l$ uses $R_{ri}$, diagonal only at $r=i$. For $f_r=i$, replacing $i$ by $l$ and applying $R_{rl}$ cannot restore it since $r\ne i$. The correction from the pure square also lowers it. The diagonal entry is
$$
        -\tfrac12\mu_i(\mu_i-1)-\mathbf 1_{\{f_i=l\}}\mu_i .       \tag{3}
$$
It never vanishes. Hence given any array for the action of $X$ there is a unique $T$. This holds with the auxiliary Young projection because the operator commutes with it.

## Two quadratic contractions vanish

Let $C$ be an invariant closed six-cochain. Two linear insertions leave four unrestricted momentum strips and at most two added boxes. Since $w_1+2<N$, these cannot produce the required fifth row. Invariance and Cartan's identity then give zero contraction by a bracket of two linear fields, hence by every traceless linear field.

Two quadratic insertions give zero by the same width test if $n\ge5$. Take $n=4$. At four independent momenta $e^1,\ldots,e^4$, the required fifth covector count four forces both quadratics to supply two fifth covectors each. All vector labels, including the auxiliary ones, must be horizontal, meaning in $\{1,2,3,4\}$. It suffices to use
$$
         Y=(z^5)^2 e_j,\qquad Z=(z^5)^2e_k,\qquad
                     1\le j<k\le4.
$$
These coefficients can be tested independently under the divergence constraint. Write $G(Y,Z)=\iota_Z\iota_Y C$.

Use $X$ of (3) on the two other horizontal labels $i,l$. The three quadratics commute. The triple contraction is identically zero since $Y,Z$ use a common covector strip, the remaining three vectors supply three more strips, and $w_1+2<N$ before these four strips. Cartan's identity gives
$$
                \mathcal L_X G(Y,Z)+\mathcal L_Y G(Z,X)
                              +\mathcal L_Z G(X,Y)=0.             \tag{4}
$$
For the second term the second derivative in (2) varies the $j$th momentum by $t e^5$. This shear fixes $X$, whose two lower directions avoid $j$. The fifth count therefore remains insufficient. The polarization corrections vanish on horizontal polarizations. The same applies to the third term with $k$. In the first term all shears in (2) are horizontal. They fix $Y,Z$ since the replaced vector labels are $i,l$ and the changed covector labels are horizontal. Hence (3) on the four horizontal momenta kills $G(Y,Z)$. This argument uses only the horizontal change of frame, which still carries determinant power four. By covariance and density all double contractions by quadratics vanish.

## Restricting the compatibility equations

Set $F(Y)=\iota_Y C$. For any linear relation among brackets of divergence-free quadratics we have
$$
  \sum_{\substack{s\\\text{pairs}}} c_s[X_s,Y_s]=0
      \quad\Longrightarrow\quad
  \sum_{\substack{s\\\text{pairs}}} c_s
       \big(\mathcal L_{X_s}F(Y_s)-\mathcal L_{Y_s}F(X_s)\big)=0 .   \tag{5}
$$
This follows from Cartan's identity and the double contractions. Ordered arrays $F(Y)=\mathcal L_Y T$ satisfy (5) by the Lie action on the ordered arguments. We prove these are all the solutions.

Fix a triple of coordinate labels $S$. Call a quadratic internal when all its labels belong to $S$, and external when the two lower labels belong to $S$ and the output is a fixed direction outside $S$. Use (3) within $S$ to subtract a unique $\mathcal L_Y T$ making $F(X)=0$ at the frame on all polarizations. Take the first and second labels of $S$ for $l,i$ respectively. The subtraction is made on the full ordered frame. It preserves (5).

Induct on the number of ordinary vector labels in $S$, counting auxiliary arguments but excluding the quadratic itself. Use the following two sets of (5) at each step.

1. **One internal and one external argument.** In $\mathcal L_Y F(X)$ with $Y$ external and $X$ internal, the first term of (2) changes two labels from $S$ to the external direction. At most one can be the output of $X$, and neither derivative can act on a lower label of $X$ since both of those labels lie in $S$. Each correction already replaces a polarization in $S$ by the external direction. Thus every term has fewer ordinary labels in $S$. In $\mathcal L_X F(Y)$ only the internal actions survive at the present count. In particular in a correction at a slot $r$ outside $S$, the matrix unit lowers the count or gives zero, as it cannot act on the external output or the lower labels of $Y$. The resulting equations involve only $F$ on that one external output.
2. **Both arguments internal.** In a correction at a slot $r$ outside $S$, the matrix unit lowers the count or changes the inserted output to $r$, already handled by the first test. It cannot act on an inserted lower label. All surviving operations are (2) restricted to the triple. Include the equation $F(X)=0$ imposed above.

In both tests keep fixed the slots whose polarizations are outside $S$, and their labels. An internal slot whose polarization is in $S$ has two allowed entries. There are $R=0,1,2,3$ such slots, moved to the first $R$ positions by relabelling. When relabelling also moves the chosen $X$, we may impose the tested diagonal equation for any pair of positions. Indeed (3) is triangular and invertible for every such pair on the restricted arrays. Once the kernel of (5) equals the image for one choice, it equals the same image independently of that choice.

A vector slot outside $S$ whose polarization belongs to $S$ contributes an ordinary three-dimensional vector factor, since its correction was removed. There are at most two such slots. By branching from five to three dimensions, the remaining tensor before these factors has each row in $[4,10]$ by (1). With at most two further boxes it has the form
$$
              (\det)^b S_{(p,q,0)},\qquad
             4\le b\le10,\quad 0\le q\le p,\quad
                  b+p\le12,\quad b+q\le11 .                        \tag{6}
$$
For the branching one can take homogeneous auxiliary weight spaces on the labels outside $S$. Every internal matrix unit preserves these spaces. Restriction to the ordinary Young summands is exact by complete reducibility.

## The three-coordinate ranks

Use the [quadratic basis](../vectors/#coordinates-on-five-momenta) restricted to three coordinates. Internal quadratics have dimension $3\cdot6-3=15$, and there are six quadratics with each prescribed external output. The [integer bracket calculation](bracket.py) gives 81 vanishing bracket combinations among the $\binom{15}{2}$ internal pairs, and 80 among the $15\cdot6$ mixed pairs. It directly checks each relation by differentiating the two quadratic monomials in both orders. In the external test only the internal action on $F$ of the external argument remains, as proved above.

For (6) use the [trace quotient](../eleven-scalar/#the-first-differential) on one vector and one dual vector. The two symmetric degrees are $p-q,q$ and the determinant exponent in these coordinates is $b+q$. Normal monomials exclude simultaneous use of the first vector and first covector generators. With the active polarizations the number of ordered coordinates for $T$ is
$$
                D=2^R(p+2)(p-q+1)(q+1)/2 .
$$
The [matrix calculation](check.cpp) implements (2) on these coordinates including all three labels of the fixed quadratic. It scales each quadratic by two and expands the diagonal correction before differentiating. The external matrix has $6D$ columns. The internal matrix has $15D$ columns, with $D$ coordinate equations setting the chosen $F(X)$ to zero.

For each of the 616 choices in (6) with $R=0,1,2,3$, the [two-prime calculation](replay.log) gives full column rank for both matrices. The total column counts are 409500 and 1023750 respectively. Nonzero modular minors prove the lower bounds over the rationals. Before the coordinate equations, all internal compositions with the incoming map are checked over the integers. By (3) the incoming rank is $D$, so the compatibility kernel has precisely that dimension and is the image. This also proves that every other choice in (3) gives the same uniqueness. The external and internal tests successively force the subtracted $F$ to vanish at the current count, completing the induction.

For two triples sharing a pair of labels, the two choices of $T$ agree by uniqueness for (3) on the common pair. The triples form a connected graph under such overlaps and every quadratic basis element uses at most three labels. Consequently $F(Y)=\mathcal L_Y T$ holds for one ordered array and every quadratic $Y$. This equality at the frame extends to every momentum by covariance and polynomiality. Alternating $T$ over the five slots preserves the equality since $F$ is alternating.

The resulting five-cochain $T$ vanishes on every single linear or quadratic insertion, because each momentum has degree at least four. Hence $\iota_Y d_X T=\mathcal L_Y T$ on quadratics, where $d_X$ denotes transport. On linear fields the same formula gives zero by invariance. The closed cochain $C-d_X T$ therefore vanishes by [generation](../README.md#the-three-terms-in-total-degree-twenty-one). This proves (1).

## Gauge degree twenty-one without a current

Take the [first complex](../higher/cycles.md) $G$ at degree twenty-one and determinant order eleven. Its point types have second row at most eight by the [four-plane bound](../skew4/). For each translation generator of type $w$, the horizontal extension with second row $w_1$ occurs in the point space by freeness. Hence $w_1\le8$. Also $w_5\ge1$ by the determinant cube and at most two omissions in the [calculation modulo translations](../eleven-scalar/).

The [enumeration](support.py) before the first marked differential permits 142 shapes, of which 21 have width eight. On these 21 the [spectator calculation](../eleven-scalar/hooks.md) has dimension 16 and outgoing rank 16. Thus $w_1\le7$ and $w_5\ge1$, exactly within (1). Applying the [filtration by generator degree](../eleven/#passing-from-point-rows-to-transport-coefficients) proves vanishing for six vectors without a current. The term with one additional two-form current in degree nineteen requires a separate test.

## Replay

Run the [script](replay.sh) with Python 3.10 or later and a C++17 compiler. The two sparse passes may drop expensive equations. They only supply rank lower bounds. For any remaining columns the program expresses each pivot in the free coordinates by descending substitution and evaluates original equations on the resulting space. The bounds checked during substitution and elimination are those of the [two-current calculation](../eleven-two/#single-insertion-and-its-primitive). All tested coefficients arise from at most two matrix-unit operations on the listed finite representations. The internal compositions use signed 64-bit accumulators.
