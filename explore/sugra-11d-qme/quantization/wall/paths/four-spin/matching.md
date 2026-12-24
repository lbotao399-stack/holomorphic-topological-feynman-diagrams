# Matching the third contact to the earlier bulk solution

Write $H$ for the ninth defect and $P,Z,C$ for its coefficients with zero, two and four spinors. Write $T,T_2,T_3$ for the [wall derivatives](../../twelve.md) of orders one to three. The [third derivative identity](third-contact.md) uses the ordinary three pairings of $C$ through seven vectors. The [previous paired lift](six-free.md#paired-lift-on-the-new-representatives) allows a formal kernel term already at seven. The cycle bound on that term alone would not justify using the two lifts together.

We construct a new common choice. It has the following properties, where $d$ denotes the pure differential, $d_S$ uses the abelian spinor ideal, $\beta$ inserts the spinor bracket, $J_0,J_2$ lift the tenth coefficients, and $K_0$ lifts the even pure eleventh coefficient. A superscript in brackets counts output spinors. The two-spinor equations use the [quotient](../clifford.md) by Clifford half-degree minus relative order at least seven.
$$
\begin{aligned}
 dJ_0&=-T^{[0]}H &&(h\le11),\\
 d_S J_2+\beta J_0&=-T^{[2]}H &&(h\le9),\\
 dK_0&=-T^{[0]}(J_0,J_2)-T_2^{[0]}H-\Phi(R_{11})
                                      &&(h\le9).
\end{aligned}                                                       \tag{1}
$$
Here $h$ counts vectors and $\Phi$ is the full wall substitution. In the second equation $T^{[2]}H$ uses exactly the third-contact representative through seven. At eight and nine it includes the paired residues below. After the bulk changes the last term of (1) vanishes through nine. The five preceding physical equations hold on these same choices.

## Separating the eighth row

Use the [metric completions](all-source.md#the-input-after-metric-completion)
$Z'=Z-P^{(1)}$ and $C'=C-P^{(2)}-(Z')^{(1)}$. Use the [free equations through seven](six-free.md) with the [lower single marks removed](one-mark-descent.md#substitution). At eight make the [local choice](eight-four.md#a-local-choice-through-eight). In particular use a two-spinor antecedent and its spin metric partner to remove the bracket variation of three triples, retaining the change of $Z'_9$. Call the resulting $C'(8)$ term $M$. Put $\delta=\beta-\beta_D$ for variation away from the old metric slots. With the sum over the remaining vector counts define the source
$$
             A=\delta\sum_{\substack{h\ge9\\ \text{vector counts}}}Z'_h .
$$
Then
$$
       d_g^{\rm spin}M=0,\qquad
       d_SC'_{\ge9}=-(A+d_XM).
$$
In particular $M$ is not assumed transport closed.

Use the [principal parts](source-poles.md#principal-parts) on the two ordered pairs of spinors, with the signed projection. Write $B_M$ for the principal part on the bracket pairings of $M$. The gauge derivative is zero before evaluation. On the symmetrized words the first jets do not split and a common skew action cancels by equivariance. The same holds on every jet of either whole invariant bilinear by the product rule. The principal-part map intertwines these operations, including any empty bridges. With the earlier principal parts $B_A$ and Jacobi lift $Y_A$, the shifted differential $\mathbb D$ therefore satisfies
$$
 \mathbb D(B_M,0)=(d_XB_M,0),\qquad
 \mathbb D(B_A+d_XB_M,Y_A)=0 .
$$
Here the second equality uses $d_X^2=0$, the anticommutator of transport and gauge splitting, and the [Jacobi calculation](source-poles.md#killing-the-jacobi-principal-parts). The changed $Z'_9$ still solves the point equation. A fourth-trace variation on a three-path coefficient cannot occur since $3\cdot3+4>20-9$.

## Where the extra term starts

Apply the [cone differential](source-poles.md#a-simultaneous-preimage) to $(C'_{\ge9},(B_A+d_XB_M,Y_A))$. Its first vector count is nine. At each $h\ge9$ the cone gauge cohomology in degree $18-h$ is zero already by [gauge support](seven.md#gauge-support). Indeed for old current degree $q_c\ge0$ the excessive and extra rows require $2\le7-h-q_c$ or $2\le6-h-q_c$. The ordinary first family requires simultaneously
$$
                       h+q_c-2\le b\le12-h-q_c ,
$$
which is impossible. The other families are absent. Thus subtract gauge boundaries successively at the current vector count, including their transport one count higher. No transport primitive one count lower is needed. The actual primitive $V$ and shifted preimage $\mathcal U$ both start at nine and satisfy
$$
 \operatorname{ev}\mathcal U=C'_{\ge9}-d_S V,\qquad
 \mathbb D\mathcal U=-(B_A+d_X B_M,Y_A).
$$
This is the reason to separate $M$ before using the cone.

Now use $\mathcal U+(B_M,0)$, whose differential is $-(B_A,Y_A)$. Move the poles at infinity by the [two simultaneous changes](source-poles.md#moving-the-pole-at-infinity). The part at eight from $B_M$ can be moved separately, subtracting its negative Laurent polynomial. In the local frame each of the two marked brackets has two ends. Thus $B_M$ uses at most two nonempty paths, only the two pair sums as spinor momenta at this root and arbitrary old current jets. The rational section from this move has at eight grade at most three under the [local filtration](source-grade.md#a-filtration-on-the-full-stalk) $p-j+u$, where $p$ counts nonempty paths, $j$ is the local Taylor order and $u$ counts within-pair derivatives. Indeed one gauge action adds at most one path and gauge differentiation of a pair sum cannot introduce a relative derivative. Pole terms of the other pairings at finite roots do not enter this local shift.

The high-grade descent therefore starts at nine. For $q=19-h$ skew letters and $p\ge7$ the necessary count is $q\ge2p-5$ for $q$ even, $q\ge2p-3$ for $q$ odd. At $h\ge9$ this leaves only $(h,q,p)=(9,10,7)$. Its [passive test](source-grade.md#which-high-grades-can-occur) has first row at most four. The gauge-closed lift of its transport primitive can be taken at eight on first-jet words with no relative order. The remaining gauge primitives start at nine. Extending those primitives to rational sections as in the [local construction](source-grade.md#the-primitive-at-five) first changes the paired residue at **eight**. This is an evaluation-kernel change. We keep it in the paired coefficient.

## The two contacts on the new lift

For the original $B_M$ compare the fixed-pair contraction to the ordinary three pairings. The following counts include the five new skew actions, allowing fewer if some are transports. Here $2m$ is exterior degree on the remaining spinor pair, $l$ its relative momentum order, and $E_j,B_j$ are the [symmetrized words](eight-four.md).

| Mark | Independent matrix labels at most | Relative order | Largest required $m$ | First relation at least |
|---|---:|---:|---:|---:|
| $E_2$ | 7 | 0 | 5 | 12 |
| $E_4$ | 9 | 0 | 5 | 12 |
| $B_3 B_3,\ B_3 B_5$ | 7 | arbitrary | 7 | 10 |

In the first two rows transfer derivatives on the entire mark to its coefficient. The remaining two spinors are undifferentiated, so only odd $m<7$ enter. In the last row each differentiated intact word is still one skew matrix. The two counts also apply to $d_XM$ by the chain rule. In a closed path at the mark one bracket gives one spin action, so no volume trace is omitted. Crossings give open Clifford multiplication. In the paired calculation the actual result agrees by evaluation. The first orthogonal relation needs $17-m$ labels by the [independence test](source-poles.md#comparing-the-source-contractions), proving equality in the formal quotient. This argument concerns the original $M$ alone. The extra local residue at eight is retained separately.

For the total paired residue the [remaining error](source-grade.md#the-remaining-residue) has total exterior degree $N=2(17-p+j)$ and $p-j+u\le6$. Hence $N-2u\ge22$. In the quotient by these grades the [ordered equations](nine-high.md#the-paired-equations-hold-before-taking-the-loop) now read
$$
       C_7=0,\qquad d_g^{\rm spin} C_8=0,\qquad
          \nabla C_8+d_g^{\rm spin} C_9=-\widehat A(Z'_9).
$$
Here $C_i$ are the ordered residue terms after removing the lower marks and metric completions, $\nabla$ is point transport and the hat denotes the transferred principal part. In particular $C_8$ includes the local correction. The term $d_X B_M$ has cancelled **in the equation**, since $B_M$ was added back to the preimage. By [pair exchange](jacobi.md#an-arbitrary-four-spinor-input) and the original pairings on the lower rows, the full four-to-two hexagon $G$ satisfies
$$
             d_S G(C)=G(\beta Z),\qquad T^{[0]}(0,G(C))=0 .
$$
Through seven, $G(C)$ is precisely the ordinary coefficient used in the third derivative. The paired equations are available at every higher vector count as well. In particular no inference from the vanishing of the projected contact of a kernel term at seven is needed.

## Recomputing the lower solution

Perform all actual ninth changes first. For a subtracted primitive $U$ include $-dU,-TU,-T_2U,-T_3U$ at nine through twelve, with $d$ here the full exceptional differential. In particular the tree on an eight-vector two-spinor primitive can reach seven vectors at ten. These wall changes preserve $R_{10}$ and all other bulk defects. The [four earlier projections](../../../odd/through-seven.md#four-projections-of-the-ninth-wall-insertion) are unchanged in their required range. The modified ninth two-spinor input begins at nine and has only three paths with one two-form or two triples and one quintuple in its changed part. Its pure loop has at most $1+\lfloor(3+5)/2\rfloor=5$ cycles. Four-spinor changes have no first pure contact.

Use the [tenth pure comparison](../../eleven-nine.md#the-two-cutoffs) with $\Phi(R_{10})$ included. Its first possible vector count is seventeen. Set $S=T^{[2]}H$ using the lift just constructed. For any lift of the actual tenth two-spinor coefficient the error satisfies
$$
 \begin{aligned}
  E&=d_SJ_2+\beta J_0+S,\qquad \operatorname{ev}E=0,\\
  d_SE&=-\beta dJ_0+d_S S=\beta T^{[0]}H-\beta T^{[0]}H=0
                              &&(h\le10).
 \end{aligned}
$$
This uses [the first spinor contact](jacobi.md) and the full pair through the indicated cutoffs. The [tenth spinor comparison](../spin-ten/upper/#application-to-the-clifford-kernel) corrects $J_2$ through nine by a kernel term. Thus the first two lines of (1) hold. The [two-loop bound](four-arms.md#the-two-loop-cutoff) $m\le6+l$ shows that this is the required quotient for $T_2^{[0]}$.

At eleven the only possible lower interior tree counts at output $h+1$ are $h-2,h+2\le11$ for $h\le9$. An unresolved tenth insertion at the wall would require the missing first-order wall vertex or retain at least sixteen vectors. Hence $d_0 R_{11,h}=0$ through nine and the actual identity has precisely the terms of the third line of (1). With
$$
               W=T^{[0]}(J_0,J_2)+T_2^{[0]}H
$$
the [second derivative identity](../second-contact.md) gives $dW=T^{[0]}(0,G(C))=0$ through nine. The [pure comparison through nine](../eleven-gluing.md#exhaustion) removes the error on any actual even lift $K_0$. This proves (1) before the final bulk changes.

For the [two metric projections](../../eleven-nine.md#the-two-metric-projections), the free terms through seven are the old ones. At eight and nine the ordered equations above are exactly the hypotheses of the [higher source calculation](nine-high.md#independent-operators), with the seven-vector coefficient specialized to zero after the operator calculation. Its primitive and projected boundary therefore apply to the whole new residue. No change of the pure closed adjustment is inferred from a formal kernel difference. Instead make the [eight-metric](ten-pure.md#the-closed-adjustment) and [seven-metric](nine-joint.md#a-single-closed-adjustment) choices on the recomputed pair. Keep all their spin metric partners. With $i$ inverse gravitational replacements on $j=8,7$ factors the input has
$$
       (h,w,m)=(24-2j+2i,j-i,21-j+i),
$$
where $w$ counts two-forms and $m$ now denotes the auxiliary power. Through nine the induced changes are
$$
 \Delta R_{11,7}=d_2\Delta I_{10,8},\qquad
 \Delta R_{11,9}=d_2\Delta I_{10,10}.
$$
The second line includes the one-slot replacement for $j=8$ and the unreplaced $j=7$ term. The [ten-current cancellation](ten-bulk.md) and [nine-current cancellation](nine-joint.md#cancellation-with-the-sourced-first-contact) give the two bulk primitives. Include the ten single gravitational replacements of the first in the second wall coefficient. Reapply (1) after substitution, or add the corresponding closed-current lifts and their boundaries. This sets $R_{11,h}=0$ through nine. The [three physical changes](../../../odd/through-nine.md#the-retained-physical-coefficient) then give the same five simultaneous physical equations on the resulting choice.

Finally recompute $H_{12},R_{12}$ with the [full induced changes](../../twelve.md#the-actual-identity-and-simultaneous-changes). In $dT_3^{[0]}H$ the term $T_2^{[0]}T^{[0,2]}H$ now uses the first two lines of (1) through seven with no paired discrepancy. The third line supplies the pure derivative of the eleventh lift even for the tree taking eight inputs to seven. This does not yet give the two-spinor equation at eleven.

Run `python3 -IB matching.py | cmp - matching.log` for the finite support, inverse substitution and cutoff checks.
