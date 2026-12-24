# The eleventh wall identity through nine vectors

Let $R_{n,h}$ be the bulk defect at determinant order $n$ and vector count $h$, and $H_n$ the corresponding wall defect. Use the [ninth pair and four-spinor representative](paths/four-spin/all-source.md) and the [extension at ten](../odd/through-seven.md#keeping-the-lower-solution). The following calculation gives a formal pure cochain $\widetilde H$ and a closed lift $W$ of the joint insertion, with
$$
                   d\widetilde H+W+\Phi(R_{11})=0
                               \qquad(h\le9).
$$
Here $d$ is the sum of positive gauge splitting and vector transport. The current substitution $\Phi$ includes its gravitational term. Below, $\pi_j$ selects exactly $j$ cyclic Lie-degree-two factors, and $\Phi_D$ keeps only metric substitutions. In particular no $\pi_j$ is applied to an actual colour identity before lifting it.

## The two cutoffs

Take all changes at nine first. A wall primitive $U$ there changes the actual three defects by $-dU,-TU,-T_2U$ with the [full exceptional derivative](eleven.md#a-closed-pair-in-all-grades-at-nine). Here $T,T_2$ are its order-one and order-two wall coefficients. Only the zeroth derivative is denoted by $d$ on the pure restriction. These changes do not change the interior defect. The further [seven-vector removal](paths/four-spin/all-source.md#the-input-after-metric-completion) deletes a term with three triples and one fourth trace. It respects the representative requirements for all [four preceding projections](../odd/through-seven.md#four-projections-of-the-ninth-wall-insertion). In particular that term was already invisible there. All induced higher terms are included.

Thus take $R_{10,h}=0$ for $h\le15$. At eleven, for auxiliary power $m$ and form count $w$, one has $h+2w=27$ and $h+w=m+4$. The extra two equations and their tree inputs are
$$
\begin{array}{c|c|c|cc}
 h&w&m&h-2&h+2\\\hline
 7&10&13&5&9\\
 9&9&14&7&11
\end{array}
$$
As in the [order-eleven reduction](eleven.md#reduction-through-six-vectors), these are all possible lower bulk counts in $d_0R_{11,h}$. The one-loop bulk insertion is zero by reflection. Hence $d_0R_{11,h}=0$ for every odd $h\le9$. In the wall identity no lower bulk insertion survives this range. A tree would require the missing order-one wall vertex, and a loop with $b\ge1$ bulk vertices retains at least $17+2(b-1)-b\ge16$ vectors from any outstanding tenth defect.

At ten start with a formal lift $J_0$ of the actual even pure wall defect and put $V=T^{[0]}(P,Z)$ on the closed ninth pair $(P,Z)$. Without a cutoff,
$$
               dJ_0+V+\Phi(R_{10})
$$
is a degree-twenty-five kernel cocycle, by $d_0R_{10}=0$ and the first contact identity. Here the unrestricted defect uses zero for any still unassigned term of determinant ten. Subtract a [kernel primitive](paths/higher/integrated.md). Every term of $\Phi(R_{10})$ has at least seventeen vectors. Thus in particular
$$
                  dJ_0=-V\qquad(h\le11).
$$
Use the [closed change on nine or more metric factors](paths/four-spin/next-projection.md#pure-part-of-the-tenth-defect) including the inverse gravitational shift and spin metric completion. It preserves $R_{10}$ at all powers. Implement its pure boundary changes with their spinor partners and recompute order eleven. The [removal through five](eleven.md#the-eleven-current-projection-and-the-bulk-term) still applies. The [compatibility at four and five](paths/four-spin/all-source.md#compatibility-at-four-and-five-vectors) includes the possible extra formal term at five. The new higher corrections at ten start at eight vectors in the interaction, so they cannot change the eleventh bulk equation through five. We now have $R_{11,1}=R_{11,3}=R_{11,5}=0$ for these choices.

## A common two-spinor lift

Use the abelian-spinor differential $d_S$ and the spinor bracket substitution $\beta$. Let $J_2$ lift the actual tenth two-spinor term. Write $G$ for the four-to-two hexagon on the ninth four-spinor term $C$, and set
$$
                  S=T^{[2]}(P,Z)+G(C).
$$
Use the [all-degree identities](paths/four-spin/all-source.md) modulo Clifford half-degree minus relative momentum order at least seven. With $\operatorname{ev}$ denoting colour evaluation,
$$
 \operatorname{ev}S=(TH_9)^{[2]},\qquad
 d_SS=-\beta V,\qquad T^{[0]}(0,G(C))=0 .
$$
The pure reflection-odd part at ten has bracket in the discarded grade by [chirality](paths/clifford.md#which-grades-enter-the-hexagon). No term from $\Phi(R_{10})$ can reach ten vectors even on the spinor component. Therefore
$$
 \begin{aligned}
 E&=d_S J_2+\beta J_0+S,\qquad \operatorname{ev}E=0,\\
 d_S E&=-\beta dJ_0+d_SS=\beta V-\beta V=0
                                      \qquad(h\le10).
 \end{aligned}
$$
The [degree-twenty-five Clifford comparison](paths/spin-ten/upper/) supplies a kernel primitive through nine. Subtract it from $J_2$. The corrected coefficient still evaluates to the actual one and satisfies $E=0$ through nine.

## The joint insertion and the trace error

Write
$$
                 W=T^{[0]}(J_0,J_2)+T_2^{[0]}(P,Z).
$$
The first tree can lower the pure vector count by one. The spinor loop cannot lower it. Through nine output vectors we may thus use $dJ_0=-V$ through ten and $E=0$ through nine. The [first derivative](paths/spin-contact.md) and [second derivative](paths/second-contact.md) give
$$
\begin{aligned}
 dW&=-T^{[0]}(dJ_0,d_SJ_2+\beta J_0)
         -T^{[0]}\big(V,T^{[2]}(P,Z)\big)\\
   &=T^{[0]}(0,G(C))=0 .
\end{aligned}
$$
The first term on the right of the first line uses both internal blocks. The second derivative on a pure output cannot consume four spinors. The discarded Clifford grades are invisible to at most five skew actions. These facts give the actual reflection average on evaluating $W$.

Take any formal lift $\widetilde H$ of the corresponding part of $H_{11}$. The actual consistency identity now puts
$$
                    d\widetilde H+W+\Phi(R_{11})
$$
in the integrated trace kernel through nine. It is closed there by the preceding equation and transport of the full current. Its degree is twenty-seven and its derivative weight is $55+h$. In the [quotient through nine](paths/eleven-gluing.md#exhaustion) the last transport test is from eight to nine, and the nine-vector gauge page is zero since $27-9=18<19$. Thus the kernel is exact **including** the ninth component. Subtracting the primitive proves the stated equation.

## The two metric projections

At $\pi_{10}$ the only surviving bulk term is $\Phi_D(R_{11,7})$. If $\pi_{10}W=dU_{10}$ then
$$
         d(\pi_{10}\widetilde H+U_{10})=-\Phi_D(R_{11,7}).
$$
By the [free-current comparison](projection.md#returning-to-the-bulk), this gives a primitive at six vectors and ten arbitrary closed two-forms. Recompute $H_{11}$ after adding that bulk change with cancelling sign, including the term with one gravitational replacement. Neither the tenth pair nor $W$ changes. The new trace lift then has
$$
                d\pi_9\widetilde H+\pi_9 W=-\Phi_D(R_{11,9}) .
$$
A primitive of the second projection gives the bulk change at eight vectors and nine forms. The last possible output vector counts of these projections are $27-20=7$ and $27-18=9$ respectively. The cutoff retains both. The [single-mark descent](paths/four-spin/one-mark-descent.md) permits a further [closed change at ten](paths/four-spin/ten-pure.md#the-closed-adjustment). This makes the direct second contact zero in the ten-current projection and leaves the [coupled pure cut](paths/four-spin/ten-pure.md#the-coupled-cut) with the inhomogeneous spinor equation. In the two displayed identities use the recomputed $R_{11}$ after that change.

The [independent spinor primitive](paths/four-spin/ten-spin.md) and [coupled cut](paths/four-spin/ten-bulk.md) now prove the first projected identity with $\pi_{10} W=dU_{10}$. The second identity uses the resulting bulk change at six vectors, with one gravitational replacement in each of the ten positions.

The [higher paired source](paths/four-spin/nine-high.md) and [joint ninth projection](paths/four-spin/nine-joint.md) give $\pi_9W=dU_9$ after the further closed adjustment at seven metric factors. With $\Delta R_{11,9}=d_2\Delta I_{10,10}$ included, the [bulk calculation](../odd/through-nine.md#the-bulk-term) solves this equation as well.

Run `python3 -IB eleven-nine.py | cmp - eleven-nine.log` to check the cutoffs and substitution multiplicities.
