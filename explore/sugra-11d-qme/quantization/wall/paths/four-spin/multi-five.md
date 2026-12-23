# The five-vector input of the spinor bracket

Use the [ninth-order pair](../lower-nine/) after removing both coefficients through four vectors. Let $Z$ denote the two-spinor coefficient and $P$ the pure one. At five vectors take $Z$ with no spinor derivatives. If $b,c$ count the odd triple and quintuple paths and $s,r$ count the closed currents $D,C_4$, then
$$
       3b+5c+2s+4r=15,\qquad b+c\ \text{odd},\qquad c\le1 .
$$
All terms with several paths can be removed. The remaining input to the outgoing equation for the [four-vector coefficient](three-vectors.md) has just the following possibilities.
$$
 \begin{array}{cc|l}
 b&c&(s,r)\\\hline
 1&0&(6,0),(4,1),(2,2),(0,3)\\
 0&1&(5,0),(3,1)
 \end{array}
$$
This reduction includes the unrestricted positive jets of both currents. It uses the [metric completion](../spin-reduction.md#the-pure-terms) of $P$ throughout. That completion has no term at five vectors. At six it cancels the variations on $D$, so only a single triple can have a source. Each of the other entries is separately a point transport cocycle.

## Passive coefficients

Use the spatial degree of the currents to filter transport. At a fixed degree before the nonlinear action, let $\mu$ be the polynomial spatial type, padded to five rows. At nonlinear vector degree five, the [passive calculation](fifth.md) requires Lie weight $e=45-|\mu|$ in $\{5,6,7\}$. The other possibilities have linear degree three and nonlinear degree two, or linear degree five and nonlinear degree zero. At degree two use the [five types](passive.log) with $e=2$. At degree zero use $\mu=(9^5)$. This follows from the split linear algebra $\mathfrak{sl}_5$ and the action of its positive Taylor ideal.

Put $n=s+r$. Removing the $n$ horizontal strips of the currents leaves $s$ one-form potentials, $r$ three-form potentials and the original exterior words. Interlacing requires
$$
 \sum_{\substack{n<i\le n+j\\\text{rows}}}\mu_i
       \le (b+r)\min(j,3)+cj+s,\qquad 1\le j\le5-n .
$$
The [enumeration](multi-five.py) excludes all three linear and nonlinear tests at
$$
 (b,c,s,r)=(0,1,1,2),(2,1,0,1),(2,1,2,0),(3,0,1,1),(5,0,0,0).
$$
The only remaining multiple-path entry is $(3,0,3,0)$. It has no positive linear contribution. Only $e=5$ survives, with 16 possible passive types and total multiplicity 20 before multiplying by their current multiplicities.

## Three triples

On a relative representative restrict to $K_5$, the kernel in the exterior fifth power of the quadratic fields of the alternating bracket sum. The value there determines the class if it vanishes. Indeed then one can subtract a bracket primitive on a cubic and three quadratics using a linear-equivariant section. At each next Lie weight the first remaining term is a cocycle for the passive bracket differential. The preceding test excludes all such classes above five. The procedure terminates by the bound $e\le45$.

Polarize the three two-forms. Use one as an active argument $p\wedge\varepsilon$ with momentum $p$ and potential covector $\varepsilon$ modulo $p$. At the least active momentum order $m$ in the restriction on $K_5$, the equation on $K_6$ one order lower is solely the alternating action on this argument. Bracket terms disappear there and contraction of a cycle by a quadratic coordinate gives a cycle on the remaining quadratics.

Let $\nu$ be the passive type of the three triples and the two frozen currents. The [two triple-product types](../spin-three.md#spatial-types) are $(3,2,2,2)$ and $(3,3,1,1,1)$. Adding two potential covectors and then two horizontal strips gives
$$
       \nu_3\le5,\qquad \nu_3+\nu_4\le8,\qquad
       \nu_3+\nu_4+\nu_5\le9 .
$$
Thus the complementary type $\lambda=(9-\nu_5,\ldots,9-\nu_1)$ satisfies
$$
       \lambda_3\ge4,\qquad \lambda_2+\lambda_3\ge10,\qquad
       \lambda_1+\lambda_2+\lambda_3\ge18 .
$$
Five quadratics and the potential supply at most eleven lower labels in three directions, so $m\ge7$.

In the [one-active-current chart](active-current.md#polynomial-ranks) put $-\lambda=(-d,v)$ in increasing argument weights, with $v$ the four horizontal entries. The restriction injects into the horizontal coordinates since the active momentum is nonzero on a dense open set. Put $q=-v_1-v_2$. Then
$$
      q\ge10,\quad d+q\ge18,\quad 4\le d\le9,\quad
      m=d-6-\sum_{\substack{1\le i\le4\\\text{horizontal entries}}}v_i\ge7 .
$$
The [five-insertion ranks](../coupled-nine/five.md#leading-ranks-and-extension) apply to the potential at these weights. The horizontal source on $K_4$ is zero because four quadratics and a potential have at most nine lower labels. Therefore the outgoing map is injective already on the horizontal coordinates of $K_5$. In the [weight check](multi-five.log) there are 102 possible weights, with 602 exterior-power and 432 kernel coordinates in total. The rank applies separately at each weight. This contradicts the first nonzero active order and proves the required vanishing.

Use the point primitives at four vectors in the two-spinor part of the full wall change. Their positive gauge differential vanishes, so they preserve the preceding removals. Their spinor bracket changes the **four**-spinor part starting at four vectors. Carry this change and both [induced insertions](../../eleven.md#a-closed-pair-in-all-grades-at-nine) before solving the next equation.

~~~sh
python3 -IB multi-five.py | cmp - multi-five.log
(cd ../coupled-nine && bash five.sh | cmp - five.log)
~~~
