# The four-loop equation on all fields

Use the [fifth-order solution](fifth.md) of the minimal twist on $\mathbb R\times\mathbb C^5$, with a simultaneous choice of its last two coefficients as below. Write $g$ for the cubic coupling, $u=\hbar^2$ for the square of the loop parameter and $\lambda$ for the curvature coupling with $\lambda^3=gu/(14\,155\,776\pi^{10})$. For the local action
$$
             I+\lambda J+\lambda^2K-uB-\lambda uC+\lambda^2 u I_5+u^2 I_6
$$
the coefficient of $u^2$ in the quantum master equation can be made zero on all fields. Its value is $Q_g I_6+R_6$, with $Q_g=\{I,-\}$ the classical differential. For the unrooted contacts $\mathcal O_l$ at loop number $l$ and primes denoting derivatives in the interaction,
$$
\begin{aligned}
 R_6={}&\mathcal O_4(I)-\mathcal O'_2(I)B+\tfrac12\{B,B\}\\
 &+\frac{g}{14\,155\,776\pi^{10}}\left(
  \mathcal O''_2(I)(J,K)+\tfrac16\mathcal O'''_2(I)(J,J,J)
                         +\{J,I_5\}-\{K,C\}\right).
\end{aligned}                                                     \tag{1}
$$
On the strict fields the vector $X$ is divergence-free and the potential $\gamma$ enters by $F=\partial\gamma$, a closed two-form. Denote the component with $w$ field strengths by a subscript $w$. At $g=1$ let $d_0$ be vector transport and $d_2$ the replacement $X\mapsto(F\wedge F)^\sharp/2$ using the volume. There exist simultaneous polynomial components on arbitrary jets satisfying
$$
 \begin{aligned}
 d_0(I_6)_1&=-(R_6)_1, &
 d_0(I_6)_3&=-(R_6)_3-d_2(I_6)_1,\\
 d_0(I_6)_5&=-(R_6)_5-d_2(I_6)_3, &
 d_0(I_6)_7&=-(R_6)_7-d_2(I_6)_5,\\
 d_0(I_6)_9&=-(R_6)_9-d_2(I_6)_7, &
 d_0(I_6)_{11}&=-(R_6)_{11}-d_2(I_6)_9,\\
 d_0(I_6)_{13}&=-(R_6)_{13}-d_2(I_6)_{11}, &
 d_0(I_6)_{15}&=-(R_6)_{15}-d_2(I_6)_{13}.
 \end{aligned}                                                     \tag{2}
$$
No rank condition on $F$ or its derivatives is imposed. This is a result on the sum in (1). The separate four-loop integral has not been evaluated here.

## The contact and its closure

The interior contact has $5l+2$ vertices and $6l+1$ edges. For $l=4$ all vertices are classical. For $l=2$ the three possible insertions use one $-B$, the pair $J,K$, or three copies of $J$. The latter two use one power of $\lambda^3/u$ after extracting $u^2$. The unordered triple gives $1/3!$. At tree level the unordered double insertion of $-B$ gives $1/2$ and the two different mixed pairs give opposite signs. These are all terms by the [coefficient calculation](fifth.py).

Let $R(S)$ be the full local defect for interaction $S$. With the fifth-order action the first possible defect has degree twelve in the integer grading $\deg\lambda=2,\ \deg\hbar=3$. The [interior identity](scales.md) $R'_S R(S)=0$ at that degree is $Q_gR_6=0$. In particular the contribution of the four-loop graph family is included even when the two-loop insertion itself has nonzero differential.

The [strict reduction](fifth.md#density-and-potential) applies to all seven terms. In a loop, a scalar-potential vertex either is univalent or transfers its divergence to an exact shift of an adjacent potential. The shift annihilates every remaining variation. The remaining density legs are external and the second variation of the classical three-potential term leaves a field strength. Each undifferentiated classical vector insertion vanishes by the [heat composition test](wall/heat.md#relative-tests-in-the-wall-operation). Brackets of the corrections preserve these conditions on their external legs. Hence the projection to the strict fields is the sum of the strict contacts with the same coefficients.

## Matching the two higher primitives

Use the [auxiliary parameter](wall/branch.md) at unit coupling. At power $m$, determinant order $n$, vector count $h$ and form count $w$,
$$
 h+w=m+3\ \text{on inputs},\qquad h+w=m+4\ \text{on defects},
 \qquad 2n=m+w-1 .
$$
Keep $m\le12$ and $n\le11$ simultaneously. The omitted terms form an ideal for the polarized operations since trees add both indices and each loop adds three and one, respectively. At $n=9$ the retained defects have
$$
 \begin{array}{c|rrrrr}
 m&8&9&10&11&12\\
 h&1&3&5&7&9\\
 w&11&10&9&8&7
 \end{array}
$$
At $n=10$ they have
$$
 \begin{array}{c|rrrr}
 m&9&10&11&12\\
 h&1&3&5&7\\
 w&12&11&10&9
 \end{array}
$$
The [joint solution through eight](wall/full-eight.md) removes both lower defects. Recompute the ninth bulk and wall terms. The [tenth-order argument](wall/ten.md#reduction-to-the-eighth-wall-equation) solves the ninth bulk equation in full, cancels the free two-form part of the ninth wall class by a closed bulk change and lifts the two internal colour blocks together. Its [two projections](wall/paths/spin-nine/contact.md) include the oriented hexagon with an internal half-spinor. The [eleventh-order calculation](wall/eleven.md#the-eleven-current-projection-and-the-bulk-term) makes a closed change at ten with all induced terms, then solves
$$
 \begin{array}{c|rrr}
 n=11 & m=10&m=11&m=12\\\hline
 h&1&3&5\\
 w&13&12&11
 \end{array}
$$
for the same lower coefficients. The last column uses both the four-spinor contraction and the second wall contact.

Use the [bulk generator flows](wall/branch.md#changing-the-representative) after the wall comparison. Since $n\le m+1$ on inputs, the coefficients through $m=10$ are complete. Match $\lambda J,\lambda^2K,-uB$ and remove powers one, three and five by the [first six comparisons](wall/branch.md#the-first-six-powers). An even coefficient through twelve cannot involve two of the remaining odd powers, whose sum would be at least fourteen. Interior contacts have even loop number. Thus the odd powers do not enter (2).

Write $A'$ for the strict integrated cochains with positive vector jets and $B'$ for the subcomplex satisfying the ten constant two-form actions. The [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md) gives the two isomorphisms
$$
 H^{11}(B')_{35}\longrightarrow H^{11}(A')_{35},\qquad
 H^{13}(B')_{45}\longrightarrow H^{13}(A')_{45}.
$$
First use the [power-eight comparison](fifth.md#one-choice-of-the-lower-coefficients). Correct the previous Ward primitive by a Ward representative of the difference class and match the resulting $-\lambda u C$ by a generator at power eight. Retain its changes at **both** powers ten and twelve.

At power ten divide by the scalar coefficient of $\lambda^2 u$. Every component of $I_5$ up to $w=13$ is present at $n\le11$. The resulting primitive of $-R_5$ and a Ward primitive of this same $-R_5$ differ by a closed thirteen-input term. Use the second isomorphism to add a Ward representative of its class to the Ward primitive. Match the resulting $I_5$ by a power-ten generator, including the induced change at twelve. Keep the projection of this change through $n=11$. Neither matching assumes uniqueness. Lift the resulting $C,I_5$ in that order by the [density recursion](fifth.md#density-and-potential). This gives one full lower solution for (1).

Finally divide the power-twelve coefficient by the scalar coefficient of $u^2$ in that power. The retained $w$ are precisely $1,3,5,7,9,11$. The bulk equation gives the first six equations in (2). The [filtered translation comparison](wall/branch.md#translation-comparison-at-fixed-count) also gives the simultaneous ordinary polynomial equations.

## Eleven field strengths and the two final equations

The interaction has fifteen inputs. The derivative count includes extraction of $F$ from $\gamma$. The coupling exponents in the table are fixed by (1) and the extra $g$ in the quadratic substitution.
$$
 \begin{array}{c|rrrr|rr|rr}
 w&1&3&5&7&9&11&13&15\\
 h\text{ in }I_6&14&12&10&8&6&4&2&0\\
 h\text{ in }R_6&15&13&11&9&7&5&3&1\\
 n&6&7&8&9&10&11&12&13\\
 5n+h-w\text{ in }I_6&43&44&45&46&47&48&49&50\\
 \text{power of }g&2&3&4&5&6&7&8&9
 \end{array}
$$
In particular the matched four-vector input with eleven forms obeys
$$
             d_0(I_6)_{11}=-(R_6)_{11}-d_2(I_6)_9 .
$$
Its right side has five vector slots and ordinary vector degree ten. For each following count $w=13,15$ one has
$$
 \begin{aligned}
 d_0\big(-(R_6)_w-d_2(I_6)_{w-2}\big)
 &=d_2\big((R_6)_{w-2}+d_0(I_6)_{w-2}\big)\\
 &=-d_2^2(I_6)_{w-4}=0 .
 \end{aligned}
$$
We used $Q_1R_6=0$ and the preceding equation at the same lower choices. The ordinary vector degrees are $21-13=8$ and $21-15=6$ at principal weight $45=5\cdot9$. The [extension theorem](wall/extension.md) applies since $13\le9+6$ and $13-9$ is even. By [fixed-count translation](wall/branch.md#translation-comparison-at-fixed-count) take both primitives in $A'$. No vector remains at fifteen forms. This proves all of (2) simultaneously.

## Ten constant two-form equations

For a constant two-form $f$, let $D_f X=g(f\wedge F)^\sharp$, $D_f\gamma=-\iota_X f$, where the volume identifies a four-form with a vector by $\sharp$. Thus $D_f F=-\partial\iota_X f$. Each of $J,K,B,C,I_5$ in (1) satisfies $D_f=0$ in the strict integrated quotient. For the classical cubics their combined variation is a divergence times a quadratic vector coefficient. On an external divergence-free vector this is zero, and on an internal edge it transfers to a gradient variation of a potential. Every other variation preserves exact-shift invariance. The [two edge orientations](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions) cancel the Wick variation with opposite momenta, also in the four-loop contact. The [bivalent test](../curvature-coupling/fourth-order/#strict-reduction-and-translations) gives differentiated vectors. For two and four loops the remaining horizontal degrees at the marked composition are $5(13-1)=60$ and $5(25-1)=120$, respectively, equal to the dimension before removing the dilation. Thus the composed top forms vanish. It follows that $R_6$ is in $B'$ for all ten generator choices of $f$.

At unit coupling the [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md) with $n=16,D=11$ gives
$$
 H^{16}(B')_{55}\xrightarrow{\cong}H^{16}(A')_{55}
   \xleftarrow{\cong} H^{21}(E(5|10))_{45}.
$$
The image of the residual in the middle is zero by (2). Injectivity of the first map gives a **single** primitive $I_6$ in $B'$ for the same source. This step may change the strict primitive but leaves the lower interactions fixed.

## Restoring the coupling and all fields

Multiply the component on $w$ forms by $g^{2+(w-1)/2}$ as in the table. This is the power in each term of (1), including the explicit factor from reducing $\lambda^3$. The action $d_2$ on the previous component carries one extra $g$. For $D_f$ the action on $X$ at count $w$ and that on $F$ at count $w+2$ both have power $2+(w+1)/2$. At the two ends only one action can contribute and its coefficient vanishes at unit coupling. These are polynomial identities with no division by $g$, valid also at zero coupling.

Use $\rho=1-\nu$ and $X=\mu/\rho$ on the full fields. With $D_a$ denoting total differentiation and $a,b$ tangent slots, the relevant part of the differential is
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_g X^a=-X^bD_b X^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_gF=-\mathcal L_X F .
$$
Extend the strict primitive independently of the scalar potential. The full error $Q_gI_6+R_6$ is closed. By the strict reduction above it lies in the kernel of setting $\nu=D_aX^a=0$ and all their jets to zero. Its least possible arity is sixteen. At that arity only the linear differential $\nu\mapsto D_a X^a$ enters the consistency condition. The [integrated density resolution](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential) contracts the kernel. Subtract a kernel primitive and repeat at the next arity. All nonlinear terms raise arity. Each step uses finite-order differential polynomials. The leading primitive replaces a vector derivative by a density, preserving the listed vector counts and derivative counts for the correction when derivatives on densities are included. The only part of the differential increasing form count introduces a factor $g$, so regularity is preserved throughout.

This gives
$$
                         Q_gI_6+R_6=0
$$
on all fields, invariant under $\gamma\mapsto\gamma+\partial\phi$ for every scalar $\phi$. There is no linear correction. In the integer grading $\deg\lambda=2,\deg\hbar=3$ the local equation holds through degree twelve, and degree thirteen is absent by reflection. The [positive-scale construction](scales.md) therefore satisfies the renormalized master equation modulo degrees at least fourteen. The next coefficient is $\lambda u^2$.

Run the [grading replay](sixth.py) with
~~~sh
python3 -IB sixth.py | cmp - sixth.log
~~~
It checks every possible profile in the double truncation, the surviving insertions and the two tail degrees. The polynomial existence argument uses the linked cohomology calculations.
