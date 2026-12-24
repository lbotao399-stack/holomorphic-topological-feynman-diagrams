# The direct second contact and the tenth pure coefficient

Use the [eleventh identity](../../eleven-nine.md) after the [single-mark descent](one-mark-descent.md). Write $P,Z$ for the ninth pure and two-spinor coefficients, $Z'$ for the latter with the spin metric completion of $P$ subtracted, $J_0,J_2$ for the tenth pair and $V=T^{[0]}(P,Z)$ for the first pure contact. Use $\pi_j$ for exactly $j$ cyclic Lie-degree-two factors. The counts $s,r$ refer to the two-form $D$ and the fourth trace $C_4$. The counts $b,c$ refer to the exterior triple and quintuple of $Z'$.

## Direct contact

In vector degree $h$ the old letters satisfy
$$
 \begin{aligned}
 P:&\quad h+2s+4r=22,\quad h\ge6,\quad r\ge1,\quad r\ge2\ \text{if }h=6,\\
 Z':&\quad h+2s+4r+3b+5c=20,\quad h\ge5,\quad
          b+c\ \text{odd},\quad c\le1 .
 \end{aligned}
$$
At five vectors $Z'$ has a single path and $r\ge1$ by the [five-vector calculation](multi-five.md) and the descent. At seven the triple product with a fourth trace has been [removed](all-source.md#the-input-after-metric-completion). Allow every other three-path term in this test.

The [tree and the open forest](../theta-contact.md#the-projected-order-eight-representatives) retain a cyclic degree-four factor in the pure output. Neither can consume a spinor pair. The [only remaining two-loop graph](../second-contact.md#which-graphs-can-consume-spinors) is a theta. Its output has at least the vector degree of the mark. Use $h\le9$ and the [two-arm calculation](../theta-contact.md#the-two-spinor-arms), which permits at most three nonempty cycles in the scalar spin trace when the two endpoints are single skew labels.

* On $P$ an all-skew theta gives at most $s+r+2\le8$ cycles. Two spin arms require a bivalent mark on the skew arm. Cutting different factors leaves $s+r-2$ spectators, and the two remaining segments give the endpoint labels of the spin trace. For two cuts on one fourth trace, it must be the only one. Joining the two endpoint indices through the cut can split at most one of the spin cycles. This gives $s+4\le9$.
* On the spin metric completion of $P$, both spinor flags are internal. The only remaining flag must cut the unique fourth trace. There are $s-1$ old metric slots. Without any restriction on derivatives on the spinors, the scalar spin trace has at most nine skew matrices including the ordinary endpoint, hence gives at most four cycles.
* On $Z'$ put $n=b+c$. In this range $n=1,3$. A bivalent mark must have $r=0$ and gives at most $s+\lfloor(n+7)/2\rfloor$. If the trivalent mark cuts a current, only $s+r-1$ spectators remain. A single path gives at most three further cycles, and three paths give at most $\lfloor(3+1+8)/2\rfloor=6$. If instead it cuts the only path, there are at most $s+4$ cycles as in the same-factor cut. For three paths, cutting one of length $p$ leaves two intact skew labels and $p-1$ loose letters, giving at most $s+\lfloor(2+p-1+8)/2\rfloor$. In both path cuts $r=0$.

The [enumeration](ten-pure.log) gives maximum nine. At that value a bivalent single path would have to pair with precisely one other letter, producing a symmetric fourth trace. The only remaining candidates for nine are the same-factor cut of $P$ at $(h,s,r)=(8,5,1)$ and the cut triple of $Z'$ at $(7,5,0)$. In particular
$$
                 \pi_{10}T_2^{[0]}(P,Z)=0\qquad(h\le9).
$$
No assertion about cancellation of the two nine-cycle candidates is used.

## The inhomogeneous term

The [first tree](../../inserted.md#three-operations) gives at most $s+r+2$ cycles. Each gravitational replacement loses a metric factor. The curvature tree adds none. A pure skew hexagon gives at most $s+r+1$. The spin metric term of $P$ gives at most $s+r-1+\lfloor5/2\rfloor$. With $v$ scalar transports in the loop on $Z'$ the upper bound is
$$
                     s+r+\left\lfloor\frac{b+c+5-v}{2}\right\rfloor .
$$
These bounds hold before any vector cutoff. In particular $V$ has at most eight cycles. All equality cases are
$$
 \begin{array}{c|rrr|rrr}
        & h&s&r & h_{\mathrm{out}}&s_{\mathrm{out}}&r_{\mathrm{out}}\\\hline
 \text{tree on }P&6&4&2&5&6&2\\
 \text{loop on }Z'&5&4&1&5&6&2\\
 \text{tree on }P&8&5&1&7&7&1\\
 \text{loop on }Z'&7&5&0&7&7&1
 \end{array}
$$
For both loops $b=1,c=v=0$. The [circle formula](README.md#the-first-spinor-loop) gives five first derivatives. Equality pairs the single triple with one of them and pairs the other four among themselves. Cyclicity and the exterior signs give the full fourth trace and two metric two-forms with their jet substitutions. In particular the eight-cycle part $V_8$ is in the free current subcomplex itself. Here the subscript on $V_8$ counts cycles. In this notation
$$
                    \pi_j V=0\qquad (j\ge8)
$$
as a cochain. In particular the earlier eight-current projection can be taken with zero contact primitive for these representatives.

## The closed adjustment

Use $dJ_0=-V$ through eleven vectors. At $j\ge8$ the last possible equation in the metric projection is at $h=25-2j\le9$. The [free-current comparison](../../projection.md#returning-to-the-bulk) and the [closed adjustment](next-projection.md#pure-part-of-the-tenth-defect) remove $\pi_jJ_0$ for $j\ge9$ as before. Apply the same argument now at $j=8$. The new closed term has eight vectors and eight two-forms.

For the [inverse gravitational substitution](../../full-seven.md#a-closed-change-of-the-bulk-input), replace each metric slot by the bulk field strength plus $\tfrac12\operatorname{tr}(\partial JX\wedge\partial JX)$, where $JX$ is the vector Jacobian. Keep the sign cancelling the metric term. With $i$ replacements on $j$ slots the vector count, form count and auxiliary power are
$$
               h=24-2j+2i,\qquad w=j-i,\qquad m=21-j+i .
$$
All terms have $m+w=21$. They are separately closed under $d_0$ since the gravitational term transforms as a closed two-form. The changes at $j=8$ start at power thirteen. They leave $R_{10}$ and $R_{11,1},R_{11,3},R_{11,5}$ fixed. For the signed change of the interaction at ten, write $\Delta I_{10,h}$ for its component on $h$ vectors. Through nine vectors the induced changes of the bulk defect at eleven are precisely
$$
         \Delta R_{11,7}=d_2\Delta I_{10,8},\qquad
         \Delta R_{11,9}=d_2\Delta I_{10,10}.
$$
Here $d_2$ substitutes two field strengths for one vector. Indeed the curvature tree increases vector count by three and the one-loop bulk insertion vanishes by reflection. The two displayed terms have $(h,w,m)=(7,10,13),(9,9,14)$. Recompute the entire wall defect at eleven as well, with the spin metric partners and the first contact of each tenth wall change. In all projected equations below $R_{11}$ includes these changes.

## The coupled cut

At eight or more cycles put the rest of $J_0$ in $D,C_4$ representatives. To justify this when the equation is inhomogeneous, take the quotient by these representatives first. The right side $-V_8$ vanishes there. At each fixed vector count the quotient is acyclic by the [cyclic and translation comparison](../../current.md#relative-colour-calculation). Single higher cyclic degrees have zero gauge cohomology in dimension five, and the surviving degree-two and degree-four hooks are the two closed currents. The finite vector filtration therefore supplies a boundary. Use its full pair differential, including $\beta$ on the primitive. At nine or more cycles the source is zero to begin with. The current representatives have $h+2s+4r=24$.

At zero vectors the [Darboux test](../spin-nine/contact.md#pure-currents) requires row $6-r$ of $(s-i,s-i,i,i,0)$ for some $0\le2i\le s$ to reach $10-r$. For $r=1,2,3,4$ the maxima are $0,4,3,4$ against $9,8,7,6$. At two vectors the case $(s,r)=(9,1)$ is homogeneous and removable by the [integrated four-form test](../marked-scaling.md#integrated-assertion) with translation weight $50+5h$ and base weight at least $100-10=90$. Terms with several fourth traces require a cut of two different factors, giving at most $s+r-1<10$ cycles. A tree retains a fourth trace. A skew loop below eight cycles also misses the projection.

The only pure contact that can reach ten therefore cuts the same fourth trace twice at $(h,s,r)=(4,8,1)$. In the spinor equation put back the metric completions of all retained terms of $J_0$ at eight or more cycles. If $J_0^{(1)}$ denotes the corresponding part with one spin metric slot, then
$$
              d_S J_0^{(1)}=-\beta_D J_{0,\ge8}-V_8^{(1)} .
$$
Here $\beta_D$ acts only on the metric slots. The last term retains a fourth trace. Subtract $J_0^{(1)}$ from $J_2$. Its pure contact also retains a fourth trace. At fewer than eight cycles the bracket has $L=2a+m+l\le13$ after moving all derivatives off the whole bracket, with $a$ the remaining cycle count, $2m$ the Clifford degree and $l$ the relative spinor order. Above this range and without an intact fourth trace the pure source $-\beta_4 J_0$ is precisely a single exterior triple with
$$
                      (h,s,L)=(4,8,17),\ (6,7,15).
$$
The latter coefficient need not be transport closed. Its source at seven vectors comes from $V_8$. Both terms are retained.

Run `python3 -IB ten-pure.py | cmp - ten-pure.log`.
