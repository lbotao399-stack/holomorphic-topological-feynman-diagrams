# The third scalar exterior component through order thirteen

Suppose $7\le k\le13$ and the [calibrated strict interaction](uniform.md) solves the equations through $k-1$. Use the [relative varied representatives through order four](frame-insertion.md), retaining all induced changes. Then the order-$k$ physical restriction to the map-rank-four open vanishes at scalar exterior count three. This is conditional on existence of that prefix.

Only the [degree-seven frame component](mixed-low.md) enters. Use the single-generator normalization of the frame family and its rooted support lift as in [the double-frame calculation](mixed-uniform.md). For the generator of degree seven the first possible input is at order six, since $\Delta_7I_5=0$ by the [closed six-input test](frame-insertion.md#four-and-six-inputs). At order $i$ the integrated length is $2i-4\ge8$. Write $T_i=2i-3$. The ordinary input degree after restoring translations is $T_i+4$. The [absolute puncture](origin/frame.md) vanishes at this degree. For $T_i=9,11,13$ the three degrees are $13,15,17$, as in [the first two lifts](mixed-seven-input.md#passage-to-the-mixed-chart) and [the weight-26 computation](planar-chains.md). At degree nineteen only $T=4$ can occur, and every greater degree is absent. The surjectivity for inputs and injectivity for their outgoing equations therefore hold throughout.

After transfer at the fixed representative the scalar inputs have
$$
               S=5T_i,\qquad e=4T_i+4,\qquad n=2\bmod4 .
$$
The [rooted count filtration](mixed-contacts.md) shows that each transferred coefficient raises $n$ by at least one. Hence after removing the earlier count-two inputs, the next count-two input is closed for the undeformed scalar differential. Its class is zero by the following tests.

| $T_i$ | Vanishing of $H^2(C;4T_i+4)$ |
|---|---|
| $9$ | [Normalized Laurent test](mixed-insertion.md#two-exterior-letters) |
| $11,13,15$ | [Two-slot reductions and first cubic variation](mixed-seven-input.md#the-lower-scalar-inputs) |
| $17,19,21$ | [Three-slot residue calculation](mixed-cubic-slots.md) |

Subtract the full transferred differential of its exterior-one primitive, starting at the current order and retaining every induced term. The square on this positive-order primitive is zero through $k$ by the solved prefix. Omitting a new input at $k$ changes the defect by a scalar boundary. Iteration removes the count-two part at every order $i<k$, since $T_{k-1}\le21$. All inputs below $k$ now begin at count six. Thus the order-$k$ count-three term vanishes in scalar cohomology for this same prefix.
