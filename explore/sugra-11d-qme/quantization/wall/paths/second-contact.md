# The second derivative coefficient on a pure output

Use the [wall heat identity](../heat.md#the-two-identities) at the fixed lower solution through determinant order two. Denote by $d,T,T_2$ the coefficients of its first derivative on wall inputs at orders zero, one and two. Use the [formal orthogonal and Clifford contractions](spin-contact.md#why-the-identity-is-formal) at dimension sixteen with scalar spin trace dimension $128$. On an input with pure skew coefficient $P$ and two-spinor coefficient $Z$ put
$$
             \delta(P,Z)=(dP,d_S Z+\beta P).
$$
Write $T^{[0]}$ for the pure output of $T$ on a pair, and $T^{[0,2]}$ for both output coefficients on the insertion with all higher coefficients set to zero. Define $T_2^{[0]}$ in the same way. The identity of formal skew traces is
$$
         d T_2^{[0]}+T^{[0]}T^{[0,2]}+T_2^{[0]}\delta=0 .        \tag{1}
$$
None of these operations requires a choice of the degree-four spinor coefficient of the input.

## Which graphs can consume spinors?

With pure external arguments the internal spinor subgraph has even valence at every vertex. Each component contains a cycle, and valence at least four at one vertex requires at least two cycles in its component. This follows by summing valence minus two. In particular a tree has no internal spinor edges.

At two loops with all other inputs of order zero the [time-row count](../heat.md#the-common-lower-face) has $c=b$, one internal potential per bulk vertex. All ten time rows are complex, and $e=11$. A bridge is absent from every cycle row. Two cycles meeting just at one vertex give two independent time dilations since the conservation solution in each cycle depends only on its own ratios. Neither configuration can reach rank ten. In a connected graph without bridges every nontrivial component on bulk vertices must meet the wall at least twice, and with $b'$ such vertices it needs at least $b'+1$ bulk edges. Thus $c=b$ excludes all bulk vertices when a wall insertion is present. The only remaining graph is a theta with two trivalent vertices and eight bivalent ones. In particular a four-spinor insertion is impossible. The same argument applies with two marked wall vertices.

At order two with just one loop, the positive-order background vertex is in the bulk. An all-open cycle cannot occur. The complex rows would depend just on its ratios and the remaining real rows just on the bulk-edge ratios, giving two independent dilations. If there are no real rows all bulk edges are bridges, also impossible. In the other case the open subgraph is a forest. Thus this operation sees only $P$ on a pure output. At tree order the same is true.

This proves the assertion on the spinor coefficients of $T_2^{[0]}$. The [order-one observation](spin-contact.md) for $T^{[0]}$ follows already from the cycle count. In a pure-output theta the spinor edges, when present, form a single cycle. Hence choosing the scalar spin trace gives reflection averaging for a formal input built from metric and Clifford contractions. A four-spinor insertion in the intermediate coefficient of $T^{[0,2]}$ can affect its two-spinor output. The zero higher coefficients in its definition matter.

## The Hessian terms

Use the variable orthogonal dimension $N$ through large multiples of eight, with an independent chiral spinor sector as in the [first-order proof](spin-contact.md#why-the-identity-is-formal). Extend the order-two wall input by the same metric and Lie-word formula. This exists by the [colour comparison](../current.md#relative-colour-calculation) since its length is seven. Fix a bracketing of each word. The bulk inputs are unchanged.

Differentiate $\mathcal F'\mathcal F=0$ in the direction of the insertion with coefficients $(P,Z)$, and take the pure output at relative order two. The composition term is the left side of (1). In the Hessian term one argument is the insertion, the other a lower defect.

* At order zero the only possible defect is the four-spinor Jacobi tensor. An order-two graph on pure output cannot consume it by the preceding valence argument.
* At order one the remaining operation has order one. Only the coefficients with zero or two spinors of the defect can enter. The interior defect vanishes. The wall defect at order one has length six. Its pure part specializes to zero formally by the [initial wheel](../initial.md#order-one). Its two-spinor part has at most four skew letters. There is no closed spinor trace in its open wheel with two external spinors, since the two spinor ends on the cycle must be joined by an open path. Thus this part uses just Clifford multiplication and metric tensors.
* At order two the Hessian has order zero, so only the pure part of the defect is needed. The pure wall coefficient has at most eight skew arguments, with at most one spinor cycle. Its scalar-trace specialization is its actual reflection average. Any bulk defect here vanishes by the fixed solution.

To justify the middle specialization, with $q\le4$ skew letters an exterior Clifford component has $2m\le 2q\le8$ ends. At $2m<8$ it injects into chiral endomorphisms. At $2m=8$ the chiral action retains one Hodge summand. A metric tensor vanishing in that summand on every skew input also vanishes in the other, by reflecting the inputs. Before the chiral restriction the metric tensors are independent since $2q+2m\le16$. Consequently actual vanishing of the order-one defect at sixteen implies formal vanishing of this entire two-spinor coefficient.

For fixed arity the ordinary tensor identities at large $N$ give identities of the formal contractions, polynomial in $N$ and $2^{N/2-1}$. This uses the independence and exponential separation in the first-order proof. Specializing to $(16,128)$ kills the indicated Hessian terms. The pure coefficient in the last case uses independence through eight skew letters. This proves (1).

In particular if $\delta(P,Z)=0$ and a formal pair $J$ satisfies
$$
                      \delta J=-T^{[0,2]}(P,Z),
$$
then $T^{[0]}J+T_2^{[0]}(P,Z)$ is formally closed, by (1) and the [first-order identity](spin-contact.md). An actual order-nine equation includes the two-spinor output of $T$ on the four-spinor coefficient of the order-eight defect. The displayed sufficient condition on $J$ does not follow just by truncating that equation.
