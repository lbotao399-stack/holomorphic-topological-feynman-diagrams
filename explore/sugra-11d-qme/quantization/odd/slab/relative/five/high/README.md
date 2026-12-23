# Degree five with four or five distinguished vectors

Use the [relative symbol](../../) at $d=5$ with vector count $h=7,8,9$. Write $k$ for half the difference of the two potential momenta, $u,v$ for their polarizations and $v_i$ for a vector polarization. A distinguished slot carries $k(v_i)$. Test a column with $r$ distinguished slots on waves having precisely $r$ nonzero values of $k(v_i)$, as in the [previous degree](../../six/). The degree-five potential tensor is alternating in $u,v$.

For [four slots](four.cpp) put the remaining $k$ and both potentials in a single determinant. For [five slots](five.cpp) choose three different vector slots and sum the six signed permutations of $k,u,v$ paired with them. Pair $k$ with four more distinct vectors. Both prescriptions satisfy the two leading gradient relations identically. In the second calculation regroup the distinguished slots separately in each summand, keeping the permutation sign, before alternating equal vector orders. The full bracket respects the minimum distinguished count. A test on the diagonal thus supplies a rank lower bound in the same filtration.

Run `python3 -IB replay.py | cmp - verify.log` here. The [trial counts](d5) and [alternating triple budgets](goals) choose sample sizes only. The [stage calculation](../../six/three/) propagates the earlier kernel rows for the four-slot outgoing map. Over $\mathbb F_{17}$ the [rank witnesses](verify.log) give
$$
 \begin{aligned}
 r=4:\quad &4747+(6711+10899+10455+5405+1296)=39513,\\
 r=5:\quad &3+168=171 .
 \end{aligned}
$$
These lower bounds use no dimension assumption on the individual distinguished quotients. The [separate character calculation](../#dimensions-on-the-filtration) proves that they exhaust both middle dimensions.
