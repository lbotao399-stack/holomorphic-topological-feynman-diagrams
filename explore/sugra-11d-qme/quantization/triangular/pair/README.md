# Two horizontal perturbations with the same transverse function

In the [fourth-order current](../) replace the first-order variation by
$$
 X=X_{(2)}(x)+X_{(3)}(y)+\epsilon_1 f(y)Z_1(x)+\epsilon_2 f(y)Z_2(x),
 \qquad \epsilon_1^2=\epsilon_2^2=0 .
$$
The parameters commute. Keep all terms through $\epsilon_1\epsilon_2$. **The one-form component is still exact with a field-strength primitive.** The result includes every common transverse function and every pair of planar Hamiltonians. For independent transverse functions it computes their symmetric projection. The [alternating transverse projection](../both/) completes the calculation for independent functions.

## Reduction after solving at one mark

As before, absorb the value of each function at the marked point into the unmarked planar field. Filter cochains by the minimum number of jets with transverse derivatives of a horizontal field. Extend the previously obtained bivector to the current jet algebra and subtract the full differential of its field-strength coupling. The difference has at least two marked slots. Its divergence is zero because the primitive current is taken as the full divergence of the bivector.

At two marks the remaining terms have exactly two marked slots. Bracketing marked inputs consumes one mark and would act on a coefficient with fewer marks. The action of a marked vector on the output also uses such a coefficient. Both are absent from the induced differential. Thus on each mark the planar fields act on its Hamiltonian and the transverse fields act on its function. Total derivatives also act diagonally.

Alternation in the two vector inputs splits into an alternating planar pair with symmetric transverse functions and a symmetric planar pair with alternating transverse functions. These projections commute with the induced differential and the divergence. Equal transverse functions test precisely the first projection, by polarization over characteristic zero.

## The alternating planar pair

Use $A_i$ for the same planar cochains with exterior output of degree $i$ and Euler weight $8-i$, now with two alternating marked Hamiltonians. The [planar calculation](planar.py) orders the marked letters after the unmarked letters. For an ordinary slot in position $j$ starting at zero, the bracket with a mark has sign $(-1)^{j+1}$ on returning the result to that mark's position, before reordering the marked pair. Lowering from charge two higher is injective modulo both primes. Since the bracket commutes with lowering, only the quotient basis in the source is needed.

| Weight | First arity | Dimensions | Outgoing chain ranks |
|---|---:|---|---|
| 6 | 2 | 1,9,37,59,34,5 | 0,1,8,29,29,5 |
| 7 | 2 | 1,23,113,196,143,43,4 | 0,1,22,91,104,39,4 |
| 8 | 3 | 15,84,164,152,68,11 | 0,15,69,95,57,11 |

The only surviving groups are in degree five at weights six and seven. Their dimensions are $59-29-29=1$ and $196-91-104=1$ by the adjacent ranks and Euler characteristic. As in the one-mark calculation the derivative in the first planar axis maps charge one to zero on chains and commutes with lowering. Combining it modulo scalar boundaries with the current boundary in degree five gives rank 92, one greater than 91. Hence the planar curl again induces an isomorphism and the image of planar divergence is acyclic.

## The symmetric transverse pair

For $B_0$ use two symmetric function marks of positive degrees $s,t$ with $s\le t$. The ordinary transverse vectors have Euler degrees summing to $12-s-t$. For $s<t$ take the tensor product of the two homogeneous functions, and for $s=t$ its symmetric square. Apply [Weyl alternation](transverse_pair.py) at the determinant character $\det_3^{-4}$ on the input chains.

The [bracket calculation](pair.cpp) uses the same four momentum determinants, ordinary polarizations and divided powers as at one mark. Symmetrize the two functions when their degrees agree. The action of a field of Euler degree $h$ on either function raises its degree by $h$ on chains. Reorder these two degrees without a sign. The [ranks](verify.log) at 127 and 257 give
$$
 B_0^5\longrightarrow B_0^6\longrightarrow B_0^7,
 \qquad
 2689\xrightarrow{1578}2670\xrightarrow{1092}1468,
 \qquad
 H^6(B_0)=0.
$$
Both successive products vanish on all $2689\cdot1504$ evaluations. In particular the only candidate for degree eleven, $H^5(A_1)\otimes H^6(B_0)$, vanishes. The [divergence and bivector argument](../#returning-to-field-strengths) now applies on the symmetric function projection. Exchange of the two function slots preserves the transverse Koszul resolution, and exchange of the two Hamiltonians preserves the planar one. Thus both projections are direct summands through the full argument.

Run `sh replay.sh | cmp - verify.log` here after the [one-mark replay](../).
