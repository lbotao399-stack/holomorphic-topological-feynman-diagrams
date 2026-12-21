# Fifth-order local equation for the exceptional pair

Fix the [fourth-order solution](ward4.md) with the two primary closed fields on flat $\mathbb C^5$. At order five the integrated local master equation admits a solution at all momenta. The interaction is unique modulo $Q_0+\delta$ for the prescribed lower terms in the exchange-invariant positive gauge complex. One may keep the nine-trivector term of the [interval response](../../sugra-11d-qme/walls/chains.md#coefficients),
$$
                   [T^4]\, (f_P,f_R)=\frac{1}{11975040}(1,1023).
$$
The [gravitational quintic](measure.md) with one trivector and four vectors is forced in the mixed representative chosen at order three.

## Two integrated differentials

At weight twenty-five use the [comparison through length fourteen](fifth.md), including the [two-row projection](pair104.md). The [current reduction](columns.md#passing-to-the-integrated-equation) leaves the even two-form $R=D_1-D_2$ and the shifted odd four-form $M=B_\mu-(\tau/\lambda)b\wedge P$. Their variations are $\delta R=0$, $\delta M=3\tau R\wedge R$, with $\tau\ne0$. The exchange projection keeps even numbers of $R$. By the [hook and exterior-degree calculation](ward4.md#reduction-to-six-currents) one obtains the following [multiplicities](current5.log). These powers count fields including their jets.

| Length | Fields | Exterior degrees zero through five | Integrated |
|---:|---|---|---:|
| 13 | $R^2 M^3$ | $81,293,468,387,160,26$ | 3 |
| 14 | $R^4 M^2$ | $890,2168,2380,1422,446,56$ | 70 |
| 15 | $R^6 M$ | $1879,3669,3158,1475,379,45$ | 227 |
| 15 | $M^5$ | $7,9,5,1,1,1$ | 2 |

The last two rows refer to the current complex only. An additional colour summand at length fifteen is immaterial because the comparison on cochains is injective there. No image from length fourteen uses $M^5$.

In [the rank test](current5.py) give all the inputs momenta $p_i$, labelling the two-forms first from zero. Write $R_i=p_i\wedge v_i$ and $M_j=\iota_{X_j}\Omega$ for the volume form $\Omega$ and $p_j(X_j)=0$. Use $\operatorname{vol}$ for the coefficient of a wedge in $\Omega$. Symmetrize the two-forms and alternate the four-forms without division. For a row of nine digits use them as momentum labels $i_1,\ldots,i_9$. The first three [rows](current5.txt) give the symbols
$$
 \operatorname{vol}(R_0 p_{i_1}p_{i_2}p_{i_3})
 \operatorname{vol}(R_1 p_{i_4}p_{i_5}p_{i_6})
 p_{i_7}(X_2)p_{i_8}(X_3)p_{i_9}(X_4).
$$
The other 66 rows give
$$
 \operatorname{vol}(R_0 R_3 p_{i_1})
 \operatorname{vol}(R_1 p_{i_2}p_{i_3}p_{i_4})
 \operatorname{vol}(R_2 p_{i_5}p_{i_6}p_{i_7})
 p_{i_8}(X_4)p_{i_9}(X_5).
$$
Use one further column with an interior product,
$$
 \operatorname{vol}(R_0(\iota_{X_4}R_3)p_4p_1)
 \operatorname{vol}(R_1p_4p_5p_2)
 \operatorname{vol}(R_2p_5p_1p_0)\,p_1(X_5).
$$
The interior product in this expression is $p_3(X_4)v_3-v_3(X_4)p_3$. Each column has nine derivatives in addition to the intrinsic weight sixteen.

Replace the first four-form in the alternating list by the wedge of two new two-forms with their summed momentum. Moving this insertion through the other odd slots gives precisely the Leibniz sign. Permute the enlarged two-form list, using one order of the new pair since its two orders give equal terms. The common factor $3\tau$ and common polarization factors do not affect rank. This gives $4!\,3!/2=72$ and $6!\,2!/2=720$ assignments. Each test imposes total momentum zero and transversality. A nonzero minor thus holds in the integrated space.

The [two determinants](current5.log) of sizes $3,67$ are respectively $657,297$ modulo $1009$. A separate [exterior calculation](review/degree5/) uses the four-forms directly. Its [determinants](review/degree5/check.log) are $709,99$ modulo $1031$ and the combined middle basis has determinant $336$ on a third set of conserved waves. All are reductions of integer tests. Since $\delta^2=0$,
$$
 \begin{aligned}
  3&\le \operatorname{rank}(\delta|_{R^2 M^3})\le3,\\
  67&\le\operatorname{rank}(\delta|_{R^4 M^2})\le70-3=67,\\
  H^{13}&=0,\qquad \dim H^{14}=70-67-3=0 .
 \end{aligned}
$$

## The actual graph sum

The [edge count and integrated identity](third.md#the-three-loop-obstruction) use only $m_i\le2n_i$ for the number $m_i$ of closed fields of each interaction of order $n_i$, with $m_i>n_i$ possible only from order two onwards. These bounds still hold here. Every positive-loop term uses strictly lower orders. The full order-five contact at length fourteen is closed under $Q_0+\delta$. Its gauge slots are positive by the same zero-momentum test and the weight bound $25>5$. Thus $H^{14}=0$ supplies a primitive of its negative, and $H^{13}=0$ removes the ambiguity modulo boundaries. This argument determines the obstruction without enumerating the full thirteen-letter vertex.

To preserve the indicated four-gauge interval term, include it before solving. The [endpoint identity](../../sugra-11d-qme/walls/ward.md) cancels every contact of count at most six, where the count is one per gauge field, two per vector and zero per trivector. The remaining contact has at most seven closed fields. Filter by closed-field number with this upper bound. The [comparison for the gauge differential](fifth.md#the-two-row-piece-after-integration) works for each fixed number. The extra colour pieces have zero cohomology through length fourteen separately. In the free variables before the current shift each count is even. Hence a length-fourteen representative has at most six closed fields. Its unrestricted primitive can be truncated to at most seven since $\delta$ lowers the closed number by exactly one. The resulting local correction has length thirteen and count at least six, as required.

The same argument fixes the [curvature coefficient from two gauge waves and four vector waves](measure.md) in the strict interval transfer. The six-vector equation then follows by the six-field factorization. It is one projection at order seven.

Run `./replay.sh` here. The two-row and character calculations are by the independent Codex reviewers m5_sign_audit and bulk_four. The latter also supplied the second current-rank test.
