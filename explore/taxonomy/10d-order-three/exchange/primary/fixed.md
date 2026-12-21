# An obstruction group when the disk maps are prescribed

At genus zero let $h$ count occupied traces and let $n$ count primary closed inputs. In the positive-jet calculation use $Q=d_{\rm CE}+\delta$, where $\delta$ replaces a closed coefficient of rank $k$ by its nonzero first-disk multiple of $\Phi_{5-k}$ for $0\le k\le4$. Work in formal traces at zero superdimension. The [sphere and disk calculation](sphere.md) supplies a tree solution. Prescribing **all** those disks before solving the remaining equations changes the cohomology problem. For $h+n=4$ there is already a nonzero obstruction group in the subcomplex $h\ge2$, at the physical grading. This is a group calculation. The value of an actual sum of contacts in that group is a separate question.

## An explicit one-trace variation

For a divergence-free primary $\mu$ retain the total even polyvector parity, including its coefficients. Use four labels $0,1,2,3$, with conserving incoming momenta $q_i$. For $i\ne j$ let $\Delta_{ij}$ contract a vector of polyvector $i$ against $q_j$. Equivalently it is the odd operator $q_{j,a}(\partial/\partial\eta^{(i)})^a$ with the derivative in the dual slot. Distinct copies of the exterior variables are used before multiplying and extracting the common top coefficient. The operators anticommute. The diagonal entries vanish by divergence, the row sums by momentum conservation, and the column sums by the top extraction of a total odd derivative.

Consider the product of exterior operators
$$
 \sum_{\substack{(i,j,k)\text{ a permutation}\\\text{of }(0,1,2)}}
             \Delta_{ij}\Delta_{ik}\Delta_{ji}.                           \tag{1}
$$
Act on the four inputs, use top extraction, and in the distinguished last slot use $\delta\mu$ instead of $\mu$. Denote the resulting integrated one-trace cochain by $Y$. Only total polyvector rank eight contributes because the three contractions leave five vectors. If the distinguished slot has rank $5-r$, its trace has length $r$. In terms of the ranks $k_0,k_1,k_2$ of the other slots,
$$
 r+\sum_{\substack{0\le i\le2\\\text{closed slots}}}(4-k_i)=9,\qquad
 3+r+\sum_{\substack{0\le i\le2\\\text{closed slots}}}(5-k_i)=15 .
$$
These are the degree and shifted derivative count of the genus-zero correction at string order three (exponent two). The total syzygy order is twelve. Even the negative-transpose grading, acting by $(-1)^r$ on the trace and by $(-1)^{5-k_i}$ on closed coefficients, is positive here. Every open input is differentiated.

Before replacing the distinguished input, the full four-input symmetrization of (1) is zero. Indeed for fixed $i,j$ the remaining $k$ sum gives $-\Delta_{ij}$ by the row relation. The repeated odd factor makes zero. But (1) itself is nonzero. Use coordinate covectors $e^i$ and their dual vectors $e_i$ in the fixed ordered volume frame. A conserving test is
$$
 \begin{aligned}
 (q_0,q_1,q_2,q_3)&=(e^1,e^2,e^3,-e^1-e^2-e^3),\\
 (x_0,x_1,x_2,x_3)&=(e_2\wedge e_3\wedge e_4\wedge e_5,
    e_1\wedge e_3,e_1\wedge e_2,1).
 \end{aligned}
$$
All inputs obey divergence. Wedge the five top-extraction rows followed by the three ordered contraction rows on these eight vectors. The sum of the resulting determinants is $-6$. This fixes one common orientation for the test.

## Why the two-trace image cannot be removed

At nonzero $q_i$ the coefficient modules of the $\Phi_r$ are exactly the modules of the corresponding divergence-free primaries, with parity reversed and the stated nonzero disk factors. Thus replacing a primary by $\delta\mu$ gives a faithful distinguished trace slot on this open. Equivalently the symbols $p_1\wedge\cdots\wedge p_r$ with $\sum_{\substack{\ell=1,\ldots,r\\\text{trace slots}}}p_\ell=q_i$ span $q_i\wedge\Lambda^{r-1}$, the closed forms at $q_i$. For two such slots use independent even diagonal projectors on their open inputs. The [diagonal trace test](../zeta.md#which-closed-terms-can-survive) applies since the syzygy order is twelve, or one can directly specialize to the indicated conserving waves.

The cochain $Y$ is $d_{\rm CE}$-closed since every trace is a first-derivative current or its total derivative. In marked-slot coordinates $\delta Y$ is the alternating difference between putting the distinction at either of two labelled slots. Indeed the two copies of $\delta\mu$ have odd total parity while all other polyvector inputs are even. If every such difference vanished, (1) would be fully symmetric because it is already symmetric in its first three inputs. In the determinant order above the four values for marked slots $0,1,2,3$ are $2,2,2,-6$. In particular the slot-$0$ value minus the slot-$3$ value is $8$. The corresponding current factors have lengths one and five. Use $p=q_0$ on the first projector and $e^2,e^1,e^4,e^5,q_3-e^2-e^1-e^4-e^5$ on the second. The latter determinant is one. The two disk multipliers are nonzero. Hence $\delta Y$ has a nonzero diagonal two-trace coefficient, so cannot be a $d_{\rm CE}$ boundary.

In the complete complex $\delta Y=Q Y$. But $\delta Y$ starts at $h=2$. Any preimage in $h\ge2$ must give its two-trace term by $d_{\rm CE}$ alone since $\delta$ increases $h$. The preceding calculation excludes such a preimage. Thus a general contraction of the complete complex does not give a contraction preserving prescribed one-boundary data.

Run `python3 -IB fixed.py | cmp - fixed.log` with SymPy. Besides the displayed test, the replay calculates the dimension of the edge quotient as five. Its third exterior power has three invariants under the permutations fixing one input and one invariant under all permutations.

Independent AI calculation by Codex m5_sign_audit, 2026-12-21.
