# The fourth-order obstruction vanishes by a fifth-order identity

Fix the [third-order solution](third.md) on the flat fivefold for the two exceptional factors and the vector and trivector primaries. In the exchange-invariant positive local complex the order-four master equation has a solution, unique modulo the leading differential. One can keep the term of degree seven in the trivector from the [eleven-dimensional interval](../../sugra-11d-qme/walls/chains.md#coefficients). In the notation of that calculation its coefficients are
$$
                    [T^3]\, (f_P,f_R)=-\frac{1}{302400}(1,255).
$$
The obstruction space has dimension four. The quadratic identity at the **next** order sets all four coefficients of the actual graph sum to zero. This does not solve the order-five equation.

## Reduction to six currents

At order four the interaction has length eleven, the contact length twelve and both have weight twenty. The [graph count and positivity proof](third.md#the-three-loop-obstruction) applies unchanged at this weight. In particular, at fixed order each loop uses lower vertices and the tree variation of the new vertex is $Q_0+\delta$. Here $Q_0 A=A^2$ and $\delta$ sews the first disks to closed slots. The full order-four contact is closed by the integrated quadratic identity.

The [colour comparison through thirteen gauge slots](fourth.md) applies to the kernel at length twelve and to the ambiguity at length eleven. Use the [current shift](columns.md#passing-to-the-integrated-equation) with the same nonzero disk coefficients $\lambda,\tau$. After contracting the sum $P=D_1+D_2$ and the two-form $b=B_\eta$, the remaining even two-form $R=D_1-D_2$ and odd four-form $M=B_\mu-(\tau/\lambda)b\wedge P$ satisfy
$$
              \delta R=0,\qquad \delta M=3\tau R\wedge R .
$$
Both forms are closed. Exchange requires even multiplicity of $R$.

For a closed form of degree $r$ with $k$ derivatives the hook is $(k+1,1^{r-1})$. At prescribed weight of the five diagonal entries, with $s$ nonzero entries, its multiplicity is $\binom{s-1}{r-1}$. Choose the entries below the first box among the distinct labels other than the minimum. Only $k\le3$ enters the fourth determinant power. [The replay](current4.py) takes symmetric powers for $R$ and exterior powers for $M$ by Newton's recurrence. It extracts highest weights by the Weyl denominator and pairs complementary shapes in the five-by-four rectangle, inserting a vertical strip for the exterior degree of the total derivative resolution. The [syzygy bound](columns.md#passing-to-the-integrated-equation) eliminates positive homology there. The alternating sums of the [six columns](current4.log) give the integrated dimensions.

| Length | Fields | Terms at exterior degrees zero through five | Integrated |
|---:|---|---|---:|
| 11 | $R^4M$ | $33,106,149,112,44,7$ | 1 |
| 12 | $R^6$ | $48,104,102,56,18,3$ | 5 |
| 12 | $M^4$ | $3,4,1,1,1,0$ | 0 |

Here the powers count fields, with derivatives distributed over them. In particular all length-twelve terms are closed.

For six two-form waves $R_i=p_i\wedge v_i$ with momenta $p_i$ and covectors $v_i$, number the slots from zero. Use $\operatorname{vol}$ for the coefficient of a wedge in the chosen volume form. Products inside it are wedges. Symmetrize each expression over all $6!$ permutations of the slots, without dividing. Take four columns of the form
$$
 \operatorname{vol}(R_0R_1p_x)\operatorname{vol}(R_2R_3p_y)
 \operatorname{vol}(R_4p_{j_1}p_{j_2}p_{j_3})
 \operatorname{vol}(R_5p_{k_1}p_{k_2}p_{k_3})
$$
with the following rows of labels in order $x,y,j_1,j_2,j_3,k_1,k_2,k_3$,
$$
 \begin{pmatrix}
 2&0&2&3&5&0&2&3\\
 2&0&0&1&3&1&2&4\\
 4&5&1&2&5&0&1&3\\
 5&1&1&2&5&0&1&3
 \end{pmatrix}.
$$
A fifth column is
$$
 \operatorname{vol}(R_0R_1p_2)
 \operatorname{vol}(R_2p_0p_1p_3)
 \operatorname{vol}(R_3p_0p_1p_2)
 \operatorname{vol}(R_4R_5p_1).
$$
It belongs to the image of $\delta$ by taking $M$ in place of the final $R_4R_5$ before polarization. On the conserved independent waves in [the replay](ward4.log) the value of this last column is $120$ modulo $1009$. The four variations below kill it and distinguish the other four columns. Thus the five columns are independent and
$$
                H^{11}=0,\qquad \dim H^{12}=5-1=4 .
$$

## Fixing the seven-trivector interaction

Include the seven-trivector term before solving the remaining equation. With $s$ counting one per gauge field and two per vector, the [interval Ward identity](../../sugra-11d-qme/walls/ward.md) kills all contacts with $s\le6$. The residual has at most five closed slots since length equals $s$ plus the number of closed slots.

The comparison with free currents holds also with this bound, by filtering by the number of closed slots and comparing first for $Q_0$ at each number. In the unshifted free variables $D_1,D_2,b,B_\mu$ the count $s$ is even. At length twelve the residual representative therefore has zero, two or four closed slots. The four chosen cohomology representatives have no closed slots. In the free complex with the bound dropped the difference from their linear combination is exact. As $\delta$ lowers the closed count by precisely one in the unshifted variables, retaining just one, three and five closed slots of a primitive suffices. Consequently one can add a local vertex of length eleven with $s\ge6$ so that the actual order-four contact is exactly a linear combination of the first four columns, denoted by $O_4$. It has twelve gauge inputs and no closed input.

## A necessary identity before solving order five

Use this adjusted action truncated at order four. Write $O_5$ for its order-five contact. In the [integrated quadratic identity](../../../subject/foundations/bv/marked/README.md#the-signed-identity-before-imposing-the-equation) a marked contact of order at most three is zero. A marked $O_5$ contributes only $(Q_0+\delta)O_5$ at order five, by the same order count as for the fourth-order equation. Higher marked orders cannot occur.

Project to one vector $\mu$ and twelve gauge fields. A contact graph with $l$ loops and the marked $O_4$ has at least
$$
                12+3(4l+1)-2(5l+1)=13+2l
$$
external fields. Indeed all the unmarked vertices have valence at least three. Thus only a tree can enter. Its one edge must be open and its other vertex is precisely the first disk $\mu AA$. By the [Hamiltonian convention](tree.md) this acts by $-\mathcal L_\mu$ on the gauge inputs and hence on $R$. The projected identity is therefore
$$
             \left.(Q_0+\delta)O_5\right|_{\mu A^{12}}
                    -\mathrm d O_4(R)[\mathcal L_\mu R]=0 .
$$
Here $\mathrm d O_4$ denotes variation of the functional. No vanishing of $O_5$ is used.

Identify the two Cartan subalgebras by an isometry and choose six orthogonal Cartan elements $H_i$ of unit norm in $B_1$. For two arbitrary scalar jets $f,g$ and twelve independent odd constants $\xi_i,\zeta_i$, set
$$
 A_1=\sum_{\substack{1\le i\le6\\\mathrm{Cartan\ directions}}}
            H_i(\xi_i f+\zeta_i g),\qquad A_2=\mathrm i A_1 .
$$
With $D_i=B_i(\partial A_i\wedge\partial A_i)/2$ one obtains
$$
 Q_0 A=0,\quad P=0,\quad
 R=2\left(\sum_{\substack{1\le i\le6\\\mathrm{Cartan\ directions}}}
               \xi_i\zeta_i\right)\partial f\wedge\partial g,
 \qquad R\wedge R=0 .
$$
Both disk variations vanish, including all their derivatives. Thus the first term of the projected identity vanishes. In the second term the coefficient of $\xi_1\zeta_1\cdots\xi_6\zeta_6$ gives $2^6 6!$ times the Lie variation on $\partial f\wedge\partial g$. This must be zero for every divergence-free vector. The boundary column vanishes identically on this locus before variation because the wedge square is zero, and the Lie action preserves that identity.

## Four transverse vector tests

Take six scalar waves in each of $f,g$, of momenta $u_i,w_i$. The polarized product exhausts the $6!^2$ assignments of their two lists to the six currents. For a paired wave the momentum and two-form are $u_i+w_j$ and $u_i\wedge w_j$. Give the vector wave momentum $q$ equal to minus the sum of all twelve momenta, with components $X^1=q_2$, $X^2=-q_1$ and the other three zero. Then $q_aX^a=0$. Since Lie differentiation commutes with $\partial$, the variation of a scalar wave of momentum $p$ replaces $p$ by $p+q$ and multiplies by $p_aX^a$. Sum this over the twelve choices. Each test is at zero total momentum.

[Exact wedge expansion](ward4.cpp) gives the following [matrix](ward4.log) modulo $1009$. The final row evaluates the original columns on six conserved closed two-forms with independent polarizations.
$$
 \begin{pmatrix}
 346&187&832&881&0\\
 406&99&900&397&0\\
 342&895&734&79&0\\
 47&826&785&916&0\\
 312&520&162&73&120
 \end{pmatrix},
 \qquad
 \det_{4\times4}=58,\qquad
 \det_{5\times5}=58\cdot120=906\pmod {1009}.
$$
These are reductions of integer determinants. The upper left minor proves that the variation map has zero kernel on the four cohomology representatives in characteristic zero. Hence $O_4=0$. The vanishing of $H^{11}$ gives uniqueness modulo $Q_0+\delta$ with the lower vertices held fixed.

## Independent checks

An independent AI calculation by Codex bulk_four [transposes the characters](review/transposed.py) into four variables. Each derivative of order $k$ on an $r$-form gives the hook $(r,1^k)$ and changes parity by $k$ on transposition since $r$ is even. The exterior degree in the translation resolution becomes a symmetric power. [All eighteen multiplicities](review/transposed.log) agree.

For a separate [integer test](review/variation.py) use three distinct waves twice in each scalar and take $X^2=-q_5$, $X^5=q_2$. Interchanging both wave lists gives six wedge reversals. Each list of repeated momenta after the shift is weighted with the original factorials, since the choice of which identical copy to shift restores the lost multiplicity. The [four row ranks](review/variation.log) are $1,2,3,4$. The fifth entry on an independent set of conserved two-forms is $-9274724168$.

Run `./replay.sh` in this directory.
