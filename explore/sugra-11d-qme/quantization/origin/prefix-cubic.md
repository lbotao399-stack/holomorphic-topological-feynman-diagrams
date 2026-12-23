# Independence of the eleventh residual at the distinct resonance

Take two solutions of the [strict Ward equations](../uniform.md) through order ten with the same [relative first four corrections](../frame-insertion.md#one-choice-at-order-four). Their eleventh residuals have equal value on the frame-free cycle $C_3$ at the spectrum $(2,-3,1)$. Together with [the repeated-root comparison](prefix-eleven.md) and [the positive-frame equations](physical-eleven.md), this proves equality of the restrictions of the obstruction classes to the whole invertible three-space pencil open. It leaves the common values on both cycles undetermined.

## The completed difference equation

Start with [the simultaneous lift and removal of order five](prefix-eleven.md#removing-the-fifth-coefficient-on-the-two-charts). On the [fixed slice](physical-pencil.md#a-fixed-slice-with-only-three-supports) at $N=3$ use the resulting difference coefficients at orders $k=6,\ldots,10$. Their full differential vanishes through ten and gives the residual difference at eleven modulo a classical boundary. Use the [regular transfer](plane-transfer.md#transfer-by-regular-operators) at the midpoint. It is the classical comparison at order zero, so it preserves this assertion about the output.

Let $v$ be the spectral parameter for which the action of $My$ on the [normal Hamiltonian modes](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) is that of $vPQ$. Indeed the eigenvalue of mode $(i,j)$ is $(i-j)(\lambda_1+\tfrac23\lambda_2)$ and $\{PQ,P^iQ^j\}=(j-i)P^iQ^j$. The parameter $v=-\lambda_1-\tfrac23\lambda_2$ vanishes simply on the ordered determinant-one curve, since its kernel in the traceless plane is radial at the resonance. Write $z$ for the linear normal ghost, $U,\Xi$ for the odd and even nonlinear modes and $c_{ij},\xi_{ij}$ for their coefficients. Use invariant normal words, so total charge $\sum(i-j)$ over their nonlinear slots is zero. Count $v,z,U,\Xi$ by $J$ and just $z,U$ by $e$. The classical differential is $Q_P+Q_N$, acting on the plane and normal variables separately. The normal differential $Q_N$ increases both $e$ and $J$ by one.

Denote by $P_{r,j}$ the part of the order-$j$ operator raising the normal index $R$ by $r$. The [degree identities](plane-transfer.md#the-normal-index-and-the-coefficientwise-plane-operator) and [derivative bound](physical-eleven.md#a-bound-on-the-number-of-normal-derivatives) give, for $j>0$,
$$
 \begin{gathered}
 r\ge0,\quad \Delta w=4j-2r,\quad \Delta(n+e)=1+2r,\\
 \text{normal derivatives}\le r,\qquad
 \text{total derivatives}\le1+2\lfloor j/3\rfloor .                \tag{1}
 \end{gathered}
$$
Here $n,w$ are plane degree and weight. At fixed $R$ the positive terms differentiate only the plane. Through $j=4$ they act on the plane alone with coefficients in $v$, with no $z$, and preserve cochains relative to the planar $\mathfrak{sl}_2$.

To check the last assertions, restrict the regular operator to $X=(zy,x)$, $F=\iota_{My}\nu_3$ before taking shift residue. At $z=0$ it descends by the [plane restriction](plane-transfer.md#restriction-to-a-plane-with-fixed-linear-background). Through order four its positive coefficients are unchanged by adding any traceless linear vector to the external vector field. On the higher vertices this is [the varied linear-insertion property](../frame-insertion.md#projection-to-a-group-degree). On a classical vector it is the sum over edge subdivisions, grounding the compensating source at the insertion as in [the grounded identity](../grounded-contact.md#the-five-translations). This holds on unintegrated inputs by testing with arbitrary polynomial multipliers. All derivatives of the distinguished input are kept, so the positive operator commutes with that shift. It therefore descends at arbitrary $z$ with the same coefficients and is independent of the plane linear slot as well. The classical differential descends because $z$ commutes with $M$ and the plane. In split coordinates the restricted family sets all pairs and $U,\Xi$ to zero. The [pair conjugations](plane-transfer.md#the-normal-index-and-the-coefficientwise-plane-operator) restrict to the identity there, by the same vanishing of coefficients containing pair derivatives. Equivariance and independence of the plane linear slot give the claimed relative action. At $j=5$ we need only the quotient $z=0$, preserved by (1).

## Two changes of variables at index increase one

By (1), $P_{1,1}$ is a derivation of total degree three and plane weight two. It is closed for $[Q_P+Q_N,-]$. Separate normal derivatives, which have scalar plane coefficients, from plane derivatives. These are subcomplexes because the classical differential splits. The [small plane groups](plane-pair.md#bounds-under-composition) kill the first summand and leave only plane derivation degree two in the second. This uses ordinary plane cohomology. One may split each plane complex into representatives and contractible pairs and tensor the splitting with the normal complex. For output series use products degree by degree, with the contraction at fixed weight and cochain degree. The spaces of actual scalar cochains there are finite. For derivations a coefficient at fixed output degree uses finitely many input jets, so the same splitting can be obtained by dualizing a splitting on direct sums. Invariants may be taken by averaging.

Conjugate by an order-one change in $\lambda$ generated by a derivation of index increase one to keep only representatives. The normal coefficient of the remaining $P_{1,1}$ is closed, has $e=1$ and index one. The only possible term of length one is $c_{22}$, and its differential contains $-9c_{30}c_{03}$ by the bracket of $P^3,Q^3$. Thus $P_{1,1}$ has no normal derivatives, increases $e$ by one and increases $J$ by at least two.

Next $P_{1,2}$ is a derivation of plane weight six. Its classical commutator is $-[P_{0,1},P_{1,1}]$, with no normal derivatives and with coefficient length at least two. Remove all normal derivatives by the scalar vanishing at six. For the remaining plane derivation the part of length one is closed for $[Q_P,-]$, since an index-one coefficient cannot have length zero. Remove it by the derivation vanishing at six. These order-two changes of variables also have index increase one. Hence
$$
 \begin{array}{c|c|c}
   &\text{normal derivatives}&\Delta J\\ \hline
 P_{1,1},P_{1,2}&0&\ge2\\
 P_{1,j},\ j\ge3&\le1&\ge0
 \end{array}                                                       \tag{2}
$$
The second bound uses the necessity of at least one nonlinear letter in the coefficient. All changes are by full conjugation, also on the inputs of the difference equation. Their commutators preserve (1), since the generators are first order, have at most one normal derivative and the same weight increments as the corresponding operators. They do not alter any fixed-index operator. These changes need only act on the completed local equation.

## The source and intermediate indices

At order $k$ an input of index $R$ has
$$
                   w=2(2k-3-R),\qquad n+e=5+2R .
$$
Indices below two may be removed by the [free degree list](prefix-eleven.md#removing-the-fifth-coefficient-on-the-two-charts), successively subtracting full boundaries. At $R=2$ the weights at orders six through ten are $14,18,22,26,30$. The only free classes have $e=0$, $n=9$, at weights fourteen and twenty-two. Throughout these five weights relative plane degree ten vanishes and the absolute degree-nine classes have relative representatives, by [the low ranks](toric.log), [the area ranks](../../further-twist/coherence/translations/area.md) and [the higher ranks](../planar-chains.md). Thus all these inputs can be taken to be relative plane cochains of degree nine with closed normal scalars. Indeed the fixed-index operator preserves this form of the source, so at the next order the inhomogeneous equation has closed relative right hand side of degree ten. Solve it relatively with those same normal scalars, then match the difference class by the indicated representatives. Subtract a full boundary for the remaining exact difference and continue.

At $J=1,2,3$ the normal scalar dimensions and outgoing ranks at index two are $(1,1),(4,3),(5,4)$. The [coefficient calculation](plane-pair.py) substitutes the monomial bracket, including the even coefficient $v$ of $PQ$. It verifies by integer substitution the following basis for the kernels through $J=3$:
$$
 f=4\xi_{22}^2+3v\xi_{33}-12\xi_{03}\xi_{41}-12\xi_{30}\xi_{14},
                          \qquad vf .                              \tag{3}
$$
For example the source monomials of length $J$ have exponent sums $(J+2,J+2)$ counting $v$ with label $(1,1)$. Modular minors at $1009$ and the displayed exact kernel give the rational dimensions. Coefficients of higher $J$ cannot enter the final test directly from $R=2$, by (1) since $J-e$ would have to decrease to one.

Call the fixed-index plane differential, including $Q_P$, $D(v)$ after putting $z=0$. Write $D_t=D(0)$ and use the ordered coefficients of $f,vf$ for the two-entry source $F$. Through order four the differential on these two entries is
$$
            D_s=\begin{pmatrix}D_t&0\\ \partial_v D(0)&D_t\end{pmatrix}.
                                                                    \tag{4}
$$
This follows from (3) by multiplication modulo $J\ge4$. In particular $F$ starts at order six and $D_sF=0$ through order ten.

At $R=3$ write $B_k$ for the difference inputs. Their plane weights are $12,16,20,24,28$. The first four plane complexes are acyclic at these weights. Use a plane contracting homotopy on the right hand side, preserving $J$. It contracts also with $Q_N$ present, by the tensor sign. The homogeneous remainder is exact. Thus $B_6=0$ and (2) gives $J\ge4$ on $B_7,B_8$ and $J\ge2$ on $B_9$. The right hand side at ten still has $J\ge2$. At weight twenty-eight the plane cohomology is confined to degrees eleven and fourteen. Splitting off the plane pairs first, the part of $B_{10}$ at $J\le1$ can therefore be taken with $n=11$, $e=0$, since $n+e=11$. Explicitly, the pair part is the plane homotopy of the right hand side modulo a full boundary.

The final normal test applies $H$ and evaluates on [the cycle $C_3$](two-cycles.md#direct-evaluation-on-a-global-class) at $v=z=\Xi=0$. This linear functional kills $Q_N$ and reads exactly $J=3,e=2$ before $H$. None of the $B_k$ can enter it through order eleven. For $k=7,8$ use the nondecrease of $J$, for $k=9$ use the increase by two, and for $k=10$ use also that $P_{1,1}$ increases $e$ by exactly one.

## Direct passage from index two to four

Let $T_j$ be the row of operators obtained by multiplying an arbitrary plane input by $f$ or $vf$, applying $P_{2,j}$ and taking the final normal test. Set $T=\sum_{j=1}^5\lambda^j T_j$. It raises plane degree by three, with respective plane weights $4j-4$. The square-zero identity gives
$$
                       D_t T+T D_s=0\pmod{\lambda^6}.               \tag{5}
$$
Indeed the test kills $Q_N$ and takes the fixed-index part to $D_t$. On the source side (4) suffices since $T$ has positive order. Terms with two steps of index increase one have a step of perturbative order at most two, so (2) takes length at least two to length at least four. This proves (5) on arbitrary plane inputs.

In the first column at least one normal derivative is necessary to decrease $J-e$ to one, and in the second at least two. Thus at $j=1,2$ there is only a multiplication in the first column. At $j=3,4,5$ the two differential orders in plane letters are at most two and one.

Subtract rows $D_t K-K D_s$ in increasing perturbative order, with $K$ of plane degree two. At orders one and two the scalar $H^3$ at weights zero and four vanishes by the [small plane calculation](plane-pair.md#bounds-under-composition). Choose these two rows of $K$ to be multiplications in the first column only. At orders three through five use the [two-output theorem](plane-pair.md) at weights $8,12,16$. It removes the second column entirely and leaves only pure second-order terms in the first, vanishing along the point diagonal beyond orders $23,19,15$ respectively.

Here are the induction checks. Fixed-index terms of orders one and two are the first two Moyal derivations. Those at orders three and four have differential order at most three. A commutator of either with the earlier multiplications has order at most two, and the lower-left entry of (4) does not enter for these rows. At later steps only the Moyal derivations act on primitives of orders at most two and one. Their commutators preserve these bounds, and the lower-left term contributes at most $1+1=2$ to the first column. Equations (4)–(5) therefore give a closed row at the next order modulo exactly the discarded terms of the two-output theorem, since the commutator of a Moyal derivation of order $i$ with an earlier discarded term lowers the diagonal bound by at most $4i$. Both differentials square to zero through the required orders. This proves the induction.

For the terms entering through order eleven the relevant data are
$$
 \begin{array}{c|ccc}
 j&3&4&5\\ \hline
 \text{largest source weight}&22&18&14\\
 \text{diagonal bound}&23&19&15
 \end{array}
$$
Hence every discarded term vanishes on the chosen relative degree-nine inputs by [the seven remaining slots](plane-pair.md#bounds-under-composition). Since $D_sF$ vanishes through ten and $K$ starts at one, we obtain
$$
                           TF=D_t(KF)\pmod{\lambda^{12}} .
$$
Project the index-four equation by the same normal test and add $KF$ to its projected input. There is now only $D_t$ on that input. Through order ten its plane degree is eleven with weights $10,14,18,22,26$, all with zero absolute degree-eleven cohomology. Remove these terms successively by full $D_t$ boundaries. The order-eleven difference in degree twelve and weight thirty is consequently a $Q_P$ boundary. This proves equality on $C_3$.

The [single replay](plane-pair.py) verifies (3) and the planar ranks in [the transcript](plane-pair.log). The proof is conditional on the two solved prefixes, and does not extend either prefix by one order.
