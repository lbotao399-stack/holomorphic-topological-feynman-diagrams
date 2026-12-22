# Seven vectors and eight closed two-forms

Use the [formal contact](spin-contact.md) on the pair $(P,Z)$ of [the preceding reduction](spin-reduction.md). Here $P$ is a transport cocycle of total degree twenty in the vector and current jets, with at least one four-form current $C_4$ in each monomial. Assume
$$
                         d_S Z+\beta P=0\pmod{f\ge7}
$$
through seven vectors. Write $\pi_8$ for projection to exactly eight cyclic Lie-degree-two factors. Then
$$
                      [\pi_8 T(P,Z)]=0
$$
through seven vectors in formal skew traces. The new coupling that must be kept is between the Hessian of a four-form current and an insertion on the spin representation. Its cancellation uses the [oriented hexagon](oriented.md).

## Extension of the kernel test

The [two-spinor lift](spin-kernel.md) works through seven vectors. Indeed the entire quotient with Clifford grade $m>8$ has gauge cohomology only from degree seventeen on. The second family of the kernel resolution occurs only at $h=0$. For the first family at $h\ge6$, the [extra enumeration](spin-eight.log) has just $h=6,m=6$, five copies of each of $X_{11},X_{12}$, a single $11$ triple, no cycle, no $B_2$, and odd positive symbol order. This is excluded by the [positive-order argument](spin-kernel.md#positive-symbol-orders). The special degree-one quotient there has head difference at least eleven before removing the at most ten fixed labels. There are no additional gauge classes to test under transport. The only outgoing vector test still needed is at six vectors for the component at five. Thus one may remove a kernel error through seven provided it evaluates to zero there and is closed through six, using its gauge closure at the higher components as well. In the application closure follows in every degree from $dP=0$ and the semidirect identities. Reflection-odd pure terms still have bracket substitution $m=7,l=0$ at any vector count.

## Keeping one fewer trace

As in the [nine-factor proof](spin-reduction.md#the-pure-terms), remove the zero-vector component and the term with two vectors, seven $D$ and one $C_4$. Subtract the completion $Z_D$ on the two-form factors. Every term of its spinor loop retains a whole degree-four factor. In the remaining pure coefficient $P$ one has $s+r\le7$ for the counts of two- and four-forms. Trees retain a four-form. A skew loop can increase the number of traces by at most one. To reach eight traces it needs exactly seven before the cut and must cut the same trace twice. If another $C_4$ remains, projection gives zero. Thus the only pure loop to keep cuts the $C_4$ in
$$
                           h=4,\qquad s=6,\qquad r=1.               \tag{1}
$$

For $Z'=Z-Z_D$ use the [two filtrations](spin-reduction.md#the-two-filtrations), replacing $L\ge13$ by $L\ge11$. Indeed with $a$ existing traces the scalar trace admits at most $a+\lfloor(m+5)/2\rfloor$ cycles, so $\pi_8 T(0,Z')$ ignores $L<11$. We must now remove the high-$f$ error in this larger quotient. At total degree twenty-one, $L\ge11$ and $m-l\ge7$, the same [path count](spin-eight.py) gives the following list. The symbols $x,b,c$ count singleton, triple and quintuple paths.

| $h$ | $m$ | $l$ | $x$ | $b$ | $c$ | $s$ | $r$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 7 | 0 | 5 | 2 | 0 | 3 | 0 |
| 3 | 8 | 1 | 5 | 3 | 0 | 1 | 0 |
| 4 | 7 | 0 | 5 | 2 | 0 | 2 | 0 |

The first row vanishes by [the point scaling test](marked-scaling.md). In the second row the spatial coefficient before the single two-form is
$$
                 (\det E)\otimes\Lambda^3(\Lambda^3 E)\otimes E
$$
and has width at most five. The two-form with $u$ further derivatives has type $(u+1,1)$. Its vertical singleton and horizontal strip give second row at most six. Hence the required vector weight $(8-\mu_5,\ldots,8-\mu_1)$ for a coefficient type $\mu$ has at least four positive entries. Three vector momenta cannot supply them.

In the last row the coefficient is a summand of
$$
   S_{(3,3,2,2,1)}E\otimes S_{(u+1,1)}E\otimes S_{(v+1,1)}E .
$$
The first factor is $(\det E)\otimes\Lambda^2(\Lambda^3 E)$ by exterior duality. Filter the current jets by their Taylor order as in the [four-vector test](spin-kernel.md#four-arguments). A relative term requires $u+v\le21$ since the sum of vector weights is $25-u-v$. Two horizontal strips after the two vertical singletons imply $\mu_5\le4$, so the possible linear-field degree three times nonlinear degree one vanishes by generation by quadratics. The [character and rank calculation](spin-eight.py) in the relative complex gives
$$
          505\ \text{sectors},\qquad
          \dim C^4=210428=955+209473
                      =\operatorname{rank}d_3+\operatorname{rank}d_4.
$$
The equality is checked in every sector with the independent-momentum option at a single negative entry, as in the preceding four-vector test. This proves degree-four vanishing. All three rows have their outgoing vector test within seven arguments.

Thus the error in $f\ge7$ can be removed modulo $L<11$ without changing the contact. The [singleton contraction](spin-reduction.md#removing-the-spinor-derivatives) preserves $L$ and works unchanged. Modulo a boundary we may assume $Z'$ has no singletons and $l=0$, with differential given by transport on the remaining paths and currents. The only source is $-\beta_4 P$.

## What remains of the spinor input

Discard every term with $r>0$, as that whole four-form survives the spinor loop. At $L=11$ reaching eight cycles requires five gauge actions and exactly $(m+5)/2$ new cycles. The exterior Clifford positions cannot pair among themselves in the scalar trace. Each path must therefore be paired with one new gauge matrix. The completely symmetrized triple or quintuple on that path gives a trace of cyclic Lie degree four or six by [the single extra matrix test](spin-contact.md#projection-to-nine-degree-two-factors). This kills all terms at equality, including the case of three triples.

The remaining [list](spin-eight.log) is

| $h$ | Triple paths | Quintuple paths | $s$ |
|---:|---:|---:|---:|
| 1 | 0 | 1 | 6 |
| 1 | 1 | 0 | 7 |
| 3 | 1 | 0 | 6 |

A quintuple has no bracket source since $\beta_4$ always gives a triple. The second row has no source because the two-vector term with seven two-forms has been removed. Each of these rows is a transport boundary by the [point assertion](marked-scaling.md) with one exterior tensor. Removing them changes the contact by a boundary. The last row is coupled precisely to (1).

Move the derivatives off the four-form in (1) by parts, retaining its constraint. Write the integral as
$$
                   \int \alpha\wedge\operatorname{tr}((\partial A)^4).
$$
Here $A$ is the skew gauge field, and $\alpha$ is a one-form in the six metric currents and the four vector arguments, absorbing the prescribed coefficient. The remaining three-vector spinor term is a point coefficient on an exterior triple. With the given volume, its dual is a two-form on the same six metric currents and three vectors. The equation $d_S Z'=-\beta_4 P$ identifies its vector differential with $\partial\alpha$, including the normalization detailed in the [coupled wheel calculation](oriented.md#the-two-tangent-operators). The two-form coefficient need not be closed in the spatial variables. That calculation shows directly that the two projected contacts sum to a boundary. This proves the eight-factor assertion.

## The bulk term

After the [five-vector equation](fifth.md), recompute the wall defect at determinant order nine. Now work modulo at least eight vectors in that consistency identity. The only remaining ninth bulk term there is the evaluation of $R_{9,7}$ on eight metric currents. As in the [five-vector argument](fifth.md#the-ninth-equation), lift the modified insertion to the closed formal cochain $T(P,Z)$. The full [degree-twenty-three kernel test](nine.md) still applies on this vector quotient, since its highest nonzero gauge-page test uses at most five vectors including the outgoing step. Subtract the kernel primitive in the lifted identity and project to eight cyclic Lie-degree-two factors. The result just proved leaves the evaluated $R_{9,7}$ a total boundary in this projection. Its free-current primitive has six vectors, so its differential at seven vectors gives the unrestricted correction. Earlier vector components and the order-eight equation are unchanged.

Run the additional test with
~~~sh
python3 -IB spin-eight.py | cmp - spin-eight.log
~~~
