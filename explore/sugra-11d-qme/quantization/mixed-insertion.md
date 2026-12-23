# The weight-forty-five input to the degree-seven frame insertion

The [frame equation](frame-insertion.md) reduces the degree-seven component to the bracket with a closed eight-input coefficient $\Delta_7 I_6$. When testing the corresponding ordinary degree thirteen at weight $45$ on the [mixed frame](mixed-gluing.md), the frame-degree-zero scalar coordinates have
$$
 T=9,\qquad \sum S=45,\qquad \sum e=45-13+8=40.
$$
Here we give the scalar cohomology calculation. The exterior count is $2\bmod4$ by the [weight table](mixed-support.md), and fourteen distinct exterior letters have excess at least $58$. The [punctured complex](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) has no class at excess $40$ since every such class would have excess at most $4T=36$. Thus it suffices to remove the Laurent quotient classes in counts one, five and nine at excess $41$.

The parameter called $h$ in the [pole test](mixed-exterior.md#a-pole-test-at-arbitrary-exterior-count) enters the scalar equations only through the excess $4T-4+h$. We therefore pass $8$ to the programs. This is the difference $40-(4T-4)$, while the frame degree of this input remains zero.

## Two exterior letters

The [lower pole bound](mixed-poles.md) applies without change since it only uses the scalar equations. At $h=8$ one has
$$
 L\le m-4,\qquad J=9+L-m .
$$
Thus $m\le4$ is impossible. For $m=5,6,7,8$ the corresponding upper bounds on $T$ from the distinct slopes are $-1,1,3,7$. In particular $m\ge9$, and the upper pole inequality is $2m\le40$. The [one-column elimination](mixed-laurent.md) from pole twenty through nine uses $9624$ normalized inputs. Its successive upper bounds for the dimension are
$$
 1,\ 3,\ 9,\ 23,\ 54,\ 114,\ 207,\ 300,\ 271,\ 0,\ 0,\ 0.
$$
This proves vanishing in exterior count two.

## Ten exterior letters

At pole $p$ the normalized coefficients have eight exterior letters, excess $44$ and scaling $48+2p$. For $p>1$ the eight largest exterior values of $S-2e$ sum to $-34$ and no remaining commuting letter contributes positively. Hence $48+2p\le 88-34$ and $p\le3$. The commuting-length-preserving ranks over $\mathbb F_{1009}$ are as follows.

| Pole | Source | Middle | Target | Incoming rank | Outgoing rank |
|---:|---:|---:|---:|---:|---:|
| 3 | 1,302 | 1 | 0 | 1 | 0 |
| 2 | 3,075 | 8 | 0 | 8 | 0 |
| 1 | 32,895 | 997 | 1 | 996 | 1 |

These ranks exhaust the middle in every pole. The [replay](mixed-insertion.sh) gives the [exact output](mixed-insertion.log) for both exterior counts.
