# Seventh transport through width twelve

For the strict divergence-free jets $\mathfrak n$ in five
dimensions and signed highest weight $\lambda$,
$$
 H^7(\mathfrak n)_\lambda=0\quad
 \text{if }\lambda_1\le12\ \text{and }
 \left\{\begin{array}{l}
   \lambda_5\ge3,\ \text{or}\\
   \lambda_3\ge5,\ \text{or}\\
   \lambda_3=4,\ \lambda_2\ge6.
 \end{array}\right.
$$
This holds in the absolute calculation as well. Each alternative
requires at least fifteen positive boxes, excluding the quadratic
row with fourteen. At positive linear degrees the remaining
strict cohomology has at most four slots and only the quadratic
row by the [earlier widths](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation).
The three alternatives are preserved under increasing any
entries while retaining the first-row bound.

## Six strict fields

Use the [Euler injection](../spin-ten/upper/#marking-a-vector)
to mark an argument in degree seven. The remaining six-field
weight $\nu$ has first entry at most thirteen. For the first
alternative above its fourth entry is at least three.
This case is [known through twelve](../twelve/transport.md#six-through-eight-vectors).
At width thirteen mark again. Every higher fifth type through
fourteen has third entry below three. In degree six the
quadratic row has no such weight, and on the marked test from
five quadratics the nine new weights give sixteen columns, all
detected by the outgoing map.

For the second and third alternatives one needs
$\nu_2\ge5$, or $\nu_2=4$ and $\nu_1\ge6$, respectively.
Above excess six the
[earlier second-row calculation](../spin-ten/upper/#six-vectors)
and the [width-ten addition](ten-width.md) leave the tests
$$
   \nu_1=13,\ \nu_2\ge5,\qquad
   \nu_1=12,13,\ \nu_2=4.
$$
Mark again and use the same [higher-row products](seven-three.md#higher-unmarked-rows).
The unmarked fifth types through fourteen include the two
possible new lines $(14,-1,-1,-1,-2)$ and $(14,1,-1,-1,-1)$.
In the first type the [direct bracket](../spin-ten/upper/high.py)
on the alternating four-direction minor has rank seven, equal
to the entire cochain multiplicity. The second is retained.

For each excess $s>5$ of the five unmarked fields, the
[replay](seven-three.py) tests their products with the new
quadratic from splitting the marked field. It uses the marked
order through $15-\mu_5$ at fifth weight $\mu$, covering
$\nu_1+1-\mu_5$. The omitted tests in the [record](width.log)
are output channels only. On every input the preceding and
incoming ranks sum to the required multiplicity, and the
cubic-mark representatives lift by the same exterior calculation.

| $s$ | Types | Weights | Middle | Product rank | Further rank |
|---:|---:|---:|---:|---:|---:|
| 6 | 13 | 280 | 1346 | 1338 | 8 |
| 8 | 1 | 47 | 61 | 61 | 0 |
| 9 | 1 | 53 | 69 | 69 | 0 |
| 10 | 1 | 59 | 77 | 77 | 0 |
| 11 | 1 | 62 | 80 | 80 | 0 |
| 12 | 1 | 30 | 30 | 30 | 0 |

The eight remaining lines use the first embedding of
$(11,-1,-1,-1,-2)$ at total weights $(12,4,-1,-1,-1)$
and $(13,b,-1,-1,-1)$ for $4\le b\le10$. In each case
the [six-slot product](../spin-ten/upper/#six-vectors) at
$(11,1,-1,-1,-3)$ increases the boundary rank from three to
four. The first marked coefficients modulo $1009$ in that
order are $778,166,93,59,956,571,571,254$. Thus every line
is detected.

## The two quadratic tests

On the quadratic row of the unmarked cohomology apply
$$
 K_{j-2}^*\otimes L_{m+1}^*\longrightarrow
 K_{j-1}^*\otimes L_m^*\longrightarrow
 K_j^*\otimes L_{m-1}^* .
$$
Here $K_i^*$ is strict cohomology of excess $i$ in degree $i$,
and $L_m$ consists of the divergence-free fields of order $m$.
For $j=6$ take the two new ranges on $\nu$ above.
This exhausts the higher six-vector groups. For $j=7$ use
$\lambda_1=12,\lambda_3\ge5$ and
$\lambda_1=11,12,\lambda_3=4,\lambda_2\ge6$.
By interlacing the required products in $K_7^*$ have first
row at least five and second row at least four. Each product
matrix is reconstructed over the rationals and checked on
reduction modulo $1009$. In each weight the composition is
zero and the two ranks exhaust the middle space.

| $j$ | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 6 | 557 | 3109 | 25120 | 22011 |
| 7 | 166 | 33 | 1871 | 1838 |

Together with the [previous cases](ten-width.md), the two
Euler injections give the assertion.

~~~sh
python3 -IB seven-three.py --twelve | cmp - width.log
~~~
