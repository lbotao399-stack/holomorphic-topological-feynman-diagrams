# Lifting the 22 historical zeros by a balanced unit shift

The [fixed-source certificates](../../fiveloop/source_rank/README.md)
identify 22 twistor graphs whose densities vanish identically at the
historical momenta. **Every one has a nonzero bare integral after a
single balanced shift.** Use the original rooted edge order, with
vertices and edges numbered from zero. In each record let $v$ be
`changed_vertex`, an allowed bivalent vertex. For a common parameter $t$
change just two first holomorphic source entries,

$$
\lambda_v^1(t)=\lambda_v^1(0)+t,\qquad
\lambda_{11}^1(t)=\lambda_{11}^1(0)-t.
$$

The endpoint $t=1$ works simultaneously on the entire set. Each file
contains the full shifted sources, along with the integrated values.
All original $t=0$ values stay zero in the historical table.

| Scalar core | Number | Shifted results |
|---|---:|---|
| Series-parallel | 4 | [All rational bare values and all 192 original first-current components](SP.jsonl) |
| Tetrahedron | 10 | [One rational and nine with nonzero weight-three coefficient](K4.jsonl) |
| Four-spoke wheel | 5 | [Two with highest weight three, three with highest weight five](W4.jsonl) |
| Five-spoke wheel | 3 | [Two with highest weight five, one with highest weight seven](W5.jsonl) |

At any fixed positive resistances, the original currents are linear in
the sources. In the determinant of the fifteen original chord-current
differentials, only five rows depend on $t$. Hence each bare integral
is a polynomial of degree at most five. Integration of its coefficients
is justified by the [termwise convergence argument](../transfer.md).
Each polynomial vanishes at zero and is nonzero at one. It has at most
four additional distinct real roots. Thus **all 22 integrals are
simultaneously nonzero outside at most 88 nonzero real parameters and
zero itself**. In particular none of these graphs has an identically
vanishing kernel on its allowed source space.

## Exact spans at every finite insertion order

For each row of the next table use just the indicated graphs with the
shift above. The rational span of the bare values at $t=1$ equals the
space shown. The same equality holds for all nonzero rational $t$
outside at most the indicated number of exceptions per row. At each
such parameter, equality persists at every fixed finite current order,
even for any prescribed sequence of holomorphic indices.

| Graphs | Generators of the rational span | Maximum nonzero exceptions |
|---|---|---:|
| 55 | $1$ | 4 |
| 321, 334 | $1,\zeta(3)$ | 8 |
| 286, 298, 322 | $1,\zeta(3),\zeta(5)$ | 12 |
| 286, 298, 322, 553 | $1,\zeta(3),\zeta(5),\zeta(7)$ | 16 |

The [rational inverses](span.json) recover the generators from these
values at one. For example, in the printed row and column order the
two- and three-row determinants are

$$
-\frac{318421654804377432727}{30654857320794685440000000},
\qquad
-\frac{118084993145852436351919614023528933623}
{231268679844809789656793088000000000}.
$$

The four-row determinant is the second of these times the weight-seven
coefficient $-25366476629/1283040$ of graph 553. No arithmetic independence
hypothesis on odd zeta values enters the claim.

For the parameter bound, take any one of the four rows of the table
and let $n$ be its number of graphs. The [polynomial eliminations](../transfer.md)
place each integral at every rational $t$ in the indicated space.
Choose coefficient vectors at $0,1,2,3,4,5$, using zero at $0$ and the
stored vectors at $1$. Interpolate each coordinate over the rationals.
The resulting linear combinations of the real periods agree with the
actual integrals identically by the degree-five bound. Each row of the
resulting $n$-by-$n$ coefficient matrix is divisible by $t$. Its determinant
divided by $t^n$ has degree at most $4n$ and is nonzero at one.
Away from its roots and zero the inverse gives rational combinations
isolating all the periods. This argument allows nonunique period
representations.

For each graph the certificate gives an unchanged bivalent vertex $u$
whose three source components are nonzero. Denote its two incident edges
by $E(u)$, with $\epsilon_e=1$ for an outgoing edge and $-1$ otherwise.
Let $K(t)$ denote the bare value and $K_{e_1\ldots e_r}^{i_1\ldots i_r}(t)$
the positive current moment for the ordered edge word and the indicated
holomorphic indices. Multiplying the original conservation identities
before integration gives

$$
\sum_{e_1,\ldots,e_r\in E(u)}
\left(\prod_{j=1}^r\epsilon_{e_j}\right)
K_{e_1\ldots e_r}^{i_1\ldots i_r}(t)
=\left(\prod_{j=1}^r\lambda_u^{i_j}(0)\right)K(t).
$$

The multiplier is a nonzero integer. These two edges per graph already
give the lower inclusion. The transfer bound gives the upper inclusion
for all original edges, with repetitions allowed.

## All original rows

Keeping the other 533 source assignments fixed gives a single
555-row table in which [every square minor allowed by the support
is nonzero](minors.md). The original historical table is unchanged.

## Verification

The [series-parallel calculation](sp_witnesses.py) reuses the original
signed simplex integration at the shifted sources. The [wheel calculation](wheel_witnesses.py)
uses the full proved-support geometric inversion and strict integer
height bound, then the original grounded density, rational chain and
scalar checks. It also reconstructs the scalar sum over every nonzero
term using the [four-spoke replay](../../../../notes/reviews/verify_20261213_w4_family.py)
and [tetrahedron and five-spoke replay](independent.py). These replays
decode the complete lower set from vertex partitions and use the separate
rational implementation of the same wheel formula. In the tetrahedron
case at most four beta factors occur, and clearing each by $6!$ fits
the product in signed 64-bit arithmetic. The sum over the coefficients
uses unrestricted integers. The 18 wheel records cover 5,147,507 slots
and 409,399 nonzero scalar terms. The compact records retain a digest of
each complete integer polynomial. The reconstruction commands regenerate
them from the original source data.

The [independent sign check](check_witnesses.py) uses exact rational
endpoints. For an integer weight $s>1$ integrate against the probability
density $(-\log x)^{s-1}/(s-1)!$ on $[0,1]$. The integral of $x^j$
is $(j+1)^{-s}$. Integrating $1/(1+x)$ gives
$(1-2^{1-s})\zeta(s)$ by the alternating geometric expansion. Truncating
the geometric expansion in $(1-x)/2$ after 64 terms instead leaves
the positive remainder $((1-x)/2)^{64}/(1+x)$ bounded by $2^{-64}$.
This separates every shifted value from zero independently of the
stored enclosure. Thirteen shifted kernels are positive and nine are
negative. The check also verifies membership, balancing,
reconstruction moduli and all 144 integrated conservation equations
on the four series-parallel cases. [Summary](checks.json)

From this directory, with the [parent dependencies](../README.md),
run the first two commands for the compact review and the others
for fresh integrations. Progress goes to standard error.

```sh
python -B check_witnesses.py | diff - checks.json
python -B span.py | diff - span.json
python -B sp_witnesses.py | diff - SP.jsonl
python -B wheel_witnesses.py K4 | diff - K4.jsonl
python -B wheel_witnesses.py W4 | diff - W4.jsonl
python -B wheel_witnesses.py W5 | diff - W5.jsonl
```
