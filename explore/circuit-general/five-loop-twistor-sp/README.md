# All 85 five-loop series-parallel twistor kernels

The five-loop twistor BF census contains 49 graphs whose complement of the insertion is a tree and 506 whose complement is unicyclic. All 49 trees and 36 of the unicyclic graphs are series-parallel. For these 85 graphs, [kernels.json](kernels.json) gives the bare kernel and the positive first-current moment in every holomorphic direction on every original edge. The 1,360 current vectors have 4,080 rational entries. The four zero bare kernels at indices 17, 24, 43 and 95 have zero first currents at the recorded sources.

The graph index, orientation and source vectors refer to the [original per-graph inputs](../fiveloop/d3_sp_twistor.jsonl). The checker regenerates each from the [rooted census](../fiveloop/enum_d3.json), rooting at the insertion, preserving the original relabeling and using the original source seed. There are eight new bare evaluations.

| Original index | Bare kernel | Original index | Bare kernel |
|---|---:|---|---:|
| 31 | $3765061/1003290624$ | 47 | $-1841793389/116121600000$ |
| 33 | $7308819143/62705664000$ | 48 | $1682270869/17915904000$ |
| 44 | $-26571665413/783820800000$ | 120 | $-8330126557/21163161600000$ |
| 46 | $-441265693/188116992000$ | 121 | $2560471/10450944000$ |

## Current integration

For each original edge, the network current in a chosen holomorphic coordinate is a polynomial in the series and parallel resistance fractions. At a tight reduction step, use the signed product of local current Jacobians. On the eight other graphs, use the [block-triangular Laplace expansion](../../physics/6d-nilpotency/blocktri.py). All signed minors are retained. Both constructions compare the pointwise density with the original grounded Kirchhoff problem.

For a simplex of dimension $d$, let $x_i$ be its independent barycentric coordinates. A term of the Jacobian with exponents $u_i$ and a current monomial with exponents $p_i$ contribute the exact factor

$$
\int_{\Delta^d}\prod_{i=1}^{d}x_i^{u_i+p_i}\,dx
=\frac{\prod_{i=1}^{d}(u_i+p_i)!}
{\left(d+\sum_{\substack{1\le i\le d\\\mathrm{simplex\ coordinates}}}(u_i+p_i)\right)!}.
$$

Linearity yields each moment by summing these monomial integrals with the coefficients of the original current. When successive simplex integrations share an intermediate polynomial, the code reuses it only for identical inserted powers on every eliminated coordinate. It retains the possible dependence on every remaining coordinate even when a bare integral happens to cancel. No period extrapolation or fit enters the computation.

Each stored vector uses the orientation in the input. Its negative is the derivative at zero displacement in the original exponential convention. Summing the outgoing moments minus the incoming moments gives the original source times the bare kernel at every vertex. The 3,060 component equations pass, and all 77 previously computed bare values agree exactly. [Selected direct original-edge integrations](direct_controls.log)

From the repository root, with Python, python-flint, SymPy, NetworkX and NumPy installed, run

```sh
python3 explore/circuit-general/five-loop-twistor-sp/twistor.py --workers 2
python3 explore/circuit-general/five-loop-twistor-sp/direct_controls.py
```

These results use one fixed source assignment per graph. The follow-up calculation proves that 18 of the 470 non-series-parallel kernels vanish with every current insertion, leaving 452 open. [Fixed-source certificates](../fiveloop/source_rank/README.md)
