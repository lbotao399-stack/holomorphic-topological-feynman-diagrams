# Fixed-source zeros in the five-loop census

At the sources in the original census, the bare kernel and every finite holomorphic current moment vanish on graph 50 on $\mathbb C^2$ and on 18 previously unevaluated twistor BF graphs. The twistor indices are

```text
55, 57, 66, 88, 171, 176, 179, 187, 199, 228, 286, 298, 321, 322, 334, 487, 535, 553.
```

| Census | Graphs | Identically zero densities | Nonzero densities at certified positive times | Bare integrals now evaluated |
|---|---:|---:|---:|---:|
| $\mathbb C^2$ | 70 | 3 | 67 | 59 |
| Twistor BF | 555 | 22 | 533 | 103 |

Each zero is proved before integration. For each other density the certificate gives a set of positive integer edge times and the signed rational value there. Graph 29 on $\mathbb C^2$ illustrates the difference between the two tests. Its density at times $1,2,\ldots,11$ is $18409379764208971643218575/4092548378470870259210830845575523451904$, and its previously integrated kernel is zero. [Certificates](density_certificates.jsonl) · [Historical integrals](../d2_kernels.md)

## A resistance variation preserving every current

Let $C$ be the original oriented cycle matrix, $t$ the vector of positive edge resistances and $f$ the matrix of currents supported on a spanning tree with the prescribed vertex sources. Kirchhoff's voltage law for the matrix $y$ of physical edge currents gives

$$
M=C\operatorname{diag}(t) C^{\mathsf T},\qquad
y=f-C^{\mathsf T}M^{-1}C\operatorname{diag}(t)f .
$$

If a nonzero integer variation $\delta t$ satisfies

$$
C\operatorname{diag}(\delta t) C^{\mathsf T}=0,\qquad
C\operatorname{diag}(\delta t) f=0 ,
$$

then $y(t+s\delta t)=y(t)$ whenever the shifted resistances are positive. Radial rescaling also fixes $y$. The two directions are independent since $M$ is positive definite. Thus the Jacobian of the chord currents on projective resistance space has deficient rank. Its top exterior power is the holomorphic density, with the orientation of the [original formula](../../../../code/htk/brute.py). Multiplying a vanishing density by any original-edge current monomial gives zero.

For graph 50 the only bivalent vertex is $1$ and $\lambda_1=(0,0)$. The edges $0\to1$ and $1\to2$ carry the same current. Their signed cycle columns agree. Increasing the first resistance by $s$ and decreasing the second by $s$ is the archived integer variation. The same linear test supplies all three $\mathbb C^2$ zeros and 20 of the 22 twistor zeros.

## Two parallel paths

For twistor graphs 43 and 66 take the two paths $p\to v\to q$ and $p\to w\to q$ with bivalent internal vertices. With $y_{pv}$ and $y_{pw}$ oriented out of $p$, equality of the voltage drops gives

$$
(t_{pv}+t_{vq})y_{pv}+t_{vq}\lambda_v
=(t_{pw}+t_{wq})y_{pw}+t_{wq}\lambda_w .
$$

Here $\lambda_v$ and $\lambda_w$ are collinear and $\lambda_v\ne0$. Thus $\det(y_{pv},y_{pw},\lambda_v)=0$. This polynomial cuts out a proper subset of the affine space of conserved currents. The following conserved test flows, specified by all five loop vectors in the certificate, give nonzero determinants.

| Graph | $(p,v,w,q)$ | $\lambda_v$ | $y_{pv}$ | $y_{pw}$ | Determinant |
|---:|---|---|---|---|---:|
| 43 | $(0,4,5,11)$ | $(3,-2,0)$ | $(-127,-166,-92)$ | $(90,172,45)$ | $30192$ |
| 66 | $(1,7,8,11)$ | $(-1,-2,1)$ | $(97,137,141)$ | $(173,125,25)$ | $-41312$ |

The fifteen chord-current coordinates parametrize all conserved flows. If the projective current Jacobian were invertible at a positive point, its image would contain an open subset of this affine space by the inverse function theorem. A nonzero polynomial cannot vanish on that subset. Hence the density vanishes at every positive time.

## Replay

From the repository root, with Python, NetworkX, python-flint, NumPy and SymPy, run

```sh
python3 explore/circuit-general/fiveloop/source_rank/check.py
```

The script regenerates the graph ordering and source assignments, verifies the null vectors and the two voltage relations, and compares a cycle calculation with the original grounded-Laplacian solver on all 625 graphs. Every saved rational density and every proved zero must agree with the rebuilt certificate.
