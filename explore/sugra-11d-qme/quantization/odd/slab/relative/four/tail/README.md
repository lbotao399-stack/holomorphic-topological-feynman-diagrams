# Three or more primary pairings

At [degree four](../) let $F_3$ consist of symbols vanishing on fewer than three nonzero $k(v_i)$. This subcomplex has middle dimension $187436$. The computation below uses that one dimension and the [strict bracket](../../#vector-bracket-and-the-first-drop-in-degree).

Write $g_i=k(v_i)$, $y_i=u(v_i)$ and $\Delta_{ij}=y_i g_j-g_i y_j$. Denote a determinant with one prescribed entry by $D(k)$ and with two prescribed entries by $D(k,u)$. All free determinant entries are wave momenta. The [columns](columns.hpp) contain the following factors on distinct vector slots.

| Primary and secondary counts $(r,s)$ | Factors |
|---|---|
| $(3,1)$ | $g_i g_j\Delta_{\ell m}D(k,u)$ |
| $(3,2)$ | $g_i g_j\Delta_{\ell m}\big(y_nD(k)-g_nD(u)\big)$ |
| $(4,2)$ | $g_i g_j\Delta_{\ell m}\Delta_{np}$ |

In the second row the free entries of the two determinants agree and their prescribed slots are the same. Complete each term to four determinants, contract all remaining vector slots with momenta and alternate the equal orders. These products have degree four in $k$ and degree two in $u$. Each is invariant under $u\mapsto u+c k$ and vanishes on fewer than $r$ primary pairings. They are instances of the [symmetric generators](../../pairings.md#the-bound-and-the-last-generators).

A marked slot here has $(g_i,y_i)\ne(0,0)$. The three rows need at least four, five and six marked slots respectively. Fusing two slots by the bracket cannot increase the marked count or the primary count. Tests at these successive minima therefore give a triangular matrix. On the diagonal make the first $h-r-s$ slots ordinary, with both pairings zero. Among the other slots choose $s$ with $(g_i,y_i)=(0,1)$ and $r$ with $(g_i,y_i)=(1,0)$. Only terms assigning the marked factors to the marked slots survive. In the second row the $D(u)$ term needs four primary slots and vanishes. Its inclusion in the full symbol is essential for transversality.

On fusing an ordinary slot $i$ with a marked slot $j$ both pairings on $j$ acquire the common factor $q_j(v_i)$. The [action](maps.hpp) sorts *all* marked slots together by excess and includes the permutation sign. At equal excess the marked slots are alternated even across the two types. The [direct comparison](project.cpp) expands individual determinants by permutations, sums over every assignment of marked slots and computes the bracket using all sixteen nonzero elements of $\mathbb F_{17}$. It checks both maps on all three rows, the zero at one fewer primary slot and invariance under changing the representative of $u$.

## Ranks

Use the [same kernel propagation](../../five/low/#finite-field-verification) at decreasing marked excess. The [trial sizes](dims) choose only the numbers of columns and probes. The [trial calculation](trial.py) can be omitted if these integers are supplied. Its character estimates are unnecessary for the rank bound.

| $(r,s)$ | Incoming rank lower bound | Outgoing rank lower bound |
|---|---:|---:|
| $(3,1)$ | 13027 | 102889 |
| $(3,2)$ | 4630 | 64136 |
| $(4,2)$ | 86 | 2668 |
| Total | 17743 | 169693 |

Each bound lifts from the [finite-field test](verify.log) by a nonzero minor. By triangularity the bounds add on $F_3$. Since the two maps compose to zero,
$$
  0\le\dim H^8(F_3)\le187436-17743-169693=0.
$$
No dimension of a separate row is needed.

Run `python3 -IB replay.py` here with C++20 and Accelerate or CBLAS. The option `--check` recomputes the trial sizes, checks scalar projections and [stage supports](stage.hpp), and replays the smallest incoming rank. The option `--block 8 3 2` selects just the outgoing block at $(3,2)$.
