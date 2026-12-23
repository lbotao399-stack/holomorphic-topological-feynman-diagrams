# Degree six with three distinguished vectors

Use the [distinguished-vector filtration](../../seven/) with $d=6$, $r=3$, and test on precisely three nonzero values of $g_i=k(v_i)$. The remaining three copies of $k$ lie in separate determinants. Two of these contain a potential, one per determinant. The values on equal potentials determine the symmetric bilinear symbol in characteristic different from two. These columns are transverse in both potential positions. They have the triangularity of the degree-seven calculation in the number of nonzero $g_i$.

In either group use excess $a_i=\operatorname{ord}_i-1\ge1$. The [sample table](d6) suggests trial sizes by distinguished count, vector count and the two strings of excesses. The last column is used only for sampling. Rows of nonpositive size are skipped. We do not use these numbers as dimensions of associated graded spaces.

## A second filtration

At a fixed number of distinguished slots, order the stages by decreasing sum of their excesses. Within a sum use the sorted tuple of these excesses. The two operations of the [bracket](maps.hpp) have the following effects.

* An ordinary pair leaves the tuple fixed.
* An ordinary slot of excess $a$ acting on a distinguished slot splits a distinguished source excess $a+b$ into ordinary excess $a$ and distinguished excess $b$.

The second operation therefore decreases the sum strictly. It is valid to treat equal-sum profiles in any order. The computation includes the action across successive stages.

## Retaining the coupling

Write the tested matrix with probes as rows and trial symbols as columns. When adding a stage it has the form
$$
 \begin{pmatrix}A&0\\B&C\end{pmatrix}.
$$
The previous stage stores a matrix $K$ whose rows are coefficient vectors satisfying $AK^{\mathsf T}=0$ over $\mathbb F_{17}$. The [streamed matrix](stage.hpp) for the new rank test is
$$
                (BK^{\mathsf T}\mid C).
$$
Its rank adds to the previous lower bound by projection to the previous probes. If $(P\mid R)$ consists of kernel rows for this new test, then $(PK\mid R)$ consists of kernel rows for the enlarged matrix. At the first stage only $C$ occurs. This induction requires neither a basis of trial symbols nor a complete set of kernel rows. A combination over the finite field is used only inside this rank calculation. The resulting rank bound lifts by a nonzero minor of the original uncompressed matrix.

The [panel elimination](null.hpp) records the pivots and the row operations on the chosen independent rows of each panel. Assign the free coordinates of a kernel vector from the deterministic sampler. In reverse panel order the normalized pivot equations then give its pivot coordinates. Earlier panel columns vanish on the current rows by elimination. The rotation places the discarded pivot rows at the end of the active range in their original order. All products in the forward and reverse solves and in the propagation reduce modulo seventeen. The back substitution has inner dimension at most $60000$, checked in the code, with $60000\cdot16^2<2^{24}$. Propagation reduces in chunks of at most $8192$. The [wave evaluations](coupled.hpp) use the same root extraction and zero-safe logarithms as [degree seven](../../seven/).

## Replay

From this directory run `python3 -IB replay.py` with C++20 and Accelerate or CBLAS. The [independent elimination check](check.cpp) compares the panel ranks with scalar elimination and verifies annihilation by the propagated coefficients on a small two-stage example. The [stage plan](solve.cpp) lists the excess interval, profile (a dash includes the full interval), number of kernel samples retained and a probe budget. A zero budget uses the trial size plus eight for each profile. The [transcript](verify.log) records incremental and cumulative ranks.

The incoming and outgoing witnesses give
$$
\begin{aligned}
 12991+4544+6129+7245+2378&=33287,\\
 12993+13995+18141+36286+18496&=99911.
\end{aligned}
$$
Their sum is $133198$. The full leading-symbol bound uses these two inequalities together with those at the other distinguished counts.
