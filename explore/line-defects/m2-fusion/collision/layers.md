# Which subspaces of colliding lines are invariant?

Take the [polynomial extension](fusion.md) at
$\epsilon_2=\sigma j\epsilon_1\ne0$, $j\ge2$, $K\ge2$.
Let $N=mj+n$, $h=\lfloor N/j\rfloor$. Denote the space
of signed polynomial states on $X_{r,j}(N)$ by $F_r$,
where $r$ counts marked clusters. In particular $F_0$ is the
original space of simultaneous invariants. There are surjections
$$
 F_0\longrightarrow F_1\longrightarrow\cdots
        \longrightarrow F_h\longrightarrow0                       \tag{1}
$$
obtained by restricting any $j$ of the remaining singletons
to a new cluster. The sign is the site exchange character
in [(2)](fusion.md). A state is counted before division by
the gauge factor.

For $\sigma=1$ or $j\le K$ every arrow has simple, nonzero
kernel for the **full** [GRZ](https://arxiv.org/abs/2309.16929v3)
algebra. The submodules of $F_m$ are exactly the kernels of
the composites $F_m\to F_r$ for $m\le r\le h+1$, with
$F_{h+1}=0$. Thus its length is
$$
                      h-m+1=1+\lfloor n/j\rfloor .
$$
If $\sigma=-1$ and $j>K$, all $F_r$ with $r>0$ vanish and
$F_0$ is simple.

For the [physical inputs](../regular.md) the same result holds
when $e\ne0$, because all $t_{k,l}$ then belong to the algebra
of inputs. At $\sigma=-1$, $j=K$ this inference fails. The
[physical invariant spaces](determinant.md) then depend on
arbitrary vector subspaces of polynomials in determinant centres.

## Before taking invariants

Write $P=\mathbb C[x_1,\ldots,x_N]$ and $I_r$ for the reduced
vanishing ideal of $X_{r,j}(N)$, including $I_0=0$, $I_{h+1}=P$.
For the ordinary rational Cherednik algebra of $S_N$ at
parameter $1/j$, the polynomial representation has exactly
the submodules
$$
              0=I_0\subset I_1\subset\cdots\subset I_{h+1}=P .
$$
This uses [Etingof–Stoica, Theorem 5.10 (i), (iii), (iv) and
the proof after Lemma 5.12](https://arxiv.org/abs/0901.4595v3),
also stated in [Berkesch Zamaere–Griffeth–Sam, Theorem 2.6](https://arxiv.org/abs/1303.4126v2).
The numerator one in the parameter is essential for the use
of reduced ideals.

Write $V=\mathbb C^K$, and let $H$ be the extended Cherednik
algebra of GRZ §2.2 at our numerical parameters. Its
simultaneous swap is $s_{il}$ and its spin swap $P_{il}$.
The change of generators
$$
 \tau_{il}=\sigma P_{il}s_{il},\qquad D_i=y_i/\epsilon_2
$$
identifies $H$ with the tensor product of the ordinary algebra
and $\operatorname{End}(V^{\otimes N})$. Indeed $\tau$ commutes
with every spin matrix and permutes the coordinates and the
$D_i$. The latter commute, as do the coordinates, and
$$
 [D_i,x_l]=\tau_{il}/j\quad(l\ne i),\qquad
 [D_i,x_i]=1-\frac1j
        \sum_{\substack{l\ne i\\\mathrm{sites}}}\tau_{il}.
$$
These are the ordinary relations. The reverse substitutions
give all the extended relations. In the representation the
$D_i$ are exactly the unsigned Dunkl operators in
[the polynomial gauge](fusion.md). Matrix units on the spin
tensor now show that the only $H$-submodules before projection
are $I_r\otimes V^{\otimes N}$.

## Projection and survival of a layer

Let $E$ average the simultaneous permutations and let
$M=(P/I_m)\otimes V^{\otimes N}$. By GRZ Lemma 2.2.1 the
mode map surjects onto $EHE$ since $\epsilon_2\ne0$.
For any submodule $L$ of $EM$,
$$
                     E(HL)=(EHE)L=L .
$$
Thus all submodules arise by projecting members of the chain.
The averaging is exact. In particular it preserves the
surjections in (1) and the projected factors are simple or zero.

At a generic point of $X_{r,j}$ with $r$ blocks and all other
positions distinct, a stabilizer-fixed spin is any tensor in
the symmetric or exterior block powers and the remaining
defining factors. If this space is nonzero, prescribe a nonzero
such value at the point, zero on the other points of the orbit
and zero on $X_{r+1,j}$. Polynomial interpolation is possible
since these are disjoint closed sets. Averaging keeps the
prescribed value up to the nonzero stabilizer fraction.
This detects the projected layer $I_{r+1}/I_r$. If a block
requires $\bigwedge^j V=0$, every equivariant section vanishes
on the dense separated locus.

In [the global description](global.md) the kernel of a single
arrow imposes vanishing whenever $j$ singleton positions agree.
Then exchanging a marked and a spare block equates two zeros.
For $n<j$ there is no further restriction. These conditions
describe the individual simple kernels without choosing a lift
to the $N$ original variables.
