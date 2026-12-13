# The algebraic differential of the minimal physical twist

Take the flat metric, zero three-form and the constant supersymmetry ghost equal to a pure spinor. Use the classical minimal solution of [Michishita (5.1)](https://arxiv.org/pdf/1606.08171#page=15) over the complex numbers. The linearized differential **at zero momentum** has the following exact result. After removing the Lorentz pairs the space has dimension 1,386, the rank is 309, and cohomology has dimension 768. Its full $SU(5)$ character at each combined mass and residual rotation charge equals that of the [twisted component fields](../even-weights/engineering.md). The block from gravitino antifields to gravitini has rank 35. Retaining it is necessary.

This statement concerns the algebraic reduction of a specified physical action. It does not identify the nonzero-momentum differential or transfer any interaction.

## Constant terms and the Lorentz pairs

Use the [exterior spin convention](../even-weights/physical.md#deriving-the-scalar-action) with vacuum $\epsilon=1$. Denote the eleven directions by $i,\bar i,t$ with $1\le i\le 5$. In this complex frame the nonzero metric entries are $g_{i\bar i}=g_{\bar i i}=g_{tt}=1$. The matrices $\Gamma_i$ create, $\Gamma_{\bar i}$ contract with factor two, and $\Gamma_t$ acts by exterior parity. Thus $\{\Gamma_\mu,\Gamma_\nu\}=2g_{\mu\nu}$. Products with a list of antisymmetric indices use unit-weight antisymmetrization. Pair $u$ of exterior degree $j$ with $v$ by
$$
 (-1)^{j(j+1)/2}[u\wedge v]_{\mathrm{top}}.
$$
This pairing is skew and each Clifford generator is skew adjoint. The overall scale of charge conjugation is immaterial. Bilinears of two vacua with one or two Clifford generators vanish.

The terms in [Michishita (3.16)–(3.19)](https://arxiv.org/pdf/1606.08171#page=8) at zero momentum send a spinor ghost variation $\eta$ to the diffeomorphism and two-form gauge ghosts by
$$
 J\eta=\big(\langle\Gamma_\mu\epsilon,\eta\rangle,
              \langle\Gamma_{\mu\nu}\epsilon,\eta\rangle\big).
$$
The infinitesimal changes in the frame of the two vacuum bilinears are zero because the frame-index one- and two-leg bilinears are zero themselves. The other possible constant terms from (3.19) are the Lorentz action on the vacuum and a gravitino times the vanishing one-leg bilinear. The terms of [Appendices B and C](https://arxiv.org/pdf/1606.08171#page=19) involving higher ghosts give no extra quadratic term. In (B.7) the linear terms require a one- or two-leg bilinear, and (C.4) contains further diffeomorphism ghosts. In the reduced formulas (B.10) and (C.10) each term contains a vanishing bilinear. These observations also show stationarity of the chosen ghost background. At zero momentum the classical bosonic and gravitino kinetic terms give no matrix.

A gravitino $\psi$ induces changes of the metric and three-form by
$$
 B\psi=\left(
 \langle\Gamma_{(\mu}\epsilon,\psi_{\nu)}\rangle,\quad
 \langle\Gamma_{[\mu\nu}\epsilon,\psi_{\rho]}\rangle
 \right).
$$
Here and in $J$ fixed nonzero factors on the separate rows have been suppressed. The same rows determine the transpose maps on antifields.

In frame variables the antisymmetric frame perturbation transforms by the Lorentz ghost with unit coefficient after rescaling, plus the antisymmetric part of the first term of $B$ before symmetrizing. Use its differential as the new Lorentz ghost. The frame perturbation and this differential form an acyclic pair, and the dual pair is also acyclic. Equivalently set the antisymmetric frame variable, the Lorentz antifield and both of their differentials to zero. These four sets of linear equations have invertible pivots on the two frame and two Lorentz slots because the quadratic action pairs the antisymmetric frame antifield with the Lorentz ghost. Their span is a sum of differential pairs. This removes $4\binom{11}2$ slots.

Substitution in the rotation of the spinor ghost can leave an extra map from $\psi$ to $\eta$, proportional to
$$
 L\psi=\sum_{\mu,\nu}\langle\Gamma_\mu\epsilon,\psi_\nu\rangle\,
                 \Gamma^{\mu\nu}\epsilon.
$$
There is no change to the gravitino-antifield square. The nonzero terms of $L$ have either $\mu=i,\nu=\bar i$ or $\mu=t,\nu=\bar i$. Each pairing is already a corresponding metric row because $\Gamma_{\bar i}\epsilon=0$. The image of $L$ is in exterior degrees zero and one, killed by $J$. Thus an equivariant change of the spinor ghost by metric slots removes $L$, with the dual change on antifields. This justifies using only the ranks of $B,J$ and the open gauge block below.

## The open gauge block

Use [(3.21) and (3.22)](https://arxiv.org/pdf/1606.08171#page=8) and the antifield square [(4.16)](https://arxiv.org/pdf/1606.08171#page=12). Only the five-index spinor bilinear survives. With its indices raised it is supported on the five distinct barred indices. In particular one can use the following integer matrix $M$ up to a common nonzero scalar. Write $\pi$ for a permutation of $1,\ldots,5$, $G_{r:s}=\Gamma_{\overline{\pi_r}}\cdots\Gamma_{\overline{\pi_s}}$, and $\mathsf C$ for the map from dual spinors to spinors given by the pairing. The block in vector positions $\mu,\nu$ is
$$
\begin{aligned}
 M_{\mu\nu}=\sum_\pi \operatorname{sgn}(\pi)
 \big[ &-144\,\delta_{\mu,\pi_1}\delta_{\nu,\pi_2}G_{3:5}
       -12\,\delta_{\mu,\pi_1}G_{2:5}\Gamma_\nu \\
      &-12\,\delta_{\nu,\pi_1}\Gamma_\mu G_{2:5}
       +\Gamma_\mu G_{1:5}\Gamma_\nu \big]\mathsf C .
\end{aligned}
$$
All barred generators within any one product anticommute. Thus there are no trace terms in replacing their antisymmetrization by the written product.

[The calculation](zero.py) checks the Clifford and adjoint identities, symmetry of the resulting $352$ by $352$ matrix, and $BM=LM=JL=0$. There are 116 nonzero entries of $M$. Exact rational elimination by output charge gives

| Map | Output charges | Ranks in the same order |
|---|---|---|
| $J$ | $1,3,5$ | $10,5,1$ |
| $B$ | $-6,-4,-2,0,2$ | $10,25,55,26,5$ |
| $M$ | $-7,-5,-3$ | $5,25,5$ |

The rank of $L$ is six and adjoining it to the metric rows gives no increase. With the two dual blocks the total rank is $2(16+121)+35=309$.

## Character check

Use doubled mass $m$ and charge $q$. The physical input list and its duals are the [minimal field table](../walker/cubic.md#complete-linearized-tests). A row of the differential with output weight $(m,q)$ uses inputs of weight $(m+1,q+5)$ and the same $SU(5)$ torus label. For each such block subtract the rank on both ends. For the dual maps use the involution taking $(m,q)$ to $(3-m,-5-q)$ and negating the torus weight. This counts cohomology since adjacent maps compose to zero. Parity equals doubled mass modulo two.

For the twisted comparison begin with the vector, density, potential and scalar at the following doubled masses and charges, respectively,
$$
 (-1,7),\quad (0,0),\quad (-2,8),\quad(-3,15).
$$
Use a holomorphic upper index on the vector and a lower one on the potential. For every subset of $k$ antiholomorphic indices and real degree $t=0,1$, add the corresponding $k$ upper torus weights and the shifts $(k+t,-3k-5t)$. This gives $12\cdot64=768$ components. All 480 distinct nonempty labels, including their multiplicities, agree with the physical calculation. Characters determine these finite-dimensional complex representations.

~~~sh
python -B zero.py | cmp - zero.json
~~~

[Replay](zero.py) · [Ranks and multiplicities](zero.json)
