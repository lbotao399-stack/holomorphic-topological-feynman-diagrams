# The integral gauge levels split the K3 flux solutions

Take [Aspinwall and Kallosh, (19)–(25)](https://arxiv.org/pdf/hep-th/0506014#page=7) on $S_1\times S_2$ with only the real flux
$$
 G=\frac{T_{\mathrm{M2}}G_4}{2\pi}
 =\operatorname{Re}(\gamma\Omega_1\wedge\overline{\Omega}_2),\qquad
 \frac12\int G^2+N_{\mathrm{M2}}=24 .
$$
Here $\Omega_i$ is the holomorphic two-form of the indicated K3 surface. The [curvature charge](k3.md) and [cubic coupling](levels.md) use the relative sign in the [two-loop comparison](../walker/calibration.md). The shift $p_1/4$ has integral periods on each K3.

The thirteen surface pairs with $N_{\mathrm{M2}}=0$ have identical nonzero vector masses and identical integrated parallel flux terms at fixed volumes. The **integral** Chern–Simons form on the quotient by its radical has four different types. Denote the off-diagonal entries of the two hyperbolic planes by $-d_1,-d_2$, with $d_1,d_2>0$ and $d_1$ dividing $d_2$.

| $(d_1,d_2)$ | Surface pairs | Order of the discriminant group | Example in the notation of Table 1 |
|---|---:|---:|---|
| $(1,1)$ | 8 | 1 | $[3\,0\,3],[2\,0\,2]$ |
| $(1,2)$ | 3 | 4 | $[3\,0\,3],[1\,0\,1]$ |
| $(1,3)$ | 1 | 9 | $[2\,0\,1],[2\,0\,1]$ |
| $(2,2)$ | 1 | 16 | $[2\,2\,2],[1\,1\,1]$ |

For total integral flux with a primitive $(1,1)$ contribution, the [rank-three classification](rank_three.md) uses the saturated image on each factor.

## Integral normalization

Write $q=\int G^2/2$. The two transcendental planes are the real spans of the real and imaginary parts of the holomorphic forms. For their primitive integral bases $(p_i,q_i)$, use the Gram matrices and periods
$$
 Q_1=\begin{pmatrix}2a&b\\ b&2c\end{pmatrix},\quad
 Q_2=\begin{pmatrix}2d&e\\ e&2f\end{pmatrix},\quad
 \Omega_i=p_i+\tau_i q_i,\quad
 \tau_1=\frac{-b+\mathrm i\sqrt{\det Q_1}}{2c},\quad
 \tau_2=\frac{-e+\mathrm i\sqrt{\det Q_2}}{2f}.
$$
The triples in the table are $[a\,b\,c],[d\,e\,f]$. Let $N$ be the integral coefficient matrix of $G$ in the tensor product of these two bases. Since the real and imaginary parts on each side are orthogonal with equal norm, the matrix in orthonormal bases is a rotation times $\sqrt q$. Conversely every such rotation is obtained by a phase of $\gamma$. Hence
$$
 NQ_2N^{\mathsf T}=q Q_1^{-1},\qquad
 \det N=\frac q{\sqrt{\det Q_1\det Q_2}}>0.
$$

In the [filling calculation](levels.md) the cubic term has coefficient $-2\pi/6$. Inserting the background in any of its three slots gives the level pairing $-\int\omega_i\wedge\omega_j\wedge G$ for integral two-forms $\omega_i,\omega_j$. The diagonal blocks vanish by bidegree on the product. On either side the map from $H^2(S_i,\mathbb Z)$ to the two pairings with $p_i,q_i$ is onto. Indeed every integer functional on a primitive sublattice extends, and the K3 lattice is unimodular. The kernel has rank twenty. Choosing lifts of the two dual basis elements gives the quotient pairing
$$
 K=\begin{pmatrix}0&-N\\-N^{\mathsf T}&0\end{pmatrix},
 \qquad d_1=\gcd(N_{11},N_{12},N_{21},N_{22}),\qquad
 d_2=\frac{\det N}{d_1}.
$$
Restricting the photons to the integral period bases would instead insert $Q_1 N Q_2$ and change the line charges. Independent integral basis changes on the two sides put $N$ in Smith form. The discriminant group, the cokernel of $K$ on this quotient, is $(\mathbb Z/d_1)^2\oplus(\mathbb Z/d_2)^2$.

For each plane the topological action is $-d_i\int A\wedge dB/(2\pi)$ with gauge periods $2\pi$. A unit $A$ line gives $\int dB=2\pi/d_i$ on a positively oriented linking disk. The linking phase of a unit $B$ line is $\exp(2\pi\mathrm i/d_i)$. This is the abelian Chern–Simons sector from the classical reduction. Screening by dynamical charged objects and quantum level shifts are separate issues.

## Local comparison

The [Maxwell term](levels.md#integral-form-and-propagating-modes) contributes, on the two real period planes, the positive metric
$$
 \frac{\operatorname{diag}(V_2Q_1,V_1Q_2)}
 {2\kappa_{11}^2 T_{\mathrm{M2}}^2}.
$$
Here one can use the period bases over the reals, with off-diagonal level block $-Q_1NQ_2$. The other forty directions are Hodge-orthogonal to the planes. The mass operator in external product-metric units is
$$
 -(2\pi\ell_p)^3
 \begin{pmatrix}0&NQ_2/V_2\\N^{\mathsf T}Q_1/V_1&0\end{pmatrix},
 \qquad
 M^2=\frac{q(2\pi\ell_p)^6}{V_1V_2}I_4 .
$$
There are two modes of each helicity. The [mass comparison](k3_mass.md) derives the coefficient directly from the eleven-dimensional Maxwell equation and checks it on the metric moduli. In the [parallel frame](k3.md#primitive-22-flux-and-an-integral-test), $m=f_1=0$ and $f_2=f_3$ with $4f_2^2=q(2\pi\ell_p)^6/(V_1V_2)$. Therefore the two integrated local flux terms before multiplication by $b_1 T_{\mathrm{M2}}$ are
$$
 8512 f_2^4(768\pi^2)(V_1+V_2),\qquad
 \frac{2994970503176}{405} f_2^8 V_1 V_2 .
$$
Neither distinguishes the four integral levels at the same $q,V_i$. These terms use the unwarped action basis and do not constitute a corrected scalar potential.

## Finite calculation and period checks

Use $1\le q\le24$, $|b|\le c\le a$, $|e|\le f\le d$, with nonnegative off-diagonal entry at equal diagonal entries. Since $\det Q_1\ge3ac$ and $\det Q_2\ge3df$, each determinant is bounded by $q^2/3$. Both Gram matrices dominate the identity by diagonal dominance. Thus both rows of $N$ have squared norm at most $q$. The [first enumeration](k3_levels.py) uses these bounds in the matrix equation. For an independent enumeration set $x=N_{11}$ and $u=N_{12}$. The first row of the period expansion gives
$$
 \gamma=x+\frac{\mathrm i(2fu+ex)}{\sqrt{\det Q_2}},\qquad
 (dx^2+exu+fu^2)\det Q_1=qc .
$$
Use $x^2+u^2\le 2qc/\det Q_1$, then take the real parts of $\gamma\tau_1$ and $\gamma\tau_1\overline{\tau}_2$ and require integrality. The two lists agree on all 282 matrices before simultaneous conjugation, with the two shapes unordered. The [full lattice check](k3_levels.log) uses the K3 lattice $U^3\oplus(-E_8)^2$ where $U$ has matrix $\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$. In the first two copies with bases $e_i,f_i$, take $p_1=e_1+a f_1$, $q_1=b f_1+e_2+c f_2$, and likewise for the second surface. The 44-dimensional Smith computation gives the displayed levels twice each and forty zeros throughout.

[Table 2 of Braun, Kimura and Watari v1](https://arxiv.org/pdf/1401.5908v1#page=11) lists 66 charge and pair labels after factor exchange and simultaneous conjugation. The [period check](table2.py) recovers those labels. There are two discrepancies in the $\gamma$ column using the definition $|\gamma^{(6)}|^2=4/3$ below Table 1 and $q=|\gamma|^2\det Q_1\det Q_2/(4cf)$.

| Charge | Pair | Printed $\gamma$ | Charge from that value | Values giving the indicated charge |
|---:|---|---|---:|---|
| 18 | $[2\,2\,2],[1\,1\,1]$ | $2\gamma^{(6)}$ | $12\cdot3\cdot(16/3)/8=24$ | $\mathrm i\sqrt3\,\gamma^{(6)}$ |
| 22 | $[3\,{-1}\,1],[6\,2\,2]$ | $\pm2\mathrm i\sqrt{11}$ | $11\cdot44\cdot44/8=2662$ | $\pm2\mathrm i/\sqrt{11}$ |

With these replacements [all 66 sets of matrices agree](table2.log).

There is also a boundary identification on the ten rows with opposite signs of $b,e$. Each has a factor $[a\,{-c}\,c]$. The oriented change of basis $p_i\mapsto p_i+q_i$ on this factor, keeping the second basis element $q_i$ fixed, gives
$$
 P=\begin{pmatrix}1&0\\1&1\end{pmatrix},\qquad
 P^{\mathsf T}\begin{pmatrix}2a&-c\\-c&2c\end{pmatrix}P
 =\begin{pmatrix}2a&c\\c&2c\end{pmatrix}.
$$
On the second factor the corresponding map $N\mapsto N P^{-\mathsf T}$ is a bijection on the two full flux lists. The ten bijections leave 56 charge and surface labels, with level counts $39,9,3,1,1,3$ for $(1,1),(1,2),(1,3),(1,5),(1,7),(2,2)$ respectively. These count labels, with the different choices of flux on a given label grouped together.

Use Python and python-flint.

~~~sh
python3 -IB k3_levels.py | cmp - k3_levels.log
python3 -IB table2.py | cmp - table2.log
~~~
