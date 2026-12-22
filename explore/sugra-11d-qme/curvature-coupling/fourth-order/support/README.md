# Detecting the obstruction at every order by the simple residue

Work at nonzero cubic coupling, set to one by rescaling. Use the strict field-strength jets, zero topological momentum, the volume frame and the [order convention](../README.md#orders-and-the-remaining-group). This calculation concerns the **first unsolved equation**, with the lower vertices fixed. It uses the [punctured cohomology theorem](../../../further-twist/coherence/cohomology.md) for the complex with differentiated vectors, including the higher overlaps.

At order $k\ge2$ the integrated defect has length $m=4+2k$ and weight $10k-5$. Set $W=10k-15$. In ordinary cochains of $E=E(5|10)$ its group is $H^{m+5}(E)_W$ by the [five-translation comparison](../../third-order/constant-forms/tower/translation.md). In the following, “absolute” uses the entire ordinary jet complex. “Relative” means basic for the linear fields $\mathfrak h=\mathfrak{sl}_5$, including the condition of invariance. The relative result below applies at $k=4$. The [horizontal comparison](horizontal.md) treats relative supported classes at $k\ge3$ and gives the same unambiguous test at $k=3$.

**Test.** Take a supported lift of the defect as specified below. Keep only the coefficient of
$$
 \frac{\tau^1\cdots\tau^5}{f_1\cdots f_{10}} .
$$
Here $\tau=X_0$ is the constant vector ghost, and $f_i$ are the ten coordinates of $f=F_0$ in lexicographic order. Write $C$ for the retained tensor. It has exactly $m$ positive slots and weight $W$. Define positive slots as $F_{j\ge1}$ and $X_{j\ge1}$ in the absolute test, or $F_{j\ge1}$ and $X_{j\ge2}$ in the relative test. Orders on forms count derivatives of the field strength. Write $V^n_w$ for the polynomials of length $n$ and weight $w$ in these slots, with closedness and divergence imposed. Vector slots are odd and form slots even. At relative degree use invariants **after** contracting all free indices below.

Let $\partial_a$ differentiate positive jets in spatial direction $a$. Write $D_i$ for the [constant two-form action](../README.md#the-ten-constant-two-form-actions) of the $i$th basis form and $q_+$ for the quadratic derivation on the positive slots obtained from the strict differential by setting $\tau=f=0$ and, in the relative calculation, $X_1=0$. The criterion is
$$
 \boxed{\quad C\in
 \sum_{a=1}^5\partial_a V^m_{W-2}
 +\sum_{i=1}^{10}D_i V^m_{W-1}
 +q_+ V^{m-1}_W .\quad}                                      \tag{1}
$$
At $k=5$ only, include in the right side of the absolute test the simple coefficient coming from a generator of the punctured difference group. Equivalently allow the punctured primitive to vary by that one class. The extra span has dimension **at most one** in this test. No nonzero projection of that generator is presumed.

For every $k\ge2$ the absolute test is necessary and sufficient for a regular primitive in the indicated integrated complex. At $k=4$ the relative test is necessary and sufficient for a regular primitive satisfying the simultaneous derivative and Ward conditions. There is no need to solve for a supported boundary matching any higher poles. Those poles can still be needed to **construct a closed lift**. For an arbitrary preimage under a tenfold product, the [fourth-order kernel calculation](seed.md) bounds the additional column space in (1) by two dimensions. For a $q_+$-closed preimage the [shear insertion calculation](refinement.md) eliminates all extra columns. In particular the tenfold product identifies the positive-slot cohomology at length twelve and weight 25 with the relative obstruction space at length twelve and weight 35.

## Supported lifts

Write $P$ for the absolute ordinary complex. On jets its differential $Q$ is the prolongation of
$$
 QX=-X\cdot\partial X+(F\wedge F)^\sharp/2,\qquad QF=-\mathcal L_X F.
$$
Use polynomial jets here. The density-divergence pairs are contracted on the absolute side as in the [punctured comparison](../../../further-twist/coherence/cohomology.md#removing-translations). The support complex is the augmented Čech complex of $P$ on the ten coordinates, with $P$ at degree zero. Order Čech labels first, and use $\delta+(-1)^pQ$ at augmented degree $p$. Project from the tenfold term to its all-negative Laurent part $T$ in degree ten. This is a quasi-isomorphism by contracting each other Laurent support, as in the [two-loop descent](../../../further-twist/puncture.md). The differential on $T$ applies $Q$ and discards monomials with a nonnegative exponent. This works because the discarded subspace is stable under polynomial multiplication and differentiation. All total degrees in $T$ include the ten.

For the absolute test, lift a polynomial representative $R$ of the defect class to a cocycle in this augmented complex with empty component $R$. This just requires solving the equation on the puncture, including all the overlap equations. The cited punctured theorem in the two adjacent degrees gives the exact sequence
$$
 0\longrightarrow
 \begin{cases}\mathbb C& k=5,\\0&k\ne5\end{cases}
 \longrightarrow H^{m+5}(T)_W\longrightarrow H^{m+5}(P)_W
 \longrightarrow0.                                             \tag{2}
$$
Indeed the punctured defect group is zero, and the exceptional degree-$m+4$ difference class has no polynomial representative by the frame test. The class in the first arrow is represented by including the punctured cocycle with empty component zero. This explains the qualification at five. No choice of cover primitive is required if a cocycle of $T$ is supplied together with a verification of its polynomial image.

For the relative test, ordinary localization in single coordinates need not preserve reductive invariants. Use instead the equivariant lift in the next section. In particular, averaging arbitrary components of a fixed coordinate cover is unnecessary.

## An equivariant complex for the support map

To each $f_i$ adjoin a dual variable $\xi_i$ of degree $-1$, even parity, and its differential $\theta_i$ of degree zero, odd parity. Both have weight one. On
$Z=P[\xi]\otimes\Lambda(\theta)$ use the operator
$$
 \begin{aligned}
 L &= Q+d_\xi + (Q+d_\xi)\langle\xi,f\rangle\,\cdot,\\
 d_\xi&=\sum_i\theta_i\partial_{\xi_i}.
 \end{aligned}                                                  \tag{3}
$$
The last summand acts by multiplication. The exponent has even parity and degree zero. Its differential is odd and closed, proving $L^2=0$ on polynomials. Evaluation $e$ at $\xi=\theta=0$ maps to $P$. Projection $t$ to $T$ takes the top $\theta$ coefficient and uses
$$
 \theta_i\xi_i^a\longmapsto (-1)^a a! f_i^{-1-a}.
$$
Multiply by any original $f$ powers **after** this replacement, then discard nonnegative exponents.

In fact, on the one-coordinate augmented complex the map on the scalar component evaluates at $\xi_i=0$, and on the one-index component uses the displayed formula without discarding powers. The identity
$$
 I_i\big(\theta_i(\partial_{\xi_i}+f_i)h\big)=h|_{\xi_i=0},
 \qquad I_i(\theta_i\xi_i^{a+1})=\partial_{f_i} I_i(\theta_i\xi_i^a)
$$
follows on monomials, with $I_i$ denoting that replacement. In the second identity the derivative acts on the kernel alone. Tensor the ten maps with exterior labels first. The second identity accounts exactly for $\xi_i Qf_i$ when the vertical differential acts on the output, including the Čech sign from crossing the exterior labels. This gives a chain map to the augmented complex whose empty component is $e$ and whose projection is $t$.

Filter by total degree minus the number of $\theta$ labels. The leading operator
$$
 L_+=\sum_i\theta_i(\partial_{\xi_i}+f_i)
$$
has only top cohomology, identified with $T$ by $t$. In one variable $\partial_\xi+f$ is injective by highest $f$ power. Modulo its image reduce $f\xi^a$ to $-a\xi^{a-1}$, leaving exactly the basis $\xi^a$. The replacement above checks independence. Tensor over the ground field. The filtration ranges over eleven steps in each total degree, so $t$ is a quasi-isomorphism. Thus $e\,t^{-1}$ on cohomology is the support-to-polynomial map of (2).

For a linear field $A\in\mathfrak h$ extend insertion $\iota_A$ by $\iota_A\xi=0$ and $\iota_A\theta=A\cdot\xi$, using the action dual to that on $f$. The twisting multiplication anticommutes with insertion because $\langle\xi,f\rangle$ is invariant and horizontal. Both $e$ and $t$ commute with insertions and the linear action. For $t$ this follows also from the residue pairing with polynomials, since the simple-pole volume is invariant and $\xi_i$ acts by differentiation on the residue kernel. The term from inserting in $\theta$ never reaches top degree.

Here is the comparison used for taking basic cochains. The three complexes have the same connection given by their linear ghost, with $\iota_A\omega=A$ for the Lie algebra element represented by the negative Jacobian as in the [curvature transgression](../README.md#relative-and-absolute-obstructions). On the two maps it acts by ordinary multiplication. At fixed weight the complexes are bounded below in degree, since degree plus weight of a jet is nonnegative except for the five translations, and the two new costs are zero and one. The coefficient modules are locally finite rational $SL_5$ modules, including the Laurent row by the divided-pole basis. In the cone of either map separate the exterior linear ghosts using the connection. Filter by total degree less their exterior count. The differential preserving this filtration degree is the linear Lie algebra differential with coefficients in the horizontal terms. Indeed $[L,\iota_A]$ is the linear action, and replacing a linear ghost by curvature increases filtration degree by two. The first page is the invariant horizontal terms tensored with $H^*(\mathfrak h)$ by semisimplicity, taking direct sums of finite-dimensional coefficients. The next differential is the basic differential, by applying the connection decomposition to invariant horizontal representatives. If the cone is acyclic, a class of **least basic degree** on page two in scalar degree zero could neither receive nor support a higher differential. Thus the basic cone is acyclic as well. In particular $t$ is a quasi-isomorphism on basic cochains.

At weight $W=25$ the punctured **absolute** complex is acyclic in every degree. The orbit calculation in the [punctured theorem](../../../further-twist/coherence/cohomology.md#the-orbit-and-the-planar-degrees) fixes the planar weight by $W=5r/2$ independently of degree. At $r=10$ the [planar cohomology](../../../further-twist/coherence/planar.md) vanishes in all lengths. The same bounded filtration applies before passing to integrated symbols. Consequently $e$ is a quasi-isomorphism at this weight, and so is its basic restriction by the cone argument. In particular
$$
 H^{17}(T_{\rm basic})_{25}
 \xrightarrow{\ e\,t^{-1}\ }H^{17}(E,\mathfrak h)_{25}
 \cong H^{12}(S)_{35}.                                       \tag{4}
$$
Here $S$ is the [simultaneous Ward complex](../STRONG.md). For the test take a basic $Z$ cocycle with polynomial image in the prescribed class and project by $t$. It exists by (4). A change by a basic polynomial boundary can also be lifted as a boundary, by lifting the primitive unchanged into $Z$ and applying $L$. This construction uses the fixed-weight comparison, without assuming that taking invariants commutes with the coordinate cover.

## Why higher poles drop out

We compute $e\,t^{-1}$ on cochains. First consider the absolute comparison. Split $L_+$ by taking $i$ to be the normalized top-$\theta$ section with no $f$ in its coefficients. Choose this one-variable homotopy $h$ on top terms, zero on scalars,
$$
 h(\theta\xi^a)=0,\qquad
 h(\theta f^l\xi^a)=
 \sum_{j=0}^{\min(a,l-1)}
 (-1)^j\frac{a!}{(a-j)!}f^{l-1-j}\xi^{a-j}\quad(l>0).
$$
The identity $L_+ h+h L_+=1-it$ is telescoping. For a tensor product use the sum over factors of $it$ on earlier factors, $h$ at the indicated factor and identity later, with the exterior sign. Thus $h^2=0$, $th=hi=0$. For $N=L-L_+$, the chain lift is
$$
 J_T=\sum_{j=0}^{10}(-hN)^j i .
$$
Each step removes at least one exterior label. Indeed $tJ_T=1$, $hJ_T=0$ and $hLJ_T=0$ by the contraction identity. Both $LJ_T$ and $J_T Q$ have the same $t$ projection and satisfy the two zero conditions. Their difference equals $-hN$ applied to itself and hence vanishes. We use this lift on absolute cochains only, including the images of basic cochains. The basic comparison (4) uses the equivariant roof. A [second splitting](horizontal.md) works on basic cochains themselves.

Count
$$
 \#\tau+\deg_f-\deg_\xi .
$$
On the section the only terms with negative powers have been converted to auxiliary variables. A term with $s$ translations and total pole order $10+b$ starts at $s-b\le5$. Each $h$ lowers this count by one. Each $N$ raises it by at most one. The shifts follow directly from the jet formulas.

* On positive letters, the terms of rise one are the transport $-\tau^a\partial_a$ and $\sum_i f_i D_i$. On $\tau$ only the quadratic form term has rise one.
* On $f$, transport $-\tau^a F_{1,a}$ and the linear action preserve count. Multiplication by $\langle\xi,Qf\rangle$ also preserves count.

To reach the five-translation coefficient after applying $e$ requires equality throughout. Thus $s=5$, $b=0$, all ten steps have rise one before the homotopy and the final $f$ power is zero. In particular no $\xi$'s are created. The only paths using the quadratic replacement of $\tau$ that can reach five translations again contain at least one positive-jet transport. They vanish modulo positive total derivatives. Indeed all the factors with rise one treat the $f$'s as coefficients, and $\partial_a$ commutes with the $D_i$ on positive jets. Every such term retains its outer spatial derivative.

Only the ten $f_iD_i$ actions remain. On $\xi$-degree zero the one-coordinate homotopy removes a factor $f_i$ and the corresponding $\theta_i$. For the ordered tensor homotopy the only complete path removes labels $10,9,\ldots,1$. At a step of exterior length $l$ the minus sign, passage through $l+5$ odd factors and deletion sign $(-1)^{l-1}$ multiply to $-1$. The ten signs cancel.

For clarity, the unaveraged absolute formula, with $\pi$ the top translation coefficient modulo derivatives, is
$$
 \pi e J_T(P_T)=D_1\cdots D_{10}C                              \tag{5}
$$
for every supported cochain $P_T$ with retained coefficient $C$. There are no derivatives of the original denominators on the right. In the relative case the unaveraged lift can be applied to the image in the absolute complex. Formula (5) computes the integrated absolute image, which suffices to test zero by the fourth-order edge injection. This is the point where one must use the full differential, including terms differentiating $f$, before reducing to the simple pole.

## Proof of the criterion

The simple coefficient of $Q$ applied to a supported cochain of one degree less ranges over exactly the right hand side of (1). To check this take the top translation coefficient.

1. With four translations, only transport on the positive jets can reach five translations and simple poles. Transport differentiating $f$ raises the pole order. The outputs are arbitrary total derivatives with the five possible missing directions.
2. With five translations and simple poles one obtains $q_+$, up to the common ordering sign. The linear action on the translation volume and on the simple-pole volume has trace zero. Quadratic terms on $\tau$ lose a translation.
3. With five translations and one extra pole the single $f_i$ in the positive-slot action removes precisely that pole. These are the ten $D_i$ columns. With more poles no term reaches the simple coefficient.

Each source is free to vary separately, with no closedness condition on the proposed boundary. For the basic calculation the same assertion follows by equivariance of the contracted columns and exactness of invariants. In particular the $q_+$ column is taken on raw positive slots. One need not first define a differential on a quotient by total derivatives alone.

If the polynomial class is zero, (2) or (4) makes the supported lift a boundary after the indicated possible adjustment at five. This gives necessity. Conversely, if (1) holds, subtract a supported boundary with just these three source types, and at five first subtract the indicated punctured ambiguity if needed. The remainder has zero simple coefficient. Its polynomial image has zero cohomology by (5) and the translation comparison. For the relative case apply also the edge injection. This proves sufficiency.

Equivalently, quotient $V^m_W$ first by positive total derivatives and the ten $D_i$ images. The simple projection is surjective on these cochain spaces, and its composite with $Q$ is $-q_+$ of the simple projection modulo those images. Applying this to $Q$ of a realizing cochain for either image shows $q_+$ preserves their sum. Thus there is an induced differential. In the absolute test (2) and (5) exhibit the affine obstruction group as a direct summand of the cohomology of this positive-slot quotient, after dividing out the possible exceptional line. The splitting on the image is the tenfold product. It is well defined on the quotient by the balanced anticommutator and commutation with spatial derivatives. It respects the differential by (5), the chain identity for $J_T$ and $\pi Q=-q\pi$ for the integrated differential $q$. For relative cochains the zero test above suffices. The positive orders allow the product in (5) to be evaluated on included basic cochains. No degeneration of a pole-order spectral sequence is assumed.

## Finite sizes and the remaining computation

Let $s$ count translations, $l$ linear ghosts, $x$ higher vector jets and $y$ positive forms. In the relative row $l=0$. At supported total degree $d$,
$$
 s+l+x+y=d+b,\qquad 2x+y\le W+2s-10-b,\qquad
 2b+x\le W-d-10+3s+l .
$$
Here $0\le s\le5$, $0\le l\le24$. Individual jet weights are bounded by $W+2s-10-b$. All three degrees needed for linear algebra are finite, and the lift (3) uses at most ten homotopy steps. At $k=4$, the relative row at degrees $16,17,18$ has $b\le7,6,6$ respectively. For the actual test (1) the tensor is a positive twelve-input tensor of weight 25. This yields the sharper **incoming** list

| Input in the support row | Positive length | Positive weight |
|---|---:|---:|
| Four translations, simple poles | 12 | 23 |
| Five translations, simple poles | 11 | 25 |
| Five translations, one squared pole | 12 | 24 |

There is a finite implementation without an unbounded search in $Z$. For an ordinary polynomial representative $R$, solve
$$
 \begin{pmatrix}Q_T&0\\ eJ_T&Q\end{pmatrix}
 \begin{pmatrix}P_T\\ A\end{pmatrix}
 =\begin{pmatrix}0\\ R\end{pmatrix},
 \qquad
 P_T\in T^{m+5}_W,\qquad A\in P^{m+4}_W .
$$
Use the [horizontal homotopy](horizontal.md) in the relative calculation. The upper equation imposes closedness and the lower equation identifies the lift. The ordinary polynomial spaces here are also finite, since there are a fixed number of jets and their individual weights are bounded below by $-2$. At the exceptional absolute order five, the same homogeneous block with $R=0$ supplies the possible extra column by simple projection modulo (1). A certificate of nonvanishing is a linear functional on the retained tensors killing the three incoming images and any exceptional column, with value one on $C$. Such a functional exists whenever the test fails by finite-dimensional duality. If a coherent primitive off the origin is already available in the absolute complex, its last alternating overlap supplies the absolute test tensor directly, using the five-translation comparison. The ordinary Čech homotopy need not be run on the relative quotient. The certificate below tests the algebraic reduction. The value of this tensor for $R_4$ remains undetermined. The marked two-loop integral and the tree terms must still be assembled on unrestricted jets or a corresponding coherent lift produced. In particular no fourth-order cancellation or all-order existence claim follows here.

Run the auxiliary checks from this directory.

```sh
python3 -IB residue.py | cmp - residue.log
```

[Exact checks](residue.py) · [Output](residue.log) · [Relative calculation](horizontal.md) · [Kernel bounds](seed.md) · [Shear insertion](refinement.md)
