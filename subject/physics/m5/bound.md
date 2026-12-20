# How many screened three-point functions can survive?

Work at the [coprime stack ratio](fusion.md) $N,M\ge2$, $q=N+M$, $t=N/q$. In units of the endpoint charge $p=-c'$ the incoming weights at one and zero are $\lambda,\mu$ and the transmitted weight is $\nu$. Initially all three are level-$M$ dominant root weights of $\mathfrak g=\mathfrak{sl}_N$. Remove the free centre. Denote the finite simple representation of highest weight $\lambda$ by $E_\lambda$.

We will leave **both outer legs Verma** and impose only a quotient of the Verma module at one. The resulting space of three-point Ward functionals has dimension at most
$$
 \boxed{\dim E_\lambda[\nu-\mu]} ,
$$
the ordinary weight multiplicity. It contains the pullbacks of all simple intertwiners and of the [screened periods](valleys.md). For one segment on every adjacent pair, $\lambda=\theta=e_1-e_N$, the upper bound is one on a nonzero root step and $N-1$ on the diagonal. [The wall relations](walls.md) reduce the diagonal bound to the exact simple multiplicity.

## The module at one

Use the ordered monic Miura product at the shifted affine level
$$
 k+N=t^{-1}=\frac qN,\qquad
 \frac{\kappa}{p^2}=t^{-1},\qquad \frac{d}{p}=t^{-1}-1 .
$$
Indeed the diagonal traceless currents $J_j/p$ have this pairing times the sheet projector. Dividing the ordered first-order factors by $d$ gives the same fields as in [the first realization](simple.md#the-shifted-affine-level). In particular the universal principal $\mathcal W$-algebra acts by these fields, with the same stress tensor. The monic charge $\beta=p\lambda/d$ corresponds to central character $\gamma_{\lambda-t^{-1}\rho}$ by [the zero-mode conversion](simple.md#from-the-central-character-to-the-sheet-momenta). Here $\rho$ is the Weyl vector and $\gamma_\eta$ evaluates central elements on the finite Verma module of highest weight $\eta$, hence depends on the Weyl orbit of $\eta+\rho$.

Induce $E_\lambda$ to the affine algebra at $k$ with positive loops acting trivially on it. Denote this induced module by $\mathbb V_\lambda$ and its degree-zero principal plus reduction by $\mathcal T_\lambda$. We need the two maps
$$
 \mathcal W\text{ Verma}\ \twoheadrightarrow\ \mathcal T_\lambda
 \ \longrightarrow\ \text{Fock}(p\lambda)
$$
with nonzero composite on the highest line, and the surjection from $\mathcal T_\lambda$ to the simple module with this top.

Here is the exactness check at this rational level. In the integral weight coset the integral affine roots have loop powers divisible by $N$. In the [clean twist argument](simple.md#why-the-reduction-is-exact-and-preserves-the-needed-modules) the denominator is now $N$ and every finite positive root has height less than $N$. Thus [Dhillon, Corollary 4.6.1, Proposition 5.3.1 and Theorem 3.5.6](https://arxiv.org/abs/2109.12698v1) give exact plus reduction on the Iwahori heart in this coset. The shifted finite coordinates after the twist are
$$
 w_0\big(\lambda+(1-t^{-1})\rho\big)
 =w_0\big(\lambda-(M/N)\rho\big)
$$
with $w_0$ the reversing permutation. Their pairwise differences are nonintegral since $\gcd(N,M)=1$. This satisfies finite antidominance in Theorem 3.5.6, which excludes strictly positive **integral** pairings. Hence the affine Verma, its induced quotient and its simple quotient give a $\mathcal W$ Verma, a cyclic quotient and the nonzero simple quotient in that order.

Independently, the loop powers in [Arakawa, (385)](https://arxiv.org/abs/math/0506056v4) range from one through the root height, hence none are divisible by $N$. Theorems 9.1.3–4 and Proposition 9.2.3 give exactness on the block, the nonzero simple and the same central character. The Verma assertion uses the clean twist above, in view of Remark 9.2.2 there.

The affine Wakimoto module of weight $\lambda$ has horizontal grade zero equal to the finite contragredient Verma. It contains $E_\lambda$, killed by positive loops. Induction gives an affine map from $\mathbb V_\lambda$ to that Wakimoto module. This uses only the grade-zero calculation at the start of the proof of [Arakawa–Frenkel, Proposition 3.4](https://arxiv.org/abs/1807.01536v3). Their resolution assumes irrational level and is unnecessary here.
On the reduction complexes the highest vector times the ghost vacuum maps to the corresponding vector. It is closed by the highest-weight conditions. The Wakimoto differential is the standard part plus the character term. The standard part has cohomology only in degree zero, the Cartan Fock module with this vector on top, by [Arakawa–Frenkel, Section 3.1 and Lemma 3.2](https://arxiv.org/abs/1807.01536v3). The character term lowers old loop degree and finite root height by one by [Arakawa, (167), (169)–(170)](https://arxiv.org/abs/math/0506056v4). If this vector had a primitive, the highest positive loop-degree piece of the primitive would be closed for the standard part in cohomological degree $-1$. Subtract a full boundary to lower its loop degree. At loop degree zero this would contradict the nonzero Fock top. Thus the reduced map is nonzero.

For the order of the sheets, take finite height relative to the highest vector. Standard cohomology lies at height zero. The subcomplex of negative heights and the quotient by nonpositive heights are acyclic by the same descent on nonnegative old loop degree. Projecting the nonpositive subcomplex to height zero therefore computes reduction. In the vacuum this keeps precisely the corrected diagonal currents of (3.2) in the [lower triangular determinants](https://arxiv.org/abs/1403.1017v3), since each strictly lower entry has negative height. This gives the ordered Miura action (3.3), also on the Fock module by the same projection.  Its ground weight is
$$
 \frac{\|\lambda-(M/N)\rho\|^2-\|(M/N)\rho\|^2}{2t^{-1}}
 =\frac t2\|\lambda\|^2-(1-t)\langle\rho,\lambda\rangle .
$$
This is the conformal weight of the reduced generator, so its image lies on the Fock ground line. No injectivity of the induced map is required.

## From Ward identities to the two central actions

At one use $\mathcal T_\lambda$, at zero the Verma of top $\mu$ in charge units, at infinity the Verma induced from the contragredient of the transmitted top $\nu$. The Ward identities mean the vanishing of the sum of contour actions for every vacuum field and every rational test regular off these three points. In the coordinate at infinity use the contragredient action. Simple intertwiners pull back injectively by the three surjections, since their matrix elements at one determine all separation powers by dilation. In the Fock calculation use the maps from the two incoming modules and evaluate the outgoing Verma on the restricted dual of the transmitted Fock space using its top covector. The adjoint action is understood here, so the zero-mode eigenvalues **transmitted** through a contour are those of $\nu$. The screening residue kills the entire vacuum algebra. Its zero mode acts by the vertex product rule and kills each [ordered generator](screening.md). Thus the integrated Ward identities apply also to composite fields.

A functional is determined by its restriction to the two outer tops and arbitrary states at one. For a field of weight $s$, move a negative mode of index $-j$, $j>0$, off zero using $z^{s-1-j}$. At infinity its index in the local coordinate is $j$. Lower-weight terms from the coordinate change by the positive Virasoro mode $L_1$ have that same grade change. Remaining terms act at one. The sum of the outer grades strictly falls. Invert the coordinate for the other leg and induct.

Let $A(\mathcal T_\lambda)$ denote the Frenkel–Zhu bimodule. On the two tops the three tests
$$
 \frac{z^s}{(z-1)^2},\qquad
 \frac{z^s}{z-1},\qquad
 \frac{z^{s-1}}{z-1}
$$
at one give respectively the defining circle product and the left and right products. Indeed the first has no residue at either outer top. The second transmits the zero mode at infinity, the third picks up minus the zero mode at zero. The orders at the other ends exclude any additional terms. The functional therefore factors through
$$
 \mathbb C_{\gamma_{\nu-t^{-1}\rho}}\otimes_{Z}
 A(\mathcal T_\lambda)\otimes_{Z}
 \mathbb C_{\gamma_{\mu-t^{-1}\rho}},
 \qquad Z=Z(U(\mathfrak g)),
$$
where $\mathbb C_\gamma$ is the one-dimensional central module. This gives an upper bound without a surjectivity assumption on the three-point map.

## Finite reduction

By [Arakawa, Proposition 5.1, (23), Lemma 6.2, Theorem 8.1 and Section 10](https://arxiv.org/abs/1211.7124v3),
$$
 A(\mathcal T_\lambda)=H^0_f(A(\mathbb V_\lambda)),\qquad
 A(\mathbb V_\lambda)=E_\lambda\otimes U(\mathfrak g).
$$
Here $f$ is principal nilpotent. The induced module is in the category of locally finite horizontal action required by Theorem 8.1. The second equality uses the regular right action and diagonal left action. In the original grading the right current product inserts the mode of index $-1$ and the left-minus-right action inserts index zero. These generate the indicated map, which is an isomorphism on associated gradeds by (23), the ordered negative-mode basis and Lemma 6.2(i). Section 10 identifies the reduced algebra with $Z$ by $z\mapsto z\otimes1$.

For clarity about the direction of the grading shift, take $\xi$ the current of $2\rho$ using the sheet metric. In [Section 5, (22)](https://arxiv.org/abs/1211.7124v3) use
$$
 \Delta(z)=z^{\xi_{(0)}/2}\exp\left(
 -\sum_{\substack{j\ge1\\\mathrm{positive\ modes}}}
 \frac{\xi_{(j)}}{2j}(-z)^{-j}\right).
$$
Here $\Delta(1)$ goes from **new to old**, reversing the arrows printed in Proposition 5.1. Indeed if $\xi_{(0)}A=2l A$ and $\Delta(z)A=z^l\sum_{\substack{j\ge0\\\mathrm{series}}}z^{-j}u_j A$, then
$$
 \mathrm{wt}_{\rm new}(A)+l-j=\mathrm{wt}_{\rm old}(u_j A).
$$
Thus $\Delta(1)Y(A,z)=Y(\Delta(1+z)A,z)\Delta(1)$ converts all three shifted products to the old ones. On a Cartan current $H$ it adds $k\langle\rho,H\rangle$ to the class, in agreement with [the new-to-old map (231)](https://arxiv.org/abs/math/0506056v4). On root currents it adds zero. In particular the positive nilpotent currents in the reduction differential are unchanged. The bimodule in Theorem 8.1 can therefore be computed with the regular right action above.

Write $\chi$ for the principal Whittaker character of the strictly upper triangular algebra $\mathfrak n_+$, and $\mathrm{Wh}_\chi$ for simultaneous eigenvectors of character $\chi$. Put $\eta=\mu-t^{-1}\rho$. Proposition 3.4 and (14) of the same source first take the right Whittaker quotient and then the left Whittaker vectors. After right central specialization this gives
$$
 \begin{aligned}
 Y_\eta&=\big(U(\mathfrak g)\otimes_{U(\mathfrak n_+)}
                     \mathbb C_\chi\big)\otimes_Z\mathbb C_{\gamma_\eta},\\
 A(\mathcal T_\lambda)\otimes_Z\mathbb C_{\gamma_\eta}
       &=\mathrm{Wh}_\chi(E_\lambda\otimes Y_\eta).
 \end{aligned}
$$
Indeed $x-\chi(x)$ acts locally nilpotently after the right Whittaker quotient for each $x\in\mathfrak n_+$, also after tensoring with the finite module. Skryabin's equivalence there makes left Whittaker vectors exact. Taking the cokernel of the finitely many right central relations therefore commutes with this operation. The same equivalence sends the simple central module to the simple module $Y_\eta$.

## A dual Verma test

Use the transpose anti-involution $\tau$ of $\mathfrak g$ and denote the full algebraic dual with transposed action by $(-)^{\tau,*}$. In the finite Verma module $M_\eta$ with generator $v_\eta$ the functional
$$
 u_-v_\eta\longmapsto\chi(\tau u_-),\qquad
 u_-\in U(\mathfrak n_-),
$$
uses the multiplicative extension of $\chi$. It is a Whittaker vector, nonzero on $v_\eta$, with central character $\gamma_\eta$. Transposition fixes the centre by the Harish-Chandra projection. Simplicity gives an embedding $Y_\eta\hookrightarrow M_\eta^{\tau,*}$. The nondegenerate contravariant form on $E_\lambda$ now gives
$$
 E_\lambda\otimes Y_\eta\ \hookrightarrow\
 (E_\lambda\otimes M_\eta)^{\tau,*}.
$$
Filter the tensor product inside the dual by inducing a Borel flag of $E_\lambda$ tensored with the highest line. The tensor identity for induction gives one factor $M_{\eta+\xi}$ for each occurrence of a weight $\xi$ of $E_\lambda$. On each dual factor a Whittaker vector is determined by its value on the generator, by the displayed formula. Restrict the dual filtration to the Whittaker subspace. Each successive quotient injects into the Whittaker space of the corresponding dual factor, hence has dimension at most one and character $\gamma_{\eta+\xi}$.

In particular the space is finite-dimensional. The dimension after the left central quotient cannot exceed the dimension of its generalized summand with character $\gamma_{\nu-t^{-1}\rho}$. A contributing weight must satisfy
$$
 \mu+\xi-\frac MN\rho
    \ \in\ S_N\!\left(\nu-\frac MN\rho\right),
$$
where $S_N$ permutes sheets. All coordinates of $\mu,\nu,\xi$ are integral. The $N$ fractional parts from $-(M/N)\rho$ are distinct, so the permutation is the identity. This proves the stated bound.

The same proof works for dominant integral weights in a fixed three-point problem whenever $\nu-\mu-\lambda$ belongs to the root lattice. The integral affine root test uses only integral **differences** of sheet coordinates. At the end $\mu+\xi-\nu$ is in the root lattice, so the two lists of residues still agree entry by entry and distinguish all sheets. Rotating the affine labels to the neutral representative preserves the Verma character by [the cyclic calculation](walls.md#the-affine-relation-and-the-full-rank-of-the-outgoing-tests).

For $\lambda=\theta$ the allowed nonzero root steps occur once by [fusion](fusion.md#a-segment-on-every-adjacent-pair). Their [nonzero periods](valleys.md#every-nonzero-root-step) therefore descend through all three simple quotients. For the reversed step one can equally permute the already descended positive-step block. The [diagonal calculation](walls.md) uses the whole $N-1$ dimensional bound before imposing any outer null vectors.
