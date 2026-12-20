# Screening the ordered M5 currents

Work on the separated abelian branch. The [M2 calculation](M2_CHARGE.md) gives an incoming segment at sheet $i$ and an outgoing segment at sheet $i+1$. Its root $\alpha_i=e_i-e_{i+1}$ has length squared two in the brane metric. With the [sourced charges](M5_TRANSFER.md) $\rho_i=(Q_5+1-2i)/2$, the pairing is $\langle\rho,\alpha_i\rangle=1$. For each sheet $J_i=\partial\varphi_i$ is the [Heisenberg current](M5_LINE.md) at level $\kappa=\hbar xy/(2\pi i)^3$. Here $\partial$ differentiates the line coordinate $z$ and $x,y$ are the nonzero transverse weights.

Write $\lambda_0=-b/[2(2\pi i)^2]$ for the coefficient per unit charge, where the free tensor conversion satisfies $b^2=-\hbar(2\pi i)$. Thus $\kappa=-4\lambda_0^2xy$. For a simple-pole charge $c\alpha_i$, the Heisenberg factor of the endpoint is
$$
 V_c(w)=:\!\exp\!\left(\frac{c}{\kappa}
                   (\varphi_i-\varphi_{i+1})(w)\right)\!: .
$$
Colons denote free-field normal ordering. A screening on a neutral current polynomial means that the residue of this charged field acting on the polynomial vanishes. Its values belong to the charged module. Products of two charged fields at generic weights can have nonintegral powers, so this definition alone does not give multi-contour cycles.

## Conformal dimension from the measured coupling

With the stress tensor of the stack, including the centre,
$$
 T=\frac{1}{2\kappa}
   \sum_{\substack{1\le j\le Q_5\\\mathrm{sheets}}}
   \left(:J_j^2:-4(x+y)\lambda_0\rho_j\partial J_j\right),
$$
the two double contractions and the improvement give
$$
 \left.T(z)V_c(w)\right|_{\rm sing}
 =\frac{c^2+2(x+y)\lambda_0c}{\kappa}\frac{V_c(w)}{(z-w)^2}
   +\frac{\partial V_c(w)}{z-w}.
$$
Indeed the two simple-pole coefficients of $J_j$ are $c,-c$ on the two sheets. The two squared charges contribute $2c^2/(2\kappa)$, while the derivative terms use $\rho_i-\rho_{i+1}=1$. Thus the weight minus one is
$$
 \frac{(c+2\lambda_0 x)(c+2\lambda_0 y)}{\kappa}.
$$
The two physical charges $-2\lambda_0 y$ on the $z_1$ plane and $-2\lambda_0 x$ on the $z_2$ plane exhaust the roots, counting multiplicities. Reversing the segment at fixed chamber changes the weight by $-4(x+y)\lambda_0c/\kappa$.

## Which ordered product

Take first-order factors $J_j+d\,\partial$ with a common derivative coefficient $d$ to be determined. Put $t=w-z$. Contraction with $V_c(w)$ replaces $J_i(z)$ by $J_i(z)-c/t$ and $J_{i+1}(z)$ by $J_{i+1}(z)+c/t$. Derivatives act on all factors to their right. For the adjacent ordered pair the singular part after these replacements is
$$
 \frac{c(J_i-J_{i+1})}{t}
     +\frac{dc-c^2}{t^2}.
$$
Here $\partial_z(1/t)=1/t^2$. The $t^{-1}\partial$ terms cancel. Taylor expansion of $V_c(w)$ gives residue
$$
 c:(J_i-J_{i+1})V_c:+(dc-c^2)\partial V_c
       =(\kappa+dc-c^2)\partial V_c .
$$
Both boundary planes therefore select the same coefficient
$$
 d=c-\frac{\kappa}{c}=-2\lambda_0(x+y).
$$
Every other sheet is regular against this endpoint. Residue commutes with line differentiation, so all coefficients in the ordered product on any number of sheets are screened.

This is the elementary Miura operator in [Gaiotto–Rapčák (3.3)](https://arxiv.org/abs/2012.04118v1), expressed in the original tensor units. In their conventions $(\epsilon_1,\epsilon_2,\epsilon_3)=(x,y,-x-y)$ and $J^{(3)}_j=(2\pi i)^2J_j/(bxy)$, so
$$
 2\lambda_0\left(\epsilon_3\partial-\epsilon_1\epsilon_2 J^{(3)}_j\right)
   =d\partial+J_j .
$$
In their (3.15) the printed derivative changes to $\epsilon_1\partial$ in the final factor and on the second line. Repeated use of (3.3) gives $\epsilon_3\partial$ throughout. The residue above checks the choice independently.

In the coefficients $U_1,U_2$ of $(d\partial)^{Q_5-1},(d\partial)^{Q_5-2}$, put derivatives to the right. For any permutation with sheet $j$ at position $s_j$ counting from one,
$$
 \begin{aligned}
 U_1&=\sum_{\substack{1\le j\le Q_5\\\mathrm{sheets}}}J_j,\\
 U_2&=\sum_{\substack{1\le j<k\le Q_5\\\mathrm{sheet\ pairs}}} :J_j J_k:
   +d\sum_{\substack{1\le j\le Q_5\\\mathrm{sheets}}}(s_j-1)\partial J_j .
 \end{aligned}
$$
At $d=0$ take the polynomial continuation of the coefficients, equivalently the coefficients of an added commuting spectral parameter in every factor. The residue of $U_2$ requires
$$
 d(s_{i+1}-s_i)=c-\kappa/c .
$$
For $x+y\ne0$ the successive gaps are a common nonzero integer. Since a permutation of $1,\ldots,Q_5$ spans exactly $Q_5-1$ positions between its extremes, the gap is $1$ or $-1$. This gives the two monotone orders with opposite derivative coefficients. The physical sheet order selects $s_i=i$. In this order
$$
 T=\frac{ :U_1^2:/2-U_2+d(Q_5-1)\partial U_1/2}{\kappa}.
$$
The derivative term on each sheet is exactly $d\rho_j/\kappa$. For $x+y=0$ all factors instead commute in this normal product.

## Crossing the two boundary planes

Two charged factors of charges $c\alpha_i$ and $c'\alpha_j$ have power $cc'\langle\alpha_i,\alpha_j\rangle/\kappa$ in their operator product. For opposite planes $cc'=-\kappa$. The mixed product therefore has no pole for distinct simple roots. For the same simple root the double pole has coefficient $V_{c+c'}$ and the residue is
$$
 \frac{c}{\kappa}:(J_i-J_{i+1}) V_{c+c'}:
 =
 \begin{cases}
 \displaystyle \frac{c}{c+c'}\,\partial V_{c+c'},&x+y\ne0,\\[4pt]
 \displaystyle \frac{J_i-J_{i+1}}{c},&x+y=0 .
 \end{cases}
$$
A common nonzero cocycle factor for a given ordered product is suppressed here. The first residue integrates to zero on a closed single-valued contour. At opposite weights the Cartan current remains.

In the second case $c'=-c$, $\kappa=c^2$. The Cartan currents $(J_i-J_{i+1})/c$ have double-pole matrix $\langle\alpha_i,\alpha_j\rangle$. Their residues on the two root fields are $\pm\langle\alpha_i,\alpha_j\rangle$ times those fields. Adjacent equal-plane roots have a simple pole producing the sum root. Iterating along the chain gives all $e_i-e_j$. With the ordinary root-lattice extension and its signs these are the level-one affine $\mathfrak{sl}_{Q_5}$ currents. The extension is an extra choice. Bare polynomial tensor observables do not contain charged exponentials. The neutral stress tensor then has central charge $Q_5-1$ after removing the centre, in agreement with the level-one Sugawara value $(Q_5^2-1)/(Q_5+1)$.

[Three-sheet Wick calculation](spin3.md), [fractional factors](fractional.md), [joint kernel at opposite weights](resonance.md). Run `python3 -IB screening.py | cmp - screening.log`. The [replay](screening.log) uses direct Laurent polynomials in the full ordered product, including derivatives of earlier poles, tests the reverse-order and reverse-charge controls, and enumerates the order condition through nine sheets. The pair calculation applies at every rank.
