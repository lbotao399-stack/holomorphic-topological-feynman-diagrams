# The neutral screening kernel at opposite transverse weights

Set $y=-x\ne0$. The [two charges](screening.md) are $c,-c$ with $\kappa=c^2$ and $d=0$. In the neutral Heisenberg vacuum algebra on $Q_5$ sheets, require annihilation by both zero modes on every adjacent pair. The resulting space has a basis of ordered, normally ordered products of derivatives of the first $Q_5$ Miura coefficients. One can use either the ordinary coefficients or the limits below. This is a statement about the current sector. The [additional constant modes](M5_LINE.md#surviving-jets) are outside this calculation.

## A finite limit of the fractional product

In the [fractional product](fractional.md), $a=c^2/\kappa-1$ goes to zero. For $n\ge1$, divide the coefficient of $\partial^{Q_5a-n}$ by $a$ before specializing. Each nonleading factor contributes $\binom ak$, divisible by $a$ for $k>0$. A Leibniz derivative from a leading power acting on a nonleading coefficient supplies one more such factor. Thus the limit is
$$
 \frac{(-1)^{n-1}}{n}
 \sum_{\substack{1\le j\le Q_5\\\text{sheets}}}
 :\!e^{-\varphi_j/c}\partial^n e^{\varphi_j/c}\!:\, .
$$
The derivative acts only on the exponential here. Both screenings still kill these fields because the neutral residue formulas are regular at $a=0$.

## The two charges generate the linear symmetry

For the calculation only, adjoin the charge sectors with sheet charges $c m_j$, $m_j\in\mathbb Z$. Their ground states have weight $\sum_{\substack{1\le j\le Q_5\\\text{sheets}}}m_j^2/2$ in the stress tensor at $d=0$. Every sector has the same independent negative current modes. Write
$$
 \psi_j^\pm=:\!e^{\pm\varphi_j/c}\!:
$$
with the lattice signs giving anticommutation on different sheets, for example a factor $(-1)^{m_1+\cdots+m_{j-1}}$ on the source sector for each step on sheet $j$. On one sheet the opposite charges give a simple pole with coefficient one. Equal charges have power one. Taking the regular coefficients in
$$
 \psi_j^+(z+t)\psi_j^-(z)
 =t^{-1}:\!\exp\!\left((\varphi_j(z+t)-\varphi_j(z))/c\right)\!:
$$
gives
$$
 \frac{J_j}{c}=:\!\psi_j^+\psi_j^-\!:,\qquad
 \frac1n:\!e^{-\varphi_j/c}\partial^n e^{\varphi_j/c}\!:
 =:\!(\partial^{n-1}\psi_j^+)\psi_j^-\!: .
$$
Thus the limiting currents are the sums of these fermion bilinears with the indicated alternating sign. The fields $\psi_j^\pm$ generate the entire extension. Repeated insertion of a unit charge on a ground state produces the next charge ground state as the first nonzero coefficient. The first displayed bilinear then provides all its current descendants.

The zero modes of $:\!\psi_j^+\psi_k^-\!:$ act on the plus fields by the matrix units and on the minus fields by the negative transpose, by the simple pole. They act by derivations, preserving each finite weight space. On the diagonal they measure $m_j$. On adjacent off-diagonal entries they are exactly the two screenings, up to constant signs. Their commutators yield every off-diagonal matrix unit. Hence the desired neutral joint kernel equals the $GL_{Q_5}$ singlets of the extension. Indeed a singlet must have every $m_j=0$, and those zero-charge states annihilated by both adjacent families are killed by the full Lie algebra.

## Character and generators

Let $q$ count conformal weight, $z_j$ record sheet charges in units of $c$ and $\rho_j=(Q_5+1-2j)/2$. Each oscillator contributes the inverse geometric factor at its energy. The character with charge variables is
$$
 \prod_{\substack{k\ge1\\\text{oscillator energies}}}(1-q^k)^{-Q_5}
 \prod_{\substack{1\le j\le Q_5\\\text{sheets}}}
 \left(\sum_{\substack{m\in\mathbb Z\\\text{charge sectors}}}z_j^m q^{m^2/2}\right).
$$
By the Weyl character formula, taking the constant term after multiplication by $\prod_{j<k}(1-z_k/z_j)$ extracts the singlet multiplicity. For highest weight $\mu$ the shifted orbit of $\mu+\rho$ contains $\rho$ precisely when $\mu=0$, since both are strictly dominant. The constant term from the charge sum is therefore
$$
 \sum_{\substack{\sigma\in S_{Q_5}\\\text{sheet permutations}}}
 \operatorname{sgn}(\sigma)\, q^{\langle\rho-\sigma\rho,\rho-\sigma\rho\rangle/2}
 =
 \prod_{\substack{1\le j<k\le Q_5\\\text{sheet pairs}}}(1-q^{k-j}).
$$
The equality uses $\langle\rho-\sigma\rho,\rho-\sigma\rho\rangle/2=\langle\rho,\rho-\sigma\rho\rangle$ and the same Weyl denominator with $z_j=q^{-\rho_j}$. The brane metric is orthonormal. This gives the joint kernel character
$$
 \boxed{\displaystyle\prod_{\substack{k\ge1\\\text{oscillator energies}}}
 (1-q^k)^{-\min(k,Q_5)} .}
$$

Filter by the number of elementary currents. The ordinary Miura generators at $d=0$ have as symbols the elementary symmetric polynomials in the $J_j$. For the limiting fractional fields the top symbols are the power sums in $J_j/c$ times $(-1)^{n-1}/n$. For degrees one to $Q_5$ each list has a Jacobian equal to a nonzero constant times the Vandermonde determinant. Adjoining derivatives through any fixed order gives a block triangular Jacobian with the same invertible diagonal blocks on distinct current values. Hence the derivatives of either list are algebraically independent as symbols. Wick contractions lower this filtration. It follows that ordered products with a fixed bracketing are linearly independent in the actual joint kernel. In weight $k$ there are $\min(k,Q_5)$ available single generators including derivatives. The ordered monomials therefore exhaust the boxed character.

## Direct test on oscillators

[The replay](resonance.py) computes the two zero modes using $J_{j,-m}/c$, the negative oscillator of energy $m$ on sheet $j$ divided by the incoming charge. On a simple root with signs $+1,-1$ at sheets $i,i+1$, the positive screening at $t$ replaces these oscillators by themselves minus $t^{-m}$ on the first sheet and plus $t^{-m}$ on the second. Its creation factor is
$$
 \exp\!\left(
 \sum_{\substack{m\ge1\\\text{oscillator energies}}}
 \frac{J_{i,-m}-J_{i+1,-m}}{mc}\,t^m\right).
$$
These formulas follow by the current commutator and the Taylor expansion of the exponential. Reverse the signs of both operations for the other charge. The script keeps the coefficient of $t^{-1}$ in each case. A charge reversal contributes one minus for each removed or created oscillator. At a given output the sum and difference of the two rows therefore separate the two input oscillator-count parities. The script verifies this before elimination.

[The resulting ranks](resonance.log) modulo $1009$ give upper bounds on nullities matching the ordered-product counts for two sheets through weight ten, three through eight and four through six. At three sheets and weight eight the two screening families give $810-693=117$ singlets. The alternating numerators are checked separately through eight sheets.

Run `python3 -IB resonance.py | cmp - resonance.log`. Independent AI calculation by Codex `m5_sign_audit`, 2026-12-20.
