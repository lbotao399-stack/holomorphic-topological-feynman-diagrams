# Vacuum radical and the fourth screening level

Let $N=Q_5$ and use the [ordered Miura coefficients](screening.md) $U_r$ with $U_0=1$. Write $K_j=J_j-U_1/N$ for the currents after removing the centre. Denote by $U_r^0$ the same coefficients evaluated on the $K_j$ in elementary Wick ordering, zero for $r>N$. Their sheet contraction in units of $\kappa$ is the orthogonal projector $P_{ij}=\delta_{ij}-1/N$, with the original sheet metric $\delta_{ij}$.

## Which form detects a singular field

For a field $A$ of weight $h$ use modes $A_m$ at $z^{-m-h}$. The ordinary vacuum algebra is spanned by ordered creation words of the $U_r$. Indeed in each weight at $a=0$ the [joint kernel calculation](resonance.md) gives exactly this dimension. Here $a=c^2/\kappa-1$ for one nonzero incoming charge $c$. At fixed weight the two residue matrices are finite, with rational entries in $a$ at fixed $c$, regular for $a\ne-1$. Their stacked rank is at least its value at zero for generic $a$. The ordered words lie in the kernel since a screening residue satisfies the derivation identity on neutral fields by contour deformation. The words are independent at every specialization by the leading symbols in [the same calculation](resonance.md). They thus exhaust the generic kernel. Every regular family in the joint kernel belongs to their span everywhere, by adjoining it as a column and specializing the identically vanishing enlarged minors. This applies to all operator product coefficients of these words and to the [fractional coefficients](fractional.md).

The centre splits as an independent Heisenberg algebra. In fact replacing each $K_j$ by $K_j+U_1/N$ amounts to conjugation by a common scalar exponential whose logarithmic derivative is $U_1/(Nd)$, with $d=c-\kappa/c$. Within the elementary Wick ordering this is triangular, with $U_r=U_r^0$ plus lower coefficients times centre fields and derivatives. It extends polynomially to $d=0$. Centre fields have no contractions with the $K_j$. The same argument applied to the fractional product shows that at integral $Na=\ell-1\ge1$ its $\partial^{-1}$ coefficient contains no centre field. Conjugation preserves the differential part, the leading negative power and all lower-order bounds.

Write $L_m$ for the mode of the stress tensor at $z^{-m-2}$. Under a line vector field $f\partial$, the full stress tensor gives $\delta J_j=fJ_j'+f'J_j-d\rho_j f''$, with $\rho_j=(N+1-2j)/2$. Thus $d\partial+J_j$ intertwines densities of weights $\rho_j$ and $\rho_j+1$. In the variation the two adjacent actions cancel. The full product transforms between weights $(1-N)/2$ and $(1+N)/2$, with no contraction between sheets. The $f=z^2$ identity gives
$$
 L_1 U_r=d(r-1)(N-r+1)U_{r-1}.
$$
In particular $L_1$ kills weight one. The vacuum projection therefore defines the normalized invariant bilinear form. For clarity, in the contragredient module the functional equal to one on the vacuum and zero in positive weight is killed by $L_{-1}$ since its transpose is $L_1$. Such a functional gives a module map from the vacuum algebra by taking the constant coefficient of the field acting on it. The translation identity excludes negative powers by lower truncation and gives the other coefficients by differentiation. Associativity gives the module identity by evaluating the second field at zero. This is the vacuum construction of the invariant form. Its radical is an ideal.

Explicitly, the adjoint of a creation mode in this form follows by expanding $e^{zL_1}(-z^{-2})^{L_0}$ in the inversion formula,
$$
 (U_{r,-m})^\dagger=(-1)^r
 \sum_{\substack{0\le j\le r\\\text{inversion terms}}}
 \frac{(L_1^j U_r)_m}{j!},\qquad m>0 .
$$
Every summand is a positive mode of a lower or equal Miura generator. Hence **every positive-weight state of the ordinary vacuum algebra killed by the positive Miura modes lies in its radical**. Pair it with any nonempty creation word by transposing the first creation mode. The pairing with the vacuum is zero by weight. This argument uses no simple quotient.

## A consequence in all higher spins

The [period calculation](chain.md) puts the fractional residue at $Na=\ell-1$ in the radical for $2\le\ell\le N$. Let $C=c/\kappa$ and write $e_r$ for the elementary symmetric polynomial in the $K_j$. The symbol in highest current count is the coefficient of $t^\ell$ in
$$
 \prod_{\substack{1\le j\le N\\\text{sheets}}}(1+t C K_j)^a
 =\left(1+\sum_{\substack{2\le r\le N\\\text{symmetric degrees}}}
 (tC)^r e_r\right)^a .
$$
It is $a C^\ell e_\ell$ plus products of smaller degrees. In the quotient by the radical this eliminates $U_\ell^0$. The same happens at each higher weight through $N$.

Indeed the second pole of $U_3^0$ with $U_r^0$ has highest symbol
$$
 \kappa(\nabla e_3)^{\mathsf T}P\nabla e_r
 =\kappa\left(-(r+1)e_{r+1}+\frac{2(N-r+1)}N e_2 e_{r-1}\right).
$$
Only one contraction of undifferentiated currents contributes in this filtration degree. The derivative of $e_3$ in slot $j$ is $K_j^2+e_2$. The sum of the $K_j^2$ terms times the corresponding derivatives of $e_r$ is $e_1 e_r-(r+1)e_{r+1}$ by multiplying out $e_1 e_r$. The trace subtraction supplies the displayed product term. On products of lower generators the leading symbol acts by the product rule, giving only products. Terms involving derivatives have smaller current count. Taking this pole of the previous relation therefore gives a new relation with nonzero coefficient of $U_{r+1}^0$. Ordering the resulting words is triangular because the independent top symbols and their derivatives do not cancel. This proves the induction. For $N=2$ there is no induction step.

## Level four

Take $a=3/N$, so $d^2/\kappa=9/[N(N+3)]$. The stress tensor $T$, its central charge $c_L$ without the centre and the cubic primary $W$ are
$$
 T=-\frac{U_2^0}{\kappa},\qquad
 c_L=-2\frac{(N-1)(4N+3)}{N+3},\qquad
 W=U_3^0-\frac{d(N-2)}2\partial U_2^0 .
$$
The [fractional product](fractional.md) has $\partial^{-1}$ coefficient $a C^4 W_4$ with
$$
 \boxed{
 W_4=U_4^0-\frac{d(N-3)}{2}\partial U_3^0
 +\frac{d^2(N-3)^2}{12}\partial^2 U_2^0
 -\frac{N-3}{2N}:U_2^0 U_2^0: .}
$$
The last product is the finite operator product coefficient, including contraction terms.

To see primarity of the fractional residue, first take generic $a$. The one-sheet formal kernel from $v$ to $z$ is
$$
 \frac{(z-v)^{-a-1}}{\Gamma(-a)}
 :\!\exp(-C\varphi_j(z))\exp(C\varphi_j(v))\!: .
$$
Indeed the Taylor expansion of the right multiplier gives exactly the fractional binomial rule, with $\partial^{a-k}$ represented by $(z-v)^{k-a-1}/\Gamma(k-a)$. Right multiplication by a function or by $\partial$ acts by evaluation at $v$ or by $-\partial_v$. The kernel is a constant times the charged operator product since $\kappa C^2=a+1$. Its endpoint weights are $(a+1)/2+a\rho_j$ on the left and $(a+1)/2-a\rho_j$ on the right. Adjacent endpoint weights sum to one. Thus the entire operator transforms between densities of weights $(1-Na)/2$ and $(1+Na)/2$. This identity extends coefficientwise by polynomiality. At $Na=\ell-1$ the differential part stays differential. Orders at most $-2$ cannot contribute to $\partial^{-1}$ since the leading derivatives cancel. The residue transforms as a primary of weight $\ell$.

At weight four the leading symbol after division by $a C^4$ is $e_4-(N-3)e_2^2/(2N)$. All remaining terms must be derivatives of the lower fields. For $r\ge2$ one has
$$
 \begin{aligned}
 L_1 U_r^0 &=d(r-1)(N-r+1)U_{r-1}^0,\\
 L_2 U_r^0 &=\frac{(N-r+2)(N-r+1)}{2}
     \left((N+2r-3)d^2-\frac{\kappa}N\right)U_{r-2}^0.
 \end{aligned}
$$
For $L_2$ the first term follows from the full density calculation at $f=z^3$. Subtract $\kappa/N$ for each pair of undifferentiated letters since the projected contraction is $P$. Their count follows by shifting every $K_j$ by a common constant and reading the quadratic term, equivalent to shifting $d\partial$ in the product. For $L_1$ there is no two-letter contraction. Also $L_1:TT:=3\partial T$ and $L_2:TT:=(c_L+8)T$ by the Virasoro commutator. These equations verify the two primary conditions on the displayed $W_4$ and on $W$. The remaining derivative terms are fixed since $L_1$ on $\partial W,\partial^2 T$ gives $6W,10\partial T$ respectively. For $N=2$ the cubic is absent and $W_4=\kappa^2(:TT:-3\partial^2T/10)/4$. For $N=3$ the fractional product is differential and $W_4=0$.

## Cubic self-product before quotient

For $N\ge4$ put $\Lambda=:TT:-3\partial^2T/10$ and $t=z-w$. The result at the stated weights is
$$
 \begin{aligned}
 \left.W(z)W(w)\right|_{\mathrm{sing}}
 &=\frac{\kappa^3(22+5c_L)}{16N}
 \left(\frac{c_L}{3t^6}+\frac{2T}{t^4}+\frac{\partial T}{t^3}
      +\frac{3\partial^2 T}{10t^2}+\frac{\partial^3T}{15t}\right)\\
 &\quad+\frac{\kappa^3}{N}\left(\frac{2\Lambda}{t^2}+\frac{\partial\Lambda}t\right)
      -2\kappa\left(\frac{2W_4}{t^2}+\frac{\partial W_4}t\right).
 \end{aligned}
$$
To derive it, write the fourth pole as $2B T$. The sixth pole is $B c_L/3$ by $L_2$ and the third is $B\partial T$ by exchanging the equal fields. Let $X$ be the second pole. The primary commutator gives $L_1 X=3B\partial T$, $L_2 X=10B T$. The leading contraction above at $r=3$ fixes the $W_4$ coefficient to $-4\kappa$ and the $\Lambda$ coefficient to $2\kappa^3/N$. The $L_1$ equation excludes $\partial W$ and gives $3B/10$ on $\partial^2 T$. Using $L_2\Lambda=(22+5c_L)T/5$ then gives $B=\kappa^3(22+5c_L)/(16N)$. The first pole follows by exchange. This computation does not set $W_4$ to zero.

## Direct radical test at level four

For $N\ge4$ the fourth pole of $W(z)W_4(w)$ is a multiple of $W$. Indeed write $W[m]$ for the mode of the cubic $W$ at $z^{-3-m}$ to distinguish it from the quartic field $W_4$. The fourth pole is $W[1]W_4$. One has $W[3]W_4=0$ by weight one and $[L_j,W[m]]=(2j-m)W[m+j]$. Taking $L_1$ gives $W[4]W_4=0$. Thus $L_2 W[2]W_4=0$. The weight-two space is spanned by $T$ and $c_L\ne0$, so $W[2]W_4=0$. Now $L_1 W[1]W_4=0$ and the weight-three assertion follows.

Compute the multiple by evaluating its cubic symbol at constant currents $K=(1,1,-2,0,\ldots,0)$, where $e_3=-2$. Here are explicit details of the contraction test. Put $z_0=-(N-3)/(2N)$, the finite-product coefficient in $W_4$. In an elementary $U_r^0$ word with $m$ distinct sheets $i_1<\cdots<i_m$ and derivative orders $k_j$ summing to $r-m$, the coefficient is
$$
 d^{r-m}
 \prod_{\substack{1\le j\le m\\\text{ordered letters}}}
 \binom{i_j-j-k_1-\cdots-k_{j-1}}{k_j}.
$$
Each factor counts the available derivatives to its left after the previous choices. For the finite product $:U_2^0 U_2^0:$ add to the elementary product
$$
 \frac{\kappa}{2}\sum_{\substack{1\le j\le N\\\text{sheet metric}}}
 K_j''K_j+
 \frac{\kappa d}{3}\sum_{\substack{1\le j\le N\\\text{sheet metric}}}
 \rho_j K_j''' .
$$
These are the finite Taylor terms from one contraction of the quadratic part against the quadratic or improvement term. A fully contracted term gives no finite part.

Denote by $W^{[j]}$ and $W_4^{[j]}$ the gradients of the two fields in the order-$j$ current derivatives evaluated on the constant test, and by $\nabla^2$ the Hessian in undifferentiated currents. Only one or two contractions leave three undifferentiated currents at pole four. Dividing by $e_3$, the single contractions are $6\kappa(-1)^j (W^{[j]})^{\mathsf T}P W_4^{[2-j]}/e_3$. The double contraction is
$$
 \frac{\kappa^2}{2e_3}
 \operatorname{tr}\left(P\nabla^2 e_3\,P\nabla^2(e_4+z_0 e_2^2)\right).
$$
On the traceless plane the two undifferentiated polynomials are the cubic power sum divided by three, and $(1/2+z_0)e_2^2$ minus one fourth of the quartic power sum. Substitution gives the following entries after removing the common factor $3\kappa(N-3)/(2N)$.

| Contraction | Entry |
|---|---:|
| $j=0$ | $-N^2d^2+9Nd^2-3\kappa$ |
| $j=1$ | $3d^2(N-5)(N-2)$ |
| $j=2$ | $-d^2(N^2-15N+30)$ |
| double | $-6\kappa$ |

The sum is $N(N+3)d^2-9\kappa=0$. The fourth pole therefore vanishes. Transposing the cubic creation mode of the second pole gives
$$
 (W_4,W[-1]W)=-(W[1]W_4,W)=0 .
$$
The primary $W_4$ is orthogonal to all Virasoro descendants of the vacuum and of $W$. Since the coefficient of $W_4$ in the second pole is $-4\kappa\ne0$, its own norm is zero as well. This exhausts the weight-four space and proves radical membership. For $N=2$ the primary is already a Virasoro descendant and the same orthogonality suffices.

Thus after removing the centre, killing the singular ideal leaves generators $T,W$ for $N\ge4$ with the displayed cubic product minus its $W_4$ terms. This is the $W_3$ product with its cubic normalization fixed by the currents. The argument neither requires coprimality nor identifies the remaining ideal of a simple quotient.

Run `python3 -IB radical.py | cmp - radical.log`. [Symbolic and direct replays](radical.py) check the four entries and their sum as functions of $N,d,\kappa$, then take $x=N$, $y=-(N+3)$ and $2\lambda_0=1$ for the [integer-sheet tests](radical.log). The latter compute the order-four fractional coefficient, the ordinary fields, all cubic self-product poles, the quartic primary condition, its self-pairing and its fourth and higher poles against the cubic. Independent AI calculation by Codex `m5_sign_audit`, 2026-12-20.
