# All primitive disk coefficients from one exceptional lattice block

Take the [heterotic theta function](../../heterotic/README.md#what-is-counted) of a single $E_8$ lattice, with the same 24 oscillator towers and vanishing tangent background. Here $q=e^{2\pi\mathrm i\tau}$, $\operatorname{Im}\tau>0$ and $\Delta=q\prod_{n\ge1}(1-q^n)^{24}$. Use $\Theta(\tau,X)/\Delta$ for this single-block calculation. Setting the second gauge field to zero in the **two**-block index would give an additional $E_4$.

For each fundamental degree $m>2$ let $P_m(X)=\operatorname{Tr}_{248}((\operatorname{ad}X)^m)$ be the adjoint power trace. Let the primitive coefficient mean the coefficient of $P_m$ modulo products of lower-degree invariants, well defined by the [Jacobian test](README.md#nonzero-integrated-disks). Extract it from $m![\Theta/\Delta]_m$, with brackets denoting Taylor degree. The first column after the degree gives the **whole series** of these coefficients. The final columns give its $q^1$ entry and that of the paired index restricted to the same factor.

| $m$ | Single block | $q^1$, single | $q^1$, paired |
|---:|---|---:|---:|
| 8 | $1$ | 0 | 240 |
| 12 | $E_4$ | 240 | 480 |
| 14 | $E_6$ | $-504$ | $-264$ |
| 18 | $E_4E_6$ | $-264$ | $-24$ |
| 20 | $E_4^3+\tfrac{691200}{41}\Delta$ | $720720/41$ | $730560/41$ |
| 24 | $E_4^4-\tfrac{8726400}{199}\Delta E_4$ | $-8535360/199$ | $-8487600/199$ |
| 30 | $E_4^4E_6+\tfrac{107343360}{61}\Delta E_4 E_6$ | $107371176/61$ | $107385816/61$ |

The [ordered disk criterion](README.md#criterion-for-all-ordered-trace-disks) has two consequences.

* Every positive Fourier level of the single block gives a simultaneous family through order five on all negative diagonals. The degree-eight primitive is absent. All six higher primitive couplings occur already at $q^1$.
* For the paired index the entire column is multiplied by $E_4$ on either factor. Its [octic obstruction](../octic/index.md) is nonzero at every nonnegative Fourier level.

These are tests of proposed disk colours. The first choice omits the second lattice and retains all oscillator factors. No equivalence of that choice to a ten-dimensional string vacuum is used.

## Derivation

Write $a=(X,X)$ in root coordinates. The [Jacobi transformation](../../heterotic/README.md#the-four-modular-forms) of a single lattice gives
$$
 \Theta\!\left(\frac{\alpha\tau+\beta}{c\tau+d},
             \frac{X}{c\tau+d}\right)
 =(c\tau+d)^4
     \exp\!\left(\frac{ca}{4\pi\mathrm i(c\tau+d)}\right)\Theta(\tau,X)
$$
for integral determinant-one matrices with rows $(\alpha,\beta),(c,d)$. Every positive term in the extra exponential contributes a product containing $a$ at degree $m>2$. Passing to the primitive coefficient therefore gives a modular form of weight $m+4$. Its constant term vanishes and its $q^1$ coefficient is one by the 240 roots. Division by $\Delta$ gives a holomorphic form of weight $m-8$ with constant term one.

Use the level-one ring $\mathbb C[E_4,E_6]$, with $E_4=1+240q+\cdots$ and $E_6=1-504q+\cdots$. The weights $0,4,6,10$ have dimension one. At weights $12,16,22$ the subspace with zero constant term has basis $\Delta,\Delta E_4,\Delta E_4E_6$ respectively. The first coefficient of the normalized form thus fixes the remaining multiple in each case.

## Which representation is measured?

At $q^1$, the norm-four shell, 24 copies of the root shell and 324 zero weights occur in $\Theta/\Delta$. The 324 are $24+\binom{25}2$ from one mode of frequency two or two of frequency one. The [weight calculation](trace.md) gives
$$
 \begin{aligned}
 [q^1]\,\Theta/\Delta
 &=\operatorname{ch}_{3875}+17\operatorname{ch}_{248}+153,\\
 2160+24\cdot240+324&=3875+17\cdot248+153=8244 .
 \end{aligned}
$$
Thus every positive-degree moment at this level is the trace in the **smallest** nontrivial module passing the octic test. Its octic is $5040a^4$. In [the two disjoint rotation probes](../octic/waves.md) the readings are $5040/252=20$ and $5040/420=12$, giving $20\cdot12-12\cdot20=0$.

At all Fourier levels these are characters of genuine modules. Here is a direct check of the input. Realize eight oscillator families as the Heisenberg modes $h_n$ for Cartan elements $h$ with
$$
      [h_m,k_n]=m(h,k)\delta_{m+n,0}.
$$
Tensor their Fock spaces over the lattice charges $w$ with sixteen neutral oscillator families. The charge ground state has degree $(w,w)/2$ before the common shift by $-1$. A creation mode of index $-n$ adds $n$. Cartan zero modes act by $(h,w)$. For each root $\gamma$ let $e^\gamma$ shift the charge by $\gamma$ with the [root cocycle](../octic/colour.md#root-evaluation) extended to the lattice by its bilinear exponent. The root field is
$$
 e^\gamma z^{\gamma_0}
 \exp\!\left(\sum_{\substack{n\ge1\\\text{creation modes}}}
            \frac{\gamma_{-n} z^n}{n}\right)
 \exp\!\left(-\sum_{\substack{n\ge1\\\text{annihilation modes}}}
            \frac{\gamma_n z^{-n}}{n}\right).
$$
Its $z^{-1}$ coefficient preserves degree since changing the charge costs $(\gamma,w)+1$. Commuting the two exponentials for successive roots $\gamma,\beta$ gives $(1-y/z)^{(\gamma,\beta)}$ by the scalar commutator. Moving the charge factor gives the additional $z^{(\gamma,\beta)}$. For inner product $-1$ the simple pole thus gives the root $\gamma+\beta$ with that cocycle. For opposite roots the double pole has sign $-1$, and the first derivative of the remaining normal product is the Cartan field, giving $-H_\gamma$ on zero modes. Nonnegative products have no pole. These are precisely the adjoint brackets. Each finite degree therefore carries an $E_8$ action. Every irreducible is orthogonal. Indeed take the eight mutually orthogonal roots $e_{2j-1}\pm e_{2j}$ on the four coordinate pairs $j=1,\ldots,4$. Their commuting root $SU(2)$ subgroups give a product of Weyl lifts acting by $-1$ on the Cartan. Its square is the exponential of $2\pi\mathrm i(e_1+e_3+e_5+e_7)$, hence one. Each irreducible is self-dual. Pair its highest vector with its image under this lift. The pairing is nonzero and invariant under their interchange, so the invariant form is symmetric. Alternatively the trace prescription only needs the [orthogonal realization of the invariant polynomials](README.md#criterion-for-all-ordered-trace-disks).

## Independent charge sums

For a homogeneous invariant $P$ of degree $m$ replace the $m$th basic gradient row by $\nabla P$ in the eight-by-eight Jacobian. The determinant divided by the original one is its primitive coefficient. Every decomposable gradient is a linear combination of lower rows, so this ratio is exact at any regular test point.

The [shell replay](series.py) uses doubled integer charges $d=2w$. For each marked coordinate $i$ it convolves the moments $d_i(d,X)^k$ up to $k=29$, keeping the squared norm. The integral and half-integral cosets are computed separately, projecting to even sum of the integral parts by averaging the ordinary and signed sums. Multiplication by $m$ at $k=m-1$ gives the required gradient row in doubled units. The scaling cancels in the ratio. The [104 shell tests](series.log) through squared norm 26 include degree two as a control. The [independent orbit calculation](trace.py) supplies the $q^1$ inputs without using modular identities.
