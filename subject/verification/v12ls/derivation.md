# Rational reconstruction from the LS cubic vertex

Use [LLC](../../../sources/LLC_main.tex), equations `local-ch9-ls-action`, `eq-A-20`, `eq-W-jet-edge`, `eq-D-lambda` and `eq-2-3`, and [the published supplement](https://github.com/lbotao399-stack/quantum-lifts-results/blob/89c6476a8b36e419f9e6c550fc71c69989f712ef/supplement/supplement.tex#L1252), equations `eq-E-LS` and `eq-E-LS-sector`. In the serialized rational calculation

$$
\rho=\frac{12345}{678}=\frac{4115}{226},\qquad h_e=\frac{4321}{97},\qquad
q=\frac{1-\rho}{1+\rho}=-\frac{3889}{4341},\qquad h=\frac{h_e}{1+\rho}=\frac{976546}{421077}.
$$

## Decoding the public witness

The eight colour slots in order are $E_{12},E_{13},E_{21},E_{23},E_{31},E_{32},E_{11}-E_{22},E_{22}-E_{33}$, with $E_{ij}$ the matrix units. Off-diagonal slots pair with transposes. For $\kappa_{RS}=\operatorname{tr}(t_Rt_S)$ the inverse Cartan block is $\frac13\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)$. The [certificate replay](certificate.py) differentiates both supplied polynomials by all eight infinitesimal adjoint actions and checks every coefficient is zero.

The integer tag is eight times the block number plus the zero-based colour slot. With $s=4n_++n_-$ and $I=1,2,3$, the blocks are

| Letter | Block number | $\Theta$ | $c$ modulo three |
|---|---:|---:|---:|
| $\gamma^I$ | $I-1+3s$ | 1 | $I-1$ |
| $\beta_I$ | $48+I-1+3s$ | 2 | $1-I$ |
| $b$ | $96+s$ | 3 | 0 |
| $\mathsf c$ | $111+s$, $s>0$ | 0 | 0 |

Here $c$ in the sector is the discrete charge. The field $\mathsf c$ is odd, as is $\beta_I$. Sort odd letters with the permutation sign, dropping repetitions. The positive derivative occupies the slower slot. Differentiating the stored correction in this direction gives the published support 46,498. Reversing slots gives 45,524. The determinant used by the serialized rational operator orders the fast slot first. Reversing it changes the overall one-loop sign. The full equation $Q_0\mathcal O_1+Q_1\mathcal O_0=0$ and both signed dual identities fix this choice.

## Classical and triangle operations

For a matrix $M$, $M_0=M-\operatorname{tr}(M)\mathbf1/3$. For homogeneous matrix-valued letters the commutator is graded. With $(I,J,K)$ cyclic, the coefficients acting on serialized letters are

$$
\begin{aligned}
Q_0\mathsf c&=-\mathsf c^2,&
Q_0\gamma^I&=-[\mathsf c,\gamma^I],\\
Q_0 b&=-[\mathsf c,b]-[\gamma^I,\beta_I],\\
Q_0\beta_I&=-[\mathsf c,\beta_I]+[\gamma^J,\gamma^K]
+\rho\{\gamma^J,\gamma^K\}_0+h_e((\gamma^I)^2)_0 .
\end{aligned}
$$

The flavour evaluation in $Q_0 b$ contracts the upper and lower slots. In the last row $I$ is fixed. Apply ordinary Leibniz differentiation before discarding terms containing a bare ghost. This restriction is taken on gauge-invariant polynomials.

These coefficients come from the negative trace cubic with terms $b\mathsf c^2$, $\mathsf c[\gamma^I,\beta_I]$ and the scalar potential divided by $(1+q)/2$, using the trace-dual pairing. To compare to LLC, the two gauge terms have trace coefficient $2ig$ since $(t_A^{\rm adj})^D{}_E=iC^D{}_{AE}$ and $\operatorname{tr}(t_At_B)=\delta_{AB}/2$. Each LLC edge has one half the trace-dual pairing. For a contribution with $j$ scalar potential vertices, relative to the serialized coefficients the factors are

$$
\begin{aligned}
Q_0:\;&-\frac{2ig}{2}\left(\frac{1+q}{4ig}\right)^j,\\
Q_1:\;&\frac{(2ig)^2}{256\pi^2}\left(\frac{1+q}{4ig}\right)^j .
\end{aligned}
$$

In the second row the scalar propagator contributes $-1/(8\pi^2)$, the three edge pairings $1/8$, two output derivatives $1/4$, and reversal of the serialized determinant $-1$. At order $n$ the antifield number drops by $n+j$. Conjugating by multiplication of each cochain by $((1+q)/(4ig))^{\#(b,\beta)}$ accounts for the variable exponent, leaving only a nonzero scalar per order. Thus the rank tests with direct $Q_2=0$ are unchanged at $g\ne0$ and the stated $q$.

For two ordered input slots $X,Y$, use the unprojected quadratic terms of $Q_0X,Q_0Y$ at the respective endpoints. Contract one letter of the first with one of the second. If the internal letters are $U,V$, the sign apart from the two left derivatives at the insertion and the two local derivative signs is

$$
(-1)^{|X|(1+|Y|)+|V|(1+|X|)}
\begin{cases}
+1,&\mathsf c,b\ \text{pair},\\
-1,&\gamma,\beta\ \text{pair}.
\end{cases}
$$

The first exponent comes from moving the derivative on $X$ past the second endpoint output, the second from moving the derivative on $V$ past the first endpoint. The insertion derivative on $Y$ acts first. Sum both orders and divide by $2!$.

With $r_3=1-r_1-r_2$, the two head currents are $r_2(\lambda_1+\lambda_2)+r_3\lambda_1$ and $r_1(\lambda_1+\lambda_2)+r_3\lambda_2$. A head derivative gives $+2\partial_z$, cancelling the sign and factor from $-y$ and $\lambda\mapsto-\partial/2$. For $a,b$ derivatives selecting the common momentum on the first and second spokes and $e$ selecting local momenta, each choice multiplies the ordered area by

$$
\int_{\Delta^2}r_2^a r_1^b r_3^e\,dr_1dr_2=\frac{a!b!e!}{(a+b+e+2)!}.
$$

This is the finite sum used in [operator_ls.py](operator_ls.py).

## Complete finite-colour spaces

For a multiset of jet types, a type repeated $m$ times contributes the character of $\operatorname{Sym}^m\mathfrak{sl}_3$ if even and $\Lambda^m\mathfrak{sl}_3$ if odd. The adjoint weights in simple-root coordinates are $(0,0)$ twice and both signs of $(1,0),(0,1),(1,1)$. In [invariants.py](invariants.py) the coefficient of the trivial representation is the constant term of the product of these characters times

$$
(1-z_1)(1-z_2)(1-z_1z_2).
$$

This follows by the Weyl denominator identity. Multiplication by the denominator sends a highest-weight character to a signed sum over the shifted Weyl orbit. Only the trivial highest weight contributes at the origin.

Generate products of traces in all cyclic orders with no singleton traces. Expand in the eight literal matrices, retaining the exterior signs. For each multiset, select trace columns and ordinary monomial rows with a nonzero minor modulo $2^{31}-1$ of the full character dimension. Its integer determinant is nonzero over $\mathbb Q$. This proves completeness over $\mathbb Q$ with every finite-colour identity imposed. The selected rows are coordinates on the entire invariant space. The subsequent differential ranks and witnesses are computed over $\mathbb Q$.

Relabelling a pattern of multiplicities and parities transports the basis between jet types. Reordering distinct odd types under this relabelling contributes the same sign to every monomial of the pattern. Columns are used in this transported order. [exact.py](exact.py) inverts the selected square matrices over $\mathbb Q$ when converting monomial coordinates to trace coefficients.

The calculation uses full spaces at the given dotted weights. For $n_-=0$ every source is highest weight. At the correction and target weights the full space includes all lower-weight descendants. Since all maps commute with the dotted $SL_2$, averaging a solution onto the input spin cannot remove an allowed solution. Equivalently the isotypic decomposition is a direct sum of complexes, so extra spins cannot change the obstruction of the source spin.

## The full correction freedom

Use $S$ for the source $(\Theta,0;n_+,0)_Y$, $W$ for its first correction $(\Theta-3,0;n_++1,1)_{Y-1}$ and $Z$ for its obstruction target $(\Theta-6,0;n_++2,2)_{Y-1}$. A superscript $-$ or $+$ lowers or raises the letter number by one while keeping the other labels fixed. The six matrices in [pages.py](pages.py) are

$$
\begin{array}{lll}
P=Q_0:S^-\to S,& A=Q_0:S\to S^+,& B=Q_1:S\to W^+,\\
C=Q_0:W\to W^+,& D=Q_1:W\to Z,& E=Q_0:Z^-\to Z .
\end{array}
$$

Each row is obtained by pulling a target coefficient back through all local substitutions, including the multiplicities of repeated even letters. At level 14 all six matrices agree entry by entry with direct application of the ordered operators to every basis vector.

Choose independent rows of the boundary matrix in the trace basis. Setting those coordinates to zero gives a complement to the boundary image because the restriction to the selected coordinates is an isomorphism on that image. Take $H$ to be the kernel basis of $A$ in this complement. Thus $\dim E_1=\dim S-\operatorname{rank}P-\operatorname{rank}A$. The same construction for $W$ removes $\operatorname{im}(Q_0:W^-\to W)$. Its $Q_1$ image lies in $\operatorname{im}E$. The two $Q_0^2$ and two $Q_0 Q_1+Q_1Q_0$ identities on the preceding spaces are tested exactly. The first two levels also test that $Q_1^2 S^-\subseteq\operatorname{im}E$.

On this complement in $W$, calculate the kernel

$$
\begin{pmatrix}X\\ U\end{pmatrix}
=\operatorname{basis}\ker\begin{pmatrix} C & BH \end{pmatrix}.
$$

Here $X$ contains first corrections, $HU$ the corresponding cocycles. There is no incoming differential at the source because $n_-=0$. Hence $\dim E_2=\operatorname{rank}U$. For a basis $L$ of $\ker U$, the columns $XL$ give the homogeneous correction freedom modulo the removed boundaries. For the present representatives $Q_2HU=0$, so

$$
\begin{aligned}
\operatorname{rank}d_1&=\dim E_1-\operatorname{rank}U,\\
\operatorname{rank}d_2&=\operatorname{rank}[E\ \ DX]
-\operatorname{rank}[E\ \ DXL].
\end{aligned}
$$

The script checks $Q_0 DX=0$, computes the full left kernel of $[E\ \ DXL]$, and chooses its first nonzero pairing with $DX$. The recorded column numbers specify the rational cochain pair and separating functional in the deterministic elimination order. All denominators are cleared row by row for sparse integer elimination. Back substitution uses reduced rationals and verifies every kernel against the input.

For levels 14 and 16 every source letter has $\Theta\ge1$. The three insertion letters of a two-loop fan therefore have total degree at most $\Theta-(Y-3)=5$. Three interaction vertices supply degree nine and five contractions consume degree fifteen. A nonzero term needs at least six from the insertion, hence $Q_2=0$ on these sources.

At level 17 the same argument applies to translations of level 14 representatives since their differentiated letters all have positive degree. Let $\partial$ be the total positive derivative. The rank test gives

$$
\operatorname{rank}[P_{17}\ \ \partial H_{14}]
-\operatorname{rank}P_{17}=5=\dim E_1(17).
$$

Here the subscripts on $P,H$ indicate the matrices at each level. The derivative commutes with the local operations by simultaneous translation of every endpoint. The translated columns are therefore a complete choice of representatives. This does not require $Q_2$ to vanish on all level 17 cochains. At the three source weights $\Theta<9$, so no outgoing $d_{r\ge3}$ is possible.
