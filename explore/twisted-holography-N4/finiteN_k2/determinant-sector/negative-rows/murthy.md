# Finite flavour number and the partial Murthy character

Use Budzik and Gaiotto, *Geometric Quantization of the Giant Graviton Master Moduli Space*, [arXiv:2611.18539v1](https://arxiv.org/abs/2611.18539v1), especially [§§4.5, 5, equations (5.1)–(5.6) and (5.13)–(5.17)](https://borowiecki.dev/pdf/2611.18539#page=34). Take their **adjoint** specialization $v=\bar v=0$ and graded characters with the signs of the index, with all operator weights on the polynomial side. A dual space uses the corresponding dual weights. All alphabets have a positive integral grading with finitely many states in each grade. For a multigrading one such total grading suffices. Remove the constant ghost and impose the relative condition of §4.5, keeping the empty ordinary meson. The physical rank $N$ is any nonnegative integer.

Let $f$ be the supertrace of the matrix letters with commuting fugacities $\mathbf x$. Set $f_n=f(\mathbf x^n)$ and $Z_\infty=\prod_{n\ge1}(1-f_n)^{-1}$. The word algebra in the comparison is the free tensor algebra as a graded space, before imposing its differential. Let $G_N^{(j)}[f]$ denote precisely the contour of (5.6) with $j$ pairs of variables, and $G_N^{(0)}=1$.

**Result.** The index of the original relative polynomial complex, including the free trace generators, at $k$ auxiliary flavours is
$$
 \boxed{\displaystyle \chi_{N,k}[f]=Z_\infty\sum_{j=0}^k G_N^{(j)}[f].}       \tag{1}
$$
This is the partial character conjecture following (5.1), displayed in (5.17), under the hypotheses above. The two relative characters in (5.14) and (5.16) are derived [below](#the-two-relative-characters). The equalities concern the supertrace at fixed conserved charges. They make no assertion that all negative auxiliary classes survive further physical differentials. Equation (5.2), concerning stable cohomology, is logically distinct from this character calculation.

## The relative character as a binomial moment

For a partition $\rho$ with $m_n$ parts of size $n$ put $z_\rho=\prod_n n^{m_n}m_n!$ and $f_\rho=\prod_n f_n^{m_n}$. Write $\chi_\lambda(\rho)$ for the symmetric group character of shape $\lambda$ on cycle type $\rho$. Define
$$
 W_\lambda=\sum_{\rho\vdash|\lambda|}
 \frac{\chi_\lambda(\rho)^2}{z_\rho} f_\rho,\qquad
 D_N(\lambda)=\#\{u\ge1:\lambda_{N+u}\ge u\}.
$$
We first obtain
$$
 \chi_{N,k}[f]=
 \sum_\lambda W_\lambda\sum_{j=0}^k (-1)^j\binom{D_N(\lambda)}j .           \tag{2}
$$
At each fixed grade take the external dimension at least the maximum letter number. In the multilinear part of a summand in [the module theorem, equation (2)](README.md#theorem), the row and column factors give two copies of the same Specht representation tensored together. Adjoint substitution takes simultaneous symmetric group invariants with the letters, using their graded permutations. On a cycle of length $n$ only constant labels contribute to the trace. The sign of cyclically moving an odd letter is $(-1)^{n-1}$ and its parity contribution is $(-1)^n$, giving exactly $f_n$. The average over permutations gives $W_\lambda$. This procedure is exact in characteristic zero. The formal polarized word description follows also by tracing each matching of the external row and column slots into cycles or open paths, as in the [original generators](../README.md#1-the-original-meson-differential-after-polarization).

Auxiliary parity on even dyads is congruent to minus auxiliary ghost degree, since the total number of left and right endpoints together is even and the ordinary and antifield endpoints have opposite parities. Thus for $D=D_N(\lambda)>0$ the auxiliary signed multiplicity is $(-1)^k\binom{D-1}{k}$ by the module theorem. This is $\sum_{j=0}^k(-1)^j\binom Dj$. For $D=0$ it is one. At $k=0$ the trace algebra alone also gives (2), by column orthogonality of the symmetric group characters. At fixed grade the relative spaces are finite, including the empty mesons whose degree is bounded by the determinant character and the number of endpoints. The Euler character is unchanged by any odd, square-zero total differential preserving these charges on the same chain spaces.

## From one moment to one contour

For every $j\ge0$ we prove
$$
 \sum_\lambda W_\lambda(-1)^j\binom{D_N(\lambda)}j
 = Z_\infty G_N^{(j)}[f].                                               \tag{3}
$$
Transpose of a partition twists its symmetric group character by the sign representation. Hence $W_{\lambda'}=W_\lambda$. Replace $D_N(\lambda)$ under the sum by
$$
 D_N(\lambda')=\#\{i:\lambda_i-i+\tfrac12\ge N+\tfrac12\}.
$$

Take two formal power-sum sequences $A_n,B_n$. For a partition write $A_\rho=\prod_n A_n^{m_n}$ and similarly for $B$. Define a coefficientwise linear functional by
$$
 \langle A_\rho B_\tau\rangle=\mathbf1_{\rho=\tau}\,z_\rho f_\rho .
$$
By the Frobenius formula for Schur functions, $\langle s_\lambda(A)s_\lambda(B)\rangle=W_\lambda$. Before applying the functional the normalizing series of the Schur measure is
$$
 \mathcal Z=\sum_\lambda s_\lambda(A)s_\lambda(B)=
 \exp\sum_{n\ge1}\frac{A_nB_n}{n}.
$$
In particular $\langle\mathcal Z\rangle=Z_\infty$.

By [Okounkov, *Infinite wedge and random partitions*, Theorems 1 and 2, equation (2.8)](https://arxiv.org/pdf/math/9907127#page=9), the normalized weight that the distinct half-integers $r_1,\ldots,r_j$ are all occupied by the sequence $\lambda_i-i+\tfrac12$ is $\det(K(r_a,r_b))$. In power-sum variables the kernel is
$$
 K(r,s)=[z^r w^{-s}]\,\frac{\sqrt{zw}}{z-w}
                      \frac{J(z)}{J(w)},\qquad
 J(z)=\exp\sum_{n\ge1}\frac{A_n z^n-B_n z^{-n}}n,\qquad |w|<|z|.
$$
The identity holds as a formal series by taking ordinary finite alphabets in each bounded degree and then passing to symmetric functions.

Sum over the ordered choices $r_i\ge N+\tfrac12$ and divide by $j!$. Repeated choices have determinant zero. Use one outer variable $\nu_i$ per row and one inner variable $\mu_i$ per column. Write $\operatorname{CT}$ for their simultaneous Laurent constant term and $C_{ab}=(1-\mu_a/\nu_b)^{-1}$. In every determinant term the factor extracting $r_i$ is $(\mu_i/\nu_i)^{r_i}$. Its sum is $(\mu_i/\nu_i)^{N+1/2}C_{ii}$. The square roots in the kernels supply the remaining half power. Thus before the linear functional the signed, unnormalized moment is
$$
 \frac{(-1)^j}{j!}\operatorname{CT}
 \mathcal Z\det(C)\prod_i
 \frac{J(\nu_i)}{J(\mu_i)}
 \left(\frac{\mu_i}{\nu_i}\right)^{N+1}C_{ii}.                         \tag{4}
$$
In bounded bidegree in the power sums, only finitely many tail indices contribute because the powers from $J$ are bounded. The functional at bounded physical grade only uses bounded bidegrees.

Permuting the $\mu$ variables preserves constant terms. The determinant is alternating, so in (4) one may replace $\prod_i C_{ii}$ by $\det(C)/j!$. The Cauchy determinant then gives
$$
 (-1)^j\det(C)^2\prod_i(\mu_i/\nu_i)^{N+1}
 =
 \prod_i(\mu_i/\nu_i)^N
 \frac{\prod_{a\ne b}(1-\mu_a/\mu_b)(1-\nu_a/\nu_b)}
      {\prod_{a,b}(1-\mu_a/\nu_b)(1-\nu_b/\mu_a)} .
$$
The inverse of $1-\nu_b/\mu_a$ is expanded as $-(\mu_a/\nu_b)/(1-\mu_a/\nu_b)$, exactly the nested contours of (5.6).

Finally let $P_n=\sum_i(\mu_i^n-\nu_i^n)$ for either sign of $n$. In each positive mode the remaining functional is
$$
 \left\langle\exp\frac{A_nB_n-A_nP_n+B_nP_{-n}}n\right\rangle
 =
 \frac1{1-f_n}
 \exp\!\left(-\frac{f_n}{1-f_n}\frac{P_nP_{-n}}n\right).
$$
Indeed equal powers of the two linear terms must be taken, say $m$ of each. Summing the $\ell$ copies of the bilinear term uses
$\sum_{\ell\ge0}(\ell+m)! f_n^\ell/\ell!=m!/(1-f_n)^{m+1}$.
Multiplying the modes produces $Z_\infty$ times precisely the plethystic exponential in (5.6). The two factorials in (4) and its antisymmetrization give $(j!)^{-2}$. This proves (3), hence (1).

## The two relative characters

Let $A$ be an augmented superalgebra with constant part the ground field and positive, locally finite augmentation ideal. Write $1-g$ for its graded character, so the augmentation ideal has supertrace $-g$. As in §5.3 of Budzik and Gaiotto, let $Z^+_{j|j}[g;N]$ be their contour (5.13) with exponent $N$, and let $\mathfrak b_{k|k}$ denote their constant parabolic. We obtain, in their index conventions,
$$
 \boxed{\begin{aligned}
 \chi H^\bullet(\mathfrak{gl}_{k|k}[A]\mid\mathfrak b_{k|k},\operatorname{Ber}^N)
 &=\sum_{j=0}^k Z^+_{j|j}[g;N],\\
 \chi H^\bullet(\mathfrak{gl}_{k|k}[A]\mid\mathfrak{gl}_{k|k},\operatorname{Ber}^N)
 &= Z^+_{k|k}[g;N]\qquad(N>0).
 \end{aligned}}                                                       \tag{5}
$$
For $N=0$ the second character equals the first. These are (5.14)–(5.16) with the stated grading assumptions. We use the two full supertraces, counting all parities of relative intertwiners.

**Removing the trace generators.** First take the augmentation ideal of $A$ as a graded space to consist of the nonempty words of $f$. Its supertrace is $f/(1-f)$, so $g=-f/(1-f)$. The relative polynomial chain space of (1) factors into the free traces and the meson space with the prescribed empty modes and their relations. The constant Lie actions are trivial on traces. This is a factorization of graded spaces, sufficient to divide the Euler character by $Z_\infty$ even though the differential couples the factors. The remaining space is the constant-parabolic relative problem of [§4.5, (4.48)](https://borowiecki.dev/pdf/2611.18539#page=30), expressed dually by the relative Hom in [the endpoint comparison, §2, (2)](../general-flavour-endpoint/recovered_comparison.md#2-the-exact-relative-hom-space-before-any-use-of-a-resolution). The cochain shift on a nonempty word of even parity makes the two diagonal blocks odd and two off-diagonal blocks even, exactly the four original meson types. That comparison orders the blocks with the constant parabolic upper triangular, with coefficient $\operatorname{Ber}^{-N}$ in the Hom. Interchanging the two blocks takes this to the lower triangular convention with $\operatorname{Ber}^{N}$ in (5). Indeed conjugation by the matrix exchanging the even and odd basis vectors preserves parity on the matrix algebra and reverses the supertrace. By (5.6) and (5.13) in the paper, $G_N^{(j)}[f]=Z^+_{j|j}[g;N]$. This proves the first equality in (5) for these words.

For general $A$ the character depends only on the augmentation ideal supertrace. To see this, first distinguish the $L$ nonempty slots, take all relative conditions on the matrix and constant factors, and only then attach $L$ labels from the augmentation ideal and take signed simultaneous permutations. Invariants of this finite symmetric group commute with the required kernels and quotients. Each label cycle of length $n$ supplies $-g(\mathbf x^n)$. The constant-even and constant-odd actions on the slots are the adjoint action tensored with the identity on the labels. Multiplication and differential on $A$ affect subsequent differentials, without changing this chain character. In particular the argument does not require semisimplicity of the odd relative action. Now use $f=-g/(1-g)$, realized as a locally finite graded superalphabet by assigning even or odd parity to each monomial according to its signed coefficient. The words have exactly the required supertrace since this substitution is involutive.

**Removing the empty ordinary meson as well.** Evaluate the parabolic supertrace by just the auxiliary endpoint differential $\Delta_1$, treating each nonempty word as a single labelled slot. This differential respects the relative space and is odd and square-zero. Its cohomology is computed before signed substitution by [the endpoint comparison, §§1–4, especially (8)](../general-flavour-endpoint/recovered_comparison.md). To verify the identification of the constant-full-algebra relative space, use the dual representatives in that comparison. Put $r=\deg m$ for total empty ordinary meson degree. At $r=0$, $\Delta_1$ vanishes. Harmonicity requires in addition
$$
 h=\sum_{a,d}m_{ad}\sum_i
 \bigl(b_{ia}\partial_{\beta_{id}}-c_{di}\partial_{\alpha_{ai}}\bigr)
$$
to annihilate the representative. The $m_{ad}$ are independent and absent in the representative. The coefficients of $h$ are the adjoints of the negative odd block actions. Together with $T_{ad}=R_{ad}^\dagger=0$ already imposed, this says exactly that the functional kills both odd blocks on the chain side, in addition to the two even character conditions. Thus the harmonic subspace at $r=0$ is exactly the full-constant relative chain space, with the same parity and slot permutations. No exactness property for general superalgebra invariants has been assumed.

For $N>0$, the harmonic pair list has $r=N(k-s)$, $0\le s\le k$, with $s=0$ the vacuum. At fixed $s$ the two partitions and the auxiliary parity $L-Ns\bmod 2$ are independent of $k$. Thus passing from $k-1$ to $k$ adds exactly the $r=0$ character. Subtract the first line of (5) at successive $k$ to get the second. For $N=0$ every harmonic pair has $r=0$ and the two relative characters coincide.

For a separate finite determinant proof of the contour identity including a character calculation with independent fundamental and antifundamental slots, see the [independent review](../../../../../notes/reviews/2026-12-13-murthy.md).


## Exact checks

The [replay](verify.py) uses the unrefined letter index
$$
 f=1-\frac{(1-x^2)^3}{(1-x^3)^2}.
$$
For $N=0,1,2$ and every strand $s$ visible through level 33, it separately computes (3) from the squared symmetric group character and the top-strand contribution of (8) of the endpoint comparison from the product of two generally different characters, with the nonempty word character $f/(1-f)$. The former must equal $Z_\infty$ times the latter. The sum recovers the direct finite-rank index. At $N=2$ the third correction starts with coefficients $-2288,13728,-55101,169356$ at levels $30,31,32,33$.

The direct contour checks have their own end levels recorded as `contour_through` in [checks.json](checks.json). At $s=1$ use [the original single-pair expansion](../../../../../code/holography/giant.py). For $s\ge2$, rewrite the mixed denominator as a squared Cauchy denominator and absorb the outer power to get $(-1)^s\prod_i(\mu_i/\nu_i)^{N+s}$. Count a monomial by its level plus the sum of $\mu$ exponents minus the sum of $\nu$ exponents. This equals the level on constant terms. The initial power costs $2s(N+s)$ and every plethystic factor has nonnegative cost. The only cost-zero plethystic factors are $(1-x^2\nu_j/\mu_i)^{-3}$. Given the other exponents one sums these factors by enumerating nonnegative integer matrices with the prescribed row and column sums, with weight $\binom{a+2}{2}$ on each entry $a$. The two pure Weyl factors can each use just one alternant by symmetry, since summing the permutations of a single alternant gives the full Weyl product and cancels one factorial. These calculations test the signs and normalizations independently of the Schur-measure formula.
