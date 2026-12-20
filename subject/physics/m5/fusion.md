# Fusion and rotation from integer M2 charges

Use $N,M\ge2$, $\gcd(N,M)=1$, $y/x=-(N+M)/N$ and the [rank-exchange quotient](rank.md) without its centre. The [incoming charge](M2_CHARGE.md) on the second plane is $c'\alpha_i$, where $\alpha_i=e_i-e_{i+1}$ in the brane metric, $c'=-2\lambda_0x$ and the line level is $\kappa=-4\lambda_0^2xy$. Thus
$$
 q=N+M,\qquad t=\frac{c'^2}{\kappa}=\frac Nq,\qquad
 d=-2\lambda_0(x+y),\qquad \frac{-c'}d=\frac NM .
$$

For the [unique reversed segment counts](segments.md) $r_i$, with $r_0=r_N=0$, let $\lambda$ be the total root weight. Its charge is $-c'\lambda$. Its sheet coordinates $\lambda^j$ and its affine Dynkin labels are
$$
 \begin{aligned}
 \lambda&=\sum_{\substack{1\le i<N\\\mathrm{segments}}}r_i\alpha_i,
 &\lambda^j&=r_j-r_{j-1},\\
 \langle\lambda,\alpha_i\rangle&=2r_i-r_{i-1}-r_{i+1}\ge0,
 & M-\lambda^1+\lambda^N&=M-r_1-r_{N-1}\ge0.
 \end{aligned}
$$
The brackets are the brane inner product. These are exactly the root-lattice dominant weights of $\mathfrak{sl}_N$ at level $M$. For the Weyl vector $\rho$ with sheet coordinates $(N+1-2j)/2$ the [stress tensor](screening.md) gives
$$
 h_\lambda=\frac t2\langle\lambda,\lambda\rangle-(1-t)\langle\rho,\lambda\rangle .
$$

**The fusion multiplicities of the irreducible line modules are the level-$M$ affine multiplicities on these labels.** There is an integer screening count for every channel. When the sum of the input weights remains at level $M$, the unscreened channel occurs once. With $\lambda=\theta$ the [ordered periods](valleys.md) span every allowed simple channel by [the universal bound](bound.md) and [the wall calculation](walls.md). [Three sheets](channels.md) give two inequivalent intertwiners with the same output charge.

## Identification and the sheet polynomial

Write $\beta_j$ for the eigenvalue of the monic current $J_j/d$ on the charge ground state. Then $\beta_j=N\lambda^j/M$. By [principal reduction](simple.md#from-the-central-character-to-the-sheet-momenta) the Harish-Chandra weight before the Weyl shift is
$$
 (t-1)\beta-t\rho=-t(\lambda+\rho).
$$
Here $\beta$ is the vector of these sheet coordinates. This identifies every zero mode, including odd spins, with the label $(0,\lambda)$ in [Arakawa–van Ekeren, (8.6)–(8.7)](https://arxiv.org/abs/1612.09100v2). The shifted level is $p/q$ with $p=N$, the first affine factor has level zero and the second has level $q-N=M$. The [coprime quotient](zhu.md) is simple. Both $p,q$ are at least the Coxeter number $N$, and the group $J$ in that source has order $N$ for type $A_{N-1}$. Their Theorem 8.2 gives rationality and $C_2$-cofiniteness. Their Theorem 8.5, quoting Frenkel–Kac–Wakimoto, gives the stated fusion rule because $\gcd(q,N)=1$ and all our second labels belong to the root lattice. These are modules of the screened current algebra. No identification of an unrestricted charged Fock space with an irreducible module is used.

For a spectator label $\mu$ let $B_j=\mu^j+M(j-N)/N$ be its [shifted roots](zhu.md#the-finite-polynomial-equations). With $\zeta=\exp(-2\pi\mathrm i/q)$ form the unordered set
$$
 X_\mu=\left\{\zeta^{NB_j-\binom N2}\right\}_{j=1}^N
       =\left\{\zeta^{N(\mu^j+\rho^j)}\right\}_{j=1}^N .
$$
The exponents agree modulo $q$ since their difference is $q(j-N)$. These numbers are distinct, with product one. Indeed $\mu^j+N-j$ decrease strictly and have spread at most $q-1$. For $x_j$ the entries of $X_\mu$, Corollary 8.4 gives
$$
 \frac{S_{(0,\lambda),(0,\mu)}}{S_{(0,0),(0,\mu)}}
 =\frac{\det[x_j^{\lambda^i+N-i}]_{i,j=1}^N}
        {\det[x_j^{N-i}]_{i,j=1}^N} .
$$
The extra phase is one since $\langle\lambda,\rho\rangle$ is integral. The common shift from $\rho^i$ to $N-i$ cancels. The ratios simultaneously diagonalize fusion by (8.8).

On exchanging the stacks the new roots are $R_k/(M/N)$, where $R_k$ are the positive-edge ends in the [directed cycle](zhu.md#directed-cycles-and-the-weights). The $NB_j$ and $N(R_k-1)$ together visit each residue modulo $q$ once. Each step adds $N$ modulo $q$. Therefore the exchanged label $\mu'$ has the exact complementary spectrum
$$
 X_{\mu'}=(-1)^{q+1}
       \big(\{\zeta^j:0\le j<q\}\setminus X_\mu\big).
$$
Indeed the shift on the complement is $N+\binom N2-\binom M2=q(N-M+1)/2$.

## Integer fusion algorithm

Take the finite-dimensional representation of highest weight $\lambda$. For each weight $\xi$ with its weight multiplicity, form the ordered integers
$$
 m_i=\mu^i+N-i+\xi^i .
$$
An equal pair of residues modulo $q$ gives zero. Otherwise choose the lifts of the residues with sum $\binom N2$ and spread less than $q$. Sort them decreasingly with the sign of that sorting permutation. Subtract $N-i$ from entry $i$ to get the output $\nu^i$. Add the signed multiplicity there.

Indeed the first determinant ratio is the ordinary Weyl character. Multiply it into the numerator determinant for $\mu$ and distribute its weights, using their permutation symmetry. Each resulting determinant has exponents $m_i$. On the spectator set one can add any multiples of $q$ to these exponents. The lifts are unique. Sort the residues in $[0,q)$, add the same multiple of $q$ to all, then an additional $q$ to an initial segment of the smallest ones. Division with remainder fixes the common multiple and segment size from the sum. The output is dominant, traceless and within the level bound. Equality on every spectator proves the rule by invertibility of $S$.

For a nonzero channel $\nu$ define
$$
 \omega=\lambda+\mu-\nu
 =\sum_{\substack{1\le i<N\\\mathrm{incoming\ screenings}}}d_i\alpha_i .
$$
All $d_i$ are nonnegative. Before reducing modulo $q$, the sum of the largest $i$ entries of the $m$ list is at most the sum of the first $i$ shifted entries of $\lambda+\mu$. This uses the ordinary highest-weight bound on every permutation of $\xi$. To reduce the spread, replace a largest and smallest entry $v,w$ with $v-w>q$ by $w+q,v-q$. Both lie strictly between the original endpoints. The sum of squares decreases and no largest-$i$ sum increases. The difference of the two partial sums at the end is $d_i$. For the channel $\lambda+\mu$ equality must hold throughout. No spread reduction can have occurred. Since $\mu^i+N-i$ decrease strictly, equality requires $\xi=\lambda$ in that order. This weight occurs once.

## A segment on every adjacent pair

Let $\theta=e_1-e_N$ be the highest root, given by $r_i=1$ for $1\le i<N$. Its fusion eigenvalue is
$$
 \left(\sum_{\substack{x\in X_\mu\\\mathrm{sheet\ values}}}x\right)
 \left(\sum_{\substack{x\in X_\mu\\\mathrm{sheet\ values}}}x^{-1}\right)-1.
$$
This also proves that stack exchange sends $\theta$ to the highest root of the other stack. The sum over all $q$th roots vanishes and the two signs of the complement cancel.

To fuse $\theta$ into $\mu$, increase one sheet entry of $\mu$ by one and decrease one by one, in that order. At both steps keep only weakly decreasing lists with spread at most $M$. Finally subtract one copy of $\mu$. In the alternating determinant each forbidden unit step makes two exponents equal modulo $q$. The allowed first steps are in bijection with positive affine Dynkin labels of $\mu$. Thus the multiplicity of $\mu$ itself is
$$
 \#\{\text{positive affine labels of }\mu\}-1.
$$
Every other output occurs once, since an ordered pair of distinct changed sheets is recovered from the difference. The intermediate list is only a determinant exponent shift and need not be a neutral sector.

## Rotation of a screened cluster

At the two incoming locations use charges $-c'\lambda,-c'\mu$. For the channel $\nu$ add $d_i$ screenings of charge $c'\alpha_i$. With $D$ the total number of screenings, their pairwise contractions contribute $t(\langle\omega,\omega\rangle/2-D)$ since each root has squared length two. Combining all contractions and scaling the $D$ integration differentials gives the exact power
$$
 \begin{aligned}
 &t\left(\langle\lambda,\mu\rangle-\langle\lambda+\mu,\omega\rangle
     +\tfrac12\langle\omega,\omega\rangle-D\right)+D\\
 &\hspace{25mm}=h_\nu-h_\lambda-h_\mu .
 \end{aligned}
$$
Here $D=\langle\rho,\omega\rangle$. A counterclockwise full turn multiplies each channel by $\exp(2\pi\mathrm i(h_\nu-h_\lambda-h_\mu))$ since descendants shift powers by integers. This checks the charge and power of each allowed channel. Nonzero periods require a separate contour calculation.

## Replay

Run `python3 -IB fusion.py | cmp - fusion.log`. The [integer calculation](fusion.py) uses interlacing rows to enumerate weights, then compares both ranks independently to the Weyl determinant ratios by polynomial division by the cyclotomic polynomial. The [seven pairs](fusion.log) give $2\,191$ ordered products, $25\,358$ nonzero output labels counted per product, $36\,496$ channels with multiplicities and $158\,126$ determinant identities across the two ranks.
